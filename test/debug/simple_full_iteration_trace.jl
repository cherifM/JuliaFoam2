"""
Full SIMPLE iteration trace with detailed step-by-step analysis.
This will identify exactly where extreme values develop in the solver.
"""

using Pkg
Pkg.activate(".")

include("../../src/CFD.jl")
using .CFD

using LinearAlgebra
using SparseArrays
using Printf
using StaticArrays

println("🔍 FULL SIMPLE ITERATION TRACE")
println("="^60)

# Create small test case
nx, ny, nz = 3, 3, 1
mesh = CFD.Utilities.create_unit_cube_mesh(nx, ny, nz)
num_cells = length(mesh.cells)
num_faces = length(mesh.faces)

println("Mesh: $(num_cells) cells, $(num_faces) faces")

# Physical properties
rho = 1000.0
nu = 1e-3
mu = rho * nu

# Create initial fields
U_data = [SVector{3,Float64}(0.001, 0.0, 0.0) for _ in 1:num_cells]
p_data = zeros(num_cells)

# Boundary conditions
lid_bc = CFD.CFDCore.DirichletBC((x, y, z, t) -> [0.001, 0.0, 0.0])
wall_bc = CFD.CFDCore.DirichletBC((x, y, z, t) -> [0.0, 0.0, 0.0])

velocity_bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
    "inlet" => lid_bc,
    "outlet" => wall_bc,
    "walls" => wall_bc
)

U_field = CFD.CFDCore.VectorField(:U, mesh, U_data, velocity_bcs)
p_field = CFD.CFDCore.ScalarField(:p, mesh, p_data, Dict{String, CFD.CFDCore.AbstractBoundaryCondition}())

# SIMPLE parameters
alpha_U = 0.7
alpha_p = 0.3

println("\nInitial conditions:")
println("  U max: $(maximum(norm.(U_field.data)))")
println("  p range: [$(minimum(p_field.data)), $(maximum(p_field.data))]")

function check_field(name, data, step, max_allowed=1e3)
    if isa(data, Vector{<:SVector})
        max_val = maximum(norm.(data))
        mean_val = sum(norm.(data)) / length(data)
    else
        max_val = maximum(abs.(data))
        mean_val = sum(abs.(data)) / length(data)
    end
    
    status = max_val > max_allowed ? "❌ EXTREME!" : "✅"
    println("  $(status) $(name): max=$(max_val), mean=$(mean_val)")
    
    if max_val > max_allowed
        @error "$(name) has extreme values at step $(step)!"
        return false
    end
    return true
end

println("\n" * "="^60)
println("STARTING SIMPLE ITERATION TRACE")
println("="^60)

# Store values from previous iteration
U_old = deepcopy(U_field.data)
p_old = deepcopy(p_field.data)

try
    # Step 1: Calculate face mass fluxes
    println("\n📍 STEP 1: Calculate face mass fluxes")
    println("-"^40)
    
    face_mass_fluxes = zeros(num_faces)
    for face_idx in 1:num_faces
        face = mesh.faces[face_idx]
        
        if face.boundary
            # For simple meshes, determine patch name based on face position
            patch_name = "walls"  # Default to walls
            if face.center[1] ≈ 0.0
                patch_name = "inlet"
            elseif face.center[1] ≈ 1.0
                patch_name = "outlet"
            end
            if haskey(U_field.boundary_conditions, patch_name)
                bc = U_field.boundary_conditions[patch_name]
                if isa(bc, CFD.CFDCore.DirichletBC)
                    face_center = face.center
                    bc_velocity = bc.value(face_center[1], face_center[2], face_center[3], 0.0)
                    face_area_vector = face.normal * face.area
                    face_mass_fluxes[face_idx] = rho * dot(bc_velocity, face_area_vector)
                end
            end
        else
            owner_vel = U_field.data[face.owner]
            neighbor_vel = U_field.data[face.neighbor]
            face_velocity = 0.5 * (owner_vel + neighbor_vel)
            face_area_vector = face.normal * face.area
            face_mass_fluxes[face_idx] = rho * dot(face_velocity, face_area_vector)
        end
    end
    
    check_field("Face mass flux", face_mass_fluxes, "1")
    
    # Step 2: Momentum predictor
    println("\n📍 STEP 2: Momentum predictor")
    println("-"^40)
    
    mass_flux_field = CFD.CFDCore.ScalarField(:mass_flux, mesh, face_mass_fluxes,
                                             Dict{String, CFD.CFDCore.AbstractBoundaryCondition}())
    
    A_U_diag = Vector{Float64}(undef, num_cells)
    U_star = deepcopy(U_field.data)  # Predicted velocity
    
    for comp in 1:3
        println("\n  Component $(comp):")
        
        # Extract component
        U_comp_data = [U_field.data[i][comp] for i in 1:num_cells]
        U_comp_bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}()
        
        for (patch_name, vector_bc) in U_field.boundary_conditions
            if isa(vector_bc, CFD.CFDCore.DirichletBC)
                U_comp_bcs[patch_name] = CFD.CFDCore.DirichletBC((x, y, z, t) -> vector_bc.value(x, y, z, t)[comp])
            end
        end
        
        U_comp_field = CFD.CFDCore.ScalarField(Symbol("U$(comp)"), mesh, U_comp_data, U_comp_bcs)
        
        # Assemble momentum equation
        A_conv = CFD.Numerics.fvm.div(mass_flux_field, U_comp_field)
        A_diff = CFD.Numerics.fvm.laplacian(mu, U_comp_field)
        
        A_momentum = A_conv.A + A_diff.A
        b_momentum = A_conv.b + A_diff.b
        
        # Add pressure gradient source
        grad_p = CFD.Numerics.fvc.grad(p_field)
        for i in 1:num_cells
            b_momentum[i] -= mesh.cells[i].volume * grad_p.data[i][comp]
        end
        
        # Store diagonal (only once)
        if comp == 1
            for i in 1:num_cells
                A_U_diag[i] = A_momentum[i, i]
            end
            println("    Diagonal range: [$(minimum(A_U_diag)), $(maximum(A_U_diag))]")
        end
        
        # Apply under-relaxation to matrix
        println("    Applying under-relaxation (α = $(alpha_U))...")
        for i in 1:num_cells
            A_diag_original = A_momentum[i, i]
            A_momentum[i, i] = A_diag_original / alpha_U
            relaxation_source = (1.0 - alpha_U) / alpha_U * A_diag_original * U_comp_data[i]
            b_momentum[i] += relaxation_source
        end
        
        # Solve
        U_comp_new = A_momentum \ b_momentum
        
        check_field("U$(comp) after solve", U_comp_new, "2-$(comp)")
        
        # Update U_star (no additional relaxation here!)
        for i in 1:num_cells
            U_star[i] = setindex(U_star[i], U_comp_new[i], comp)
        end
    end
    
    check_field("U* (predicted velocity)", U_star, "2-final")
    
    # Update velocity field with predicted values
    U_field.data .= U_star
    
    # Step 3: Pressure correction equation
    println("\n📍 STEP 3: Pressure correction")
    println("-"^40)
    
    # Calculate Rhie-Chow corrected fluxes
    println("  Calculating Rhie-Chow corrected face fluxes...")
    face_velocities_rc = Vector{SVector{3,Float64}}(undef, num_faces)
    
    CFD.Solvers.rhie_chow_velocity_interpolation!(
        face_velocities_rc, U_field, p_field, A_U_diag, mesh
    )
    
    check_field("RC face velocities", face_velocities_rc, "3-RC")
    
    # Calculate mass fluxes with RC velocities
    phi_star_rc = zeros(num_faces)
    for face_idx in 1:num_faces
        face = mesh.faces[face_idx]
        face_area_vector = face.normal * face.area
        phi_star_rc[face_idx] = rho * dot(face_velocities_rc[face_idx], face_area_vector)
    end
    
    check_field("RC mass flux", phi_star_rc, "3-flux")
    
    # Setup pressure correction equation
    p_prime_data = zeros(Float64, num_cells)
    p_prime_bc = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}()
    for patch_name in keys(U_field.boundary_conditions)
        p_prime_bc[patch_name] = CFD.CFDCore.NeumannBC((x,y,z,t) -> 0.0)
    end
    p_prime_field = CFD.CFDCore.ScalarField(:p_prime, mesh, p_prime_data, p_prime_bc)
    
    # Create face field for RC fluxes - need to handle face data properly
    # For now, we'll calculate divergence directly without creating a face field
    
    # Calculate divergence of RC flux manually
    div_phi_data = zeros(num_cells)
    for cell_idx in 1:num_cells
        cell = mesh.cells[cell_idx]
        div_sum = 0.0
        
        for face_idx in cell.faces
            face = mesh.faces[face_idx]
            if face.owner == cell_idx
                # Outgoing flux (positive contribution)
                div_sum += phi_star_rc[face_idx]
            elseif !face.boundary && face.neighbor == cell_idx
                # Incoming flux (negative contribution)
                div_sum -= phi_star_rc[face_idx]
            end
        end
        
        div_phi_data[cell_idx] = div_sum / cell.volume
    end
    
    check_field("div(phi*)", div_phi_data, "3-div")
    
    # Assemble pressure correction equation
    fvm_result = CFD.Numerics.fvm.laplacian(1.0, p_prime_field)
    A_p_prime = fvm_result.A
    b_p_prime = fvm_result.b
    
    # RHS is negative divergence
    for i in 1:num_cells
        b_p_prime[i] = -div_phi_data[i] * mesh.cells[i].volume
    end
    
    println("  Solving pressure correction equation...")
    println("  Matrix size: $(size(A_p_prime))")
    println("  Matrix condition number: $(cond(Matrix(A_p_prime)))")
    
    # Check if matrix is singular (all Neumann BCs)
    if rank(A_p_prime) < size(A_p_prime, 1)
        println("  ⚠️  Matrix is singular - setting reference pressure")
        # Fix pressure at cell 1
        A_p_prime[1, :] .= 0.0
        A_p_prime[1, 1] = 1.0
        b_p_prime[1] = 0.0
    end
    
    p_prime_data = A_p_prime \ b_p_prime
    
    check_field("p'", p_prime_data, "3-p'")
    
    # Step 4: Apply corrections
    println("\n📍 STEP 4: Apply corrections")
    println("-"^40)
    
    # Update pressure with relaxation
    println("  Updating pressure (α_p = $(alpha_p))...")
    for i in 1:num_cells
        p_field.data[i] = p_old[i] + alpha_p * p_prime_data[i]
    end
    
    check_field("p after correction", p_field.data, "4-p")
    
    # Correct velocity
    println("  Correcting velocity...")
    grad_p_prime = CFD.Numerics.fvc.grad(p_prime_field)
    
    for i in 1:num_cells
        U_correction = -(1.0 / A_U_diag[i]) * grad_p_prime.data[i]
        U_field.data[i] = U_star[i] + U_correction
    end
    
    check_field("U after correction", U_field.data, "4-U")
    
    # Step 5: Update face fluxes
    println("\n📍 STEP 5: Update face fluxes")
    println("-"^40)
    
    # Correct face fluxes
    for face_idx in 1:num_faces
        face = mesh.faces[face_idx]
        
        if !face.boundary && face.neighbor > 0
            # Internal face - apply flux correction
            owner_idx = face.owner
            neighbor_idx = face.neighbor
            
            # Interpolate 1/a_p
            weight = 0.5  # Simple average
            gamma_f = weight * (1.0/A_U_diag[owner_idx]) + (1.0-weight) * (1.0/A_U_diag[neighbor_idx])
            
            # Pressure correction gradient
            d_vec = mesh.cells[neighbor_idx].center - mesh.cells[owner_idx].center
            dist = norm(d_vec)
            dp_prime_dn = (p_prime_data[neighbor_idx] - p_prime_data[owner_idx]) / dist
            
            # Flux correction
            flux_correction = -rho * gamma_f * dp_prime_dn * face.area
            face_mass_fluxes[face_idx] = phi_star_rc[face_idx] + flux_correction
        else
            # Boundary face - use RC flux
            face_mass_fluxes[face_idx] = phi_star_rc[face_idx]
        end
    end
    
    check_field("Final face flux", face_mass_fluxes, "5-flux")
    
    # Check mass conservation
    println("\n📍 Mass conservation check:")
    total_imbalance = 0.0
    for i in 1:num_cells
        cell = mesh.cells[i]
        cell_imbalance = 0.0
        
        for face_idx in cell.faces
            face = mesh.faces[face_idx]
            if face.owner == i
                cell_imbalance += face_mass_fluxes[face_idx]
            elseif !face.boundary && face.neighbor == i
                cell_imbalance -= face_mass_fluxes[face_idx]
            end
        end
        
        total_imbalance += abs(cell_imbalance)
    end
    
    avg_imbalance = total_imbalance / num_cells
    println("  Average |imbalance|: $(avg_imbalance)")
    
catch e
    @error "SIMPLE iteration failed: $e"
    println("\nStacktrace:")
    for (i, frame) in enumerate(stacktrace(catch_backtrace()))
        println("  $i: $frame")
        if i > 10 break end
    end
end

println("\n" * "="^60)
println("SIMPLE ITERATION TRACE COMPLETE")
println("\n🎯 Summary:")
println("- Initial values reasonable")
println("- Check which step introduces extreme values")
println("- Focus on under-relaxation implementation")
println("- Verify pressure correction application")