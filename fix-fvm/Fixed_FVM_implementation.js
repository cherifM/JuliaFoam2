"""
Fixed FVM implementation with proper face handling and sign conventions
"""

using LinearAlgebra
using SparseArrays
using StaticArrays

# Import necessary types
using ...CFDCore: AbstractMesh, ScalarField, VectorField, Field, 
                  AbstractBoundaryCondition, DirichletBC, NeumannBC

"""
    validate_mesh_for_fvm(mesh)

Validate mesh connectivity and face orientations for FVM
"""
function validate_mesh_for_fvm(mesh)
    println("\n=== Validating Mesh for FVM ===")
    
    issues = 0
    
    # Check face normal orientations
    for (idx, face) in enumerate(mesh.faces)
        if face.neighbor_idx > 0  # Internal face
            # Vector from owner to neighbor
            owner_center = mesh.cells[face.owner_idx].center
            neighbor_center = mesh.cells[face.neighbor_idx].center
            d_cells = neighbor_center - owner_center
            
            # Face normal should point from owner to neighbor
            alignment = dot(normalize(face.Sf), normalize(d_cells))
            
            if alignment < 0.5  # Less than 60 degrees
                issues += 1
                if issues <= 5
                    println("⚠️  Face $idx: Normal misaligned")
                    println("    Owner→Neighbor: $(normalize(d_cells))")
                    println("    Face normal: $(normalize(face.Sf))")
                    println("    Alignment: $alignment")
                end
            end
        end
    end
    
    if issues > 0
        println("\n⚠️  Found $issues faces with orientation issues!")
        println("This will cause incorrect matrix assembly.")
    else
        println("✅ All face normals are properly oriented")
    end
    
    # Check conservation
    total_Sf = sum(f.Sf for f in mesh.faces)
    conservation_error = norm(total_Sf)
    println("\nConservation check:")
    println("  Total area vector magnitude: $conservation_error")
    println("  $(conservation_error < 1e-10 ? "✅" : "⚠️ ") Conservation $(conservation_error < 1e-10 ? "satisfied" : "violated")")
    
    return issues == 0 && conservation_error < 1e-10
end

"""
    laplacian_fixed(gamma::Float64, field::ScalarField; kwargs...)

Fixed Laplacian matrix assembly with proper face handling
"""
function laplacian_fixed(gamma::Float64, field::ScalarField; 
                        current_time::Float64=0.0,
                        validate_mesh::Bool=true)
    
    mesh = field.mesh
    num_cells = length(mesh.cells)
    
    # Optional mesh validation
    if validate_mesh
        is_valid = validate_mesh_for_fvm(mesh)
        if !is_valid
            @warn "Mesh has connectivity issues - results may be incorrect!"
        end
    end
    
    # Initialize sparse matrix arrays
    I = Int[]
    J = Int[]
    V = Float64[]
    b = zeros(Float64, num_cells)
    
    # Process all faces
    for (face_idx, face) in enumerate(mesh.faces)
        if face.neighbor_idx > 0  # Internal face
            owner = face.owner_idx
            neighbor = face.neighbor_idx
            
            # Distance between cell centers
            d_vec = mesh.cells[neighbor].center - mesh.cells[owner].center
            delta = max(norm(d_vec), 1e-12)
            
            # CRITICAL: Check face orientation
            if dot(face.Sf, d_vec) < 0
                # Face normal points wrong way - this shouldn't happen!
                @warn "Face $face_idx has flipped normal - mesh issue!"
            end
            
            # Diffusion coefficient
            ap = gamma * face.mag_Sf / delta
            
            # Symmetric assembly
            push!(I, owner); push!(J, owner); push!(V, ap)
            push!(I, owner); push!(J, neighbor); push!(V, -ap)
            push!(I, neighbor); push!(J, neighbor); push!(V, ap)  
            push!(I, neighbor); push!(J, owner); push!(V, -ap)
            
        else  # Boundary face
            owner = face.owner_idx
            
            # Find boundary condition
            bc = nothing
            patch_name = ""
            for (pname, face_indices) in mesh.boundary_faces
                if face_idx in face_indices
                    patch_name = pname
                    bc = get(field.boundary_conditions, pname, nothing)
                    break
                end
            end
            
            if bc isa DirichletBC
                # Distance from cell center to face center
                d_vec = face.center - mesh.cells[owner].center
                delta = max(norm(d_vec), 1e-12)
                
                # Diffusion coefficient
                ap = gamma * face.mag_Sf / delta
                
                # Add to diagonal
                push!(I, owner); push!(J, owner); push!(V, ap)
                
                # Add to RHS
                phi_bc = bc.value(face.center[1], face.center[2], face.center[3], current_time)
                b[owner] += ap * phi_bc
                
            elseif bc isa NeumannBC
                # Fixed gradient
                dphi_dn = bc.gradient(face.center[1], face.center[2], face.center[3], current_time)
                
                # Add flux to RHS
                b[owner] += gamma * dphi_dn * face.mag_Sf
                
            else
                # Default: zero gradient (no contribution)
            end
        end
    end
    
    # Assemble sparse matrix
    A = sparse(I, J, V, num_cells, num_cells)
    
    # Verify matrix properties
    verify_diffusion_matrix(A, "Laplacian")
    
    return FvMatrix(A, b)
end

"""
    div_fixed(flux_field::ScalarField, phi_field::ScalarField; kwargs...)

Fixed divergence matrix assembly for convection term
"""
function div_fixed(flux_field::ScalarField, phi_field::ScalarField; 
                  scheme::Symbol=:upwind, 
                  current_time::Float64=0.0)
    
    mesh = phi_field.mesh
    num_cells = length(mesh.cells)
    
    if length(flux_field.data) != length(mesh.faces)
        error("flux_field must contain face fluxes (one per face)")
    end
    
    # Initialize sparse matrix arrays
    I = Int[]
    J = Int[]
    V = Float64[]
    b = zeros(Float64, num_cells)
    
    # Process all faces
    for (face_idx, face) in enumerate(mesh.faces)
        flux = flux_field.data[face_idx]  # Face flux F = U·S
        owner = face.owner_idx
        
        if face.neighbor_idx > 0  # Internal face
            neighbor = face.neighbor_idx
            
            if scheme == :upwind
                # Upwind differencing
                if flux >= 0  # Flow from owner to neighbor
                    # φ_f = φ_owner
                    push!(I, owner); push!(J, owner); push!(V, flux)
                    push!(I, neighbor); push!(J, owner); push!(V, -flux)
                else  # Flow from neighbor to owner
                    # φ_f = φ_neighbor
                    push!(I, owner); push!(J, neighbor); push!(V, flux)
                    push!(I, neighbor); push!(J, neighbor); push!(V, -flux)
                end
                
            elseif scheme == :central
                # Central differencing
                coeff = 0.5 * flux
                
                # Owner equation
                push!(I, owner); push!(J, owner); push!(V, coeff)
                push!(I, owner); push!(J, neighbor); push!(V, coeff)
                
                # Neighbor equation
                push!(I, neighbor); push!(J, owner); push!(V, -coeff)
                push!(I, neighbor); push!(J, neighbor); push!(V, -coeff)
                
            else
                error("Unknown scheme: $scheme")
            end
            
        else  # Boundary face
            # Find boundary condition
            bc = nothing
            for (patch_name, face_indices) in mesh.boundary_faces
                if face_idx in face_indices
                    bc = get(phi_field.boundary_conditions, patch_name, nothing)
                    break
                end
            end
            
            if bc isa DirichletBC
                # Fixed value at boundary
                phi_bc = bc.value(face.center[1], face.center[2], face.center[3], current_time)
                b[owner] += flux * phi_bc
                
            else
                # Default: zero gradient - use owner value
                push!(I, owner); push!(J, owner); push!(V, flux)
            end
        end
    end
    
    # Assemble sparse matrix
    A = sparse(I, J, V, num_cells, num_cells)
    
    # Verify conservation
    row_sums = A * ones(num_cells)
    max_row_sum = maximum(abs.(row_sums))
    if max_row_sum > 1e-10
        @warn "Conservation violated in divergence matrix: max row sum = $max_row_sum"
    end
    
    return FvMatrix(A, b)
end

"""
    verify_diffusion_matrix(A, name="Matrix")

Verify properties of a diffusion matrix
"""
function verify_diffusion_matrix(A::SparseMatrixCSC, name::String="Matrix")
    n = size(A, 1)
    
    # Check diagonal
    diagonal = diag(A)
    if any(diagonal .<= 0)
        @warn "$name has non-positive diagonal elements!"
    end
    
    # Check off-diagonal  
    has_positive_offdiag = false
    for i in 1:n, j in 1:n
        if i != j && A[i,j] > 1e-12
            has_positive_offdiag = true
            break
        end
    end
    if has_positive_offdiag
        @warn "$name has positive off-diagonal elements!"
    end
    
    # Check symmetry
    if norm(A - A') > 1e-10
        @warn "$name is not symmetric: error = $(norm(A - A'))"
    end
    
    return nothing
end

"""
    test_fvm_operators()

Test the fixed FVM operators
"""
function test_fvm_operators()
    println("\n=== Testing Fixed FVM Operators ===")
    
    # Create test mesh
    mesh = CFD.Utilities.create_unit_cube_mesh(3, 3, 3)
    
    # Test 1: Laplacian of φ = x²
    println("\n--- Test 1: Laplacian of φ = x² ---")
    
    phi_data = [c.center[1]^2 for c in mesh.cells]
    bcs = Dict{String, AbstractBoundaryCondition}(
        "inlet" => DirichletBC((x,y,z,t) -> 0.0),
        "outlet" => DirichletBC((x,y,z,t) -> 1.0),
        "walls" => DirichletBC((x,y,z,t) -> 0.0)
    )
    phi_field = Field{Float64, 3, typeof(mesh)}(
        :phi, mesh, phi_data, bcs, nothing, nothing
    )
    
    # Build Laplacian matrix
    lap_matrix = laplacian_fixed(1.0, phi_field)
    
    # Test: A*φ - b should give Laplacian values ≈ 2
    lap_values = lap_matrix.A * phi_data - lap_matrix.b
    println("Laplacian values: $(lap_values[1:5])...")
    println("Expected: 2.0")
    println("Max error: $(maximum(abs.(lap_values .- 2.0)))")
    
    # Test 2: Conservation in divergence
    println("\n--- Test 2: Divergence Conservation ---")
    
    # Create face fluxes for U = [1,0,0]
    face_fluxes = zeros(length(mesh.faces))
    for (i, face) in enumerate(mesh.faces)
        U_face = SVector(1.0, 0.0, 0.0)
        face_fluxes[i] = dot(U_face, face.Sf)
    end
    
    flux_field = Field{Float64, 3, typeof(mesh)}(
        :flux, mesh, face_fluxes, Dict(), nothing, nothing
    )
    
    # Build divergence matrix  
    div_matrix = div_fixed(flux_field, phi_field, scheme=:upwind)
    
    # Check conservation
    row_sums = div_matrix.A * ones(size(div_matrix.A, 1))
    println("Row sums (should be ~0): $(row_sums[1:5])...")
    println("Max row sum: $(maximum(abs.(row_sums)))")
    
    return lap_matrix, div_matrix
end

# Export fixed functions
export laplacian_fixed, div_fixed, validate_mesh_for_fvm, test_fvm_operators


