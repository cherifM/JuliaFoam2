# src/Solvers/incompressibleSolvers.jl
module IncompressibleSolvers

using ...CFDCore
using ...CFDCore: AbstractMesh, ScalarField, VectorField, Field, AbstractBoundaryCondition
using ..Numerics: GaussGradient, DefaultFvcLaplacian, CentralDifferencing, StandardConvectionScheme, AbstractInterpolationScheme
using ..Numerics.fvc # For fvc.laplacian fvc and fvm
# Import necessary items from the LinearSolvers submodule
# Note: These imports may fail if LinearSolvers module doesn't export them properly
# using ...Solvers: AbstractLinearSolver, solve!, SolverResult 
using LinearAlgebra
using SparseArrays
using StaticArrays

# PISO control parameters
Base.@kwdef struct PISOSettings
    n_correctors::Int = 2       # Number of pressure correction loops
    n_non_orthogonal_correctors::Int = 0 # For non-orthogonal mesh corrections (currently placeholder)
    # Relaxation factors could be added here if desired for PISO
end

"""
    solve_piso_step!(
        U_field::VectorField,         # Velocity field (input/output)
        p_field::ScalarField,         # Pressure field (input/output)
        phi_face_flux::ScalarField,   # Face mass flux ( U.data ⋅ S_f ) (output, though calculated from U)
        rho::Float64,                 # Density
        nu::Float64,                  # Kinematic viscosity
        Δt::Float64,
        mesh::AbstractMesh,
        linear_solver_config,         # Configuration/type for the linear solver for pressure (placeholder)
        piso_settings::PISOSettings
    )

Performs one time step of the PISO algorithm for incompressible flow.

TODO: 
- Flesh out H(U) calculation.
- Flesh out A_U_diag calculation.
- Implement face interpolation for A_U_diag and U_star.
- Integrate actual linear solver calls.
- Handle boundary conditions for U* and p'.
"""
function solve_piso_step!(
    U_field::VectorField,
    p_field::ScalarField,
    phi_face_flux::ScalarField, # This will store face volume fluxes: U_f ⋅ S_f_vec
    rho::Float64,
    nu::Float64,
    Δt::Float64,
    mesh::AbstractMesh,
    pressure_linear_solver,  # Type placeholder for linear solver
    piso_settings::PISOSettings
)
    num_cells = length(mesh.cells)
    num_faces = length(mesh.faces)

    # Store U at n (U_old) for constructing H(U) and for the time derivative
    # Assuming U_field.old holds U at the previous time step (U^n)
    if isnothing(U_field.old)
        error("U_field.old (U at n) must be populated before calling solve_piso_step!")
    end
    U_n_data = U_field.old # This is U at time n

    # --- 1. Momentum Predictor Step --- 
    # Solve for U*: (A_U_diag) U* = H(U) - ∇p^n
    # where H(U) = A_U_offdiag U^n + Source_U + (Volume/Δt)U^n
    # and A_U = Diagonal + OffDiagonal comes from discretizing -∇⋅(UU) + ν∇²U

    # For simplicity, let's first define A_U_diag (implicit part of momentum equation)
    # A_U_diag_coeffs_scalar = (rho / Δt) .* ones(num_cells) # From rho * U/Δt
    # For nu*∇²U, if treated implicitly, its diagonal would add here.
    # For now, assume diffusion is explicit in H(U) or handled by a full matrix solve.
    # Let A_U_diag be rho * CellVolume / Δt for this simplified PISO variant.
    A_U_diag_scalar_per_cell = [rho * cell.volume / Δt for cell in mesh.cells]

    # Construct H(U) - all terms in momentum eq except pressure gradient and implicit unsteady
    # H(U)_component = - rho * fvc.div(phi_U_component, U_component) + fvc.laplacian(mu, U_component) + Source_terms
    # This H(U) should be cell-centered vector values.
    H_U_data = Vector{eltype(U_field.data)}(undef, num_cells) # Array of SVectors

    # Calculate H(U) - Placeholder for detailed calculation
    # This typically involves: 
    #   - Explicit convection term: -∇⋅(ρU^n U^n)
    #   - Explicit diffusion term: ∇⋅(μ∇U^n)
    #   - Source terms (gravity, etc.)
    #   - The U^n/Δt term from the other side of the implicit unsteady part
    # For now, a conceptual placeholder:
    for i in 1:num_cells
        # H_U_data[i] = compute_explicit_terms_for_cell_i(U_n_data[i], ..., rho, nu, mesh, i)
        # plus (rho * mesh.cells[i].volume / Δt) * U_n_data[i]
        H_U_data[i] = (rho * mesh.cells[i].volume / Δt) * U_n_data[i] # Simplistic: only old term
        # TODO: Add explicit convection, diffusion, sources to H_U_data
    end
    # Call H(U) computation function to add other explicit terms to H_U_data
    compute_H_U!(H_U_data, U_n_field, rho, nu, Δt, mesh, current_time=current_time)

    # Compute ∇p_n using fvc.grad. p_field is the pressure at time n (p_n).
    # TODO: The gradient scheme should ideally be passed as an argument or part of solver settings.
    grad_scheme_p_n = GaussGradient() # Defaulting to GaussGradient
    grad_p_n_field = fvc.grad(p_n_field, grad_scheme_p_n, current_time=current_time) # Use p_n_field for pressure at time n

    U_star_data = Vector{SVector{length(eltype(U_field.data)), eltype(eltype(U_field.data))}}(undef, num_cells)
    for i in 1:num_cells
        # Momentum predictor equation:
        # A_U_diag_scalar_per_cell[i] * U_star_data[i] = H_U_data[i] - grad_p_n_field.data[i] * mesh.cells[i].volume
        # where A_U_diag_scalar_per_cell[i] = rho * mesh.cells[i].volume / Δt
        # and H_U_data[i] contains terms like (rho*Vol/Δt)U_n_i, Vol*(∇⋅(μ∇U_n))_i etc., already multiplied by volume.
        
        vol_grad_p_term = grad_p_n_field.data[i] * mesh.cells[i].volume
        RHS_for_U_star = H_U_data[i] - vol_grad_p_term
        
        # Element-wise division for SVector as A_U_diag_scalar_per_cell is scalar
        U_star_data[i] = RHS_for_U_star / A_U_diag_scalar_per_cell[i]
    end

    # Calculate face fluxes from U_star (phi_star_flux_data)
    # These are volumetric fluxes: U_f* ⋅ S_f_vec
    phi_star_flux_data = zeros(Float64, num_faces)
    # TODO: Interpolate U_star_data to faces and compute dot product with face normal area vector
    temp_U_star_field = VectorField(:Ustar, mesh, U_star_data, U_field.boundary_conditions) # Use U_field's BCs as a guess for U*
    compute_face_volumetric_fluxes!(phi_star_flux_data, temp_U_star_field, mesh, current_time=current_time)

    # --- Pressure Correction Loop (n_correctors times) ---
    p_prime_data = zeros(Float64, num_cells) # Pressure correction field data
    p_current_data = deepcopy(p_field.data) # Pressure at start of correction loops

    for corrector_iter in 1:piso_settings.n_correctors
        # --- 2. Pressure Equation Construction ---
        # Solve: ∇⋅( (Vol / A_U_diag) ∇p' ) = ∇⋅U*  (or ∇⋅phi_star_flux_data for faces)
        
        # Coefficient for Laplacian of p': gamma_p_prime = CellVolume / A_U_diag_scalar_per_cell
        # This needs to be interpolated to faces if A_U_diag is cell-centered.
        # For now, assume A_U_diag_scalar_per_cell can be used to form a scalar gamma for fvm.laplacian
        # This is a simplification. gamma_p_prime should be a face field.
        # gamma_for_p_laplacian_data = [mesh.cells[i].volume / A_U_diag_scalar_per_cell[i] for i in 1:num_cells]
        # gamma_for_p_laplacian_field = ScalarField(:gamma_p, mesh, gamma_for_p_laplacian_data, Dict())
        # A_p_prime_matrix, b_p_prime_sources = fvm.laplacian(gamma_for_p_laplacian_field, p_prime_template_field)
        # For constant density, this is often ∇⋅( (Δt/ρ) ∇p' ) = ∇⋅U*
        # So gamma_p_prime = Δt/ρ (if A_U_diag was Vol*rho/Δt, then Vol/A_U_diag = Δt/rho)
        
        gamma_p_prime_const = Δt / rho # Constant for the whole domain

        # Create a temporary field for p' to pass to fvm.laplacian
        # Boundary conditions for p' are typically zero Neumann ( homogeneousNeumann )
        p_prime_bc = Dict{String, AbstractBoundaryCondition}()
        for patch_name in keys(mesh.boundaries)
            p_prime_bc[patch_name] = NeumannBC((x,y,z,t) -> 0.0)
        end
        p_prime_template_field = ScalarField(:p_prime, mesh, p_prime_data, p_prime_bc)

        A_p_prime_matrix, b_p_prime_explicit_sources = fvm.laplacian(gamma_p_prime_const, p_prime_template_field, current_time=current_time)
        
        # RHS for pressure correction equation: ∇⋅(phi_star_flux_data)
        # Need a ScalarField for phi_star_flux_data to pass to fvm.div_flux
        # This assumes phi_star_flux_data is already total flux per face.
        phi_star_face_field_temp = ScalarField(:phi_star_flux, mesh, phi_star_flux_data, Dict()) # Data is face values
        RHS_p_prime = fvm.div_flux(phi_star_face_field_temp, mesh) # Returns cell-centered divergence

        # Full source for pressure equation: RHS_p_prime - b_p_prime_explicit_sources (from non-homo Neumann BCs in laplacian)
        source_vector_p_prime = RHS_p_prime .- b_p_prime_explicit_sources

        # Solve A_p_prime_matrix * p_prime_data = source_vector_p_prime
        # Initialize p_prime_data if it's the first guess for the solver
        # Some solvers might use it as an initial guess. For now, assume it's zeroed or handled by solver.
        if size(A_p_prime_matrix,1) == num_cells && size(A_p_prime_matrix,2) == num_cells && length(source_vector_p_prime) == num_cells
            # Ensure p_prime_data is correctly sized for the solver if it's used as an initial guess / output vector
            if length(p_prime_data) != num_cells 
                p_prime_data = zeros(Float64, num_cells)
            end
            solver_result = solve!(pressure_linear_solver, A_p_prime_matrix, p_prime_data, source_vector_p_prime)
            # solve! typically updates p_prime_data in-place. If it returns a new vector:
            # p_prime_data = solver_result.x 
            # Assuming p_prime_data is updated in-place by solve! based on typical AbstractLinearSolver behavior
        else
            @warn "Pressure correction matrix or RHS has unexpected dimensions, skipping solve."
            fill!(p_prime_data, 0.0)
        end
        
        # Update pressure: p_new = p_old_at_iter_start + p_prime_accumulated
        # Or p_field.data .+= p_prime_data (if p' is correction to current p)
        # Standard PISO: p_new = p_previous_iter_p + p_prime
        p_field.data = p_current_data .+ p_prime_data # p_current_data is p from before this corrector loop
                                                   # If multiple correctors, p_current_data should be p from previous corrector.
                                                   # Let's adjust: p_field.data is updated iteratively.
        if corrector_iter == 1
            p_field.data = p_current_data .+ p_prime_data # p_current_data is p^n
        else
            # p_field.data was p from previous corrector, add current p_prime
            p_field.data .+= p_prime_data 
        end

        # --- 3. Velocity Corrector --- 
        # U** = U* - (Vol / A_U_diag) ∇p'  = U* - (Δt/ρ) ∇p'
        p_prime_field_for_grad = ScalarField(:p_prime_grad, mesh, p_prime_data, p_prime_bc)
        grad_p_prime = fvc.grad(p_prime_field_for_grad, GaussGradient(), current_time=current_time)
        
        # Store corrected velocity in U_field.data
        for i in 1:num_cells
            # U_field.data[i] = U_star_data[i] - (mesh.cells[i].volume / A_U_diag_scalar_per_cell[i]) .* grad_p_prime.data[i]
            U_field.data[i] = U_star_data[i] - (Δt/rho) .* grad_p_prime.data[i]
        end
        
        # Update face fluxes (phi_double_star) using corrected U_field.data for the next iteration or for output
        # phi_face_flux.data = calculate_face_fluxes(U_field, mesh) # Placeholder
        # TODO: Re-calculate phi_star_flux_data using the new U_field.data if it's not the last corrector
        if corrector_iter < piso_settings.n_correctors
            # U_field.data now holds U** (or U* for the next iteration)
            compute_face_volumetric_fluxes!(phi_star_flux_data, U_field, mesh, current_time=current_time)
        end
    end # End PISO corrector loop

    # Final face flux calculation for output (e.g. phi_face_flux.data)
    compute_face_volumetric_fluxes!(phi_face_flux.data, U_field, mesh, current_time=current_time)

end

# Computes explicit contributions (convection, diffusion, sources) to H(U)
# and adds them to H_U_data.
# H_U_data is pre-initialized with (rho * Vol / Δt) * U_n_data.
function compute_H_U!(
    H_U_data::Vector{<:SVector},  # Output: Modified with explicit terms
    U_n_field::VectorField,       # Velocity at time n (U^n)
    rho::Float64, nu::Float64, Δt::Float64, mesh::AbstractMesh;
    current_time::Float64 = 0.0 # For time-dependent BCs in fvc operators
    # TODO: Pass appropriate fvc schemes for convection and diffusion
)
    num_cells = length(mesh.cells)
    mu = nu * rho
    num_dims = length(eltype(U_n_field.data)) # e.g., 2 for SVector{2,T}, 3 for SVector{3,T}

    # --- Helper function (conceptual) for extracting scalar component from VectorField ---
    # function extract_scalar_component(vf::VectorField, component_idx::Int)
    #     s_data = [v[component_idx] for v in vf.data]
    #     # Boundary conditions for scalar component might need careful handling based on vector BCs
    #     # For now, assume they can be naively copied or are handled by fvc operators.
    #     return ScalarField(Symbol(string(vf.name)*"_comp$(component_idx)"), vf.mesh, s_data, vf.boundary_conditions)
    # end

    # --- Diffusion Term: + Vol * ∇⋅(μ∇U^n) ---
    # This term is added to H_U_data.
    # H_U_data_new[i] = H_U_data_old[i] + mesh.cells[i].volume * (∇⋅(μ∇U^n))_i
    # where (∇⋅(μ∇U^n))_i is a vector, computed component-wise.

    # For each component k = 1 to num_dims:
    #   1. U_k_field = extract_scalar_component(U_n_field, k)
    #   2. laplacian_U_k_field = Numerics.fvc.laplacian(mu, U_k_field, SomeLaplacianScheme())
    #      (This fvc.laplacian must return a ScalarField of cell-centered ∇⋅(μ∇U_k) values)
    #   3. For i in 1:num_cells:
    #        H_U_data[i] = setindex(H_U_data[i], 
    #                               H_U_data[i][k] + laplacian_U_k_field.data[i] * mesh.cells[i].volume, 
    #                               k) # Adds to the k-th component of the SVector
    # Actual implementation for Diffusion Term:
    for k_comp in 1:num_dims
        # 1. Extract scalar component field U_k from U_n_field
        U_k_field = Core.extract_scalar_component(U_n_field, k_comp, component_name_suffix="_n")

        # 2. Compute ∇⋅(μ∇U_k) using fvc.laplacian
        # fvc.laplacian returns cell-centered values of ∇⋅(γ∇φ)
        laplacian_U_k_scalar_field = fvc.laplacian(mu, U_k_field, DefaultFvcLaplacian(), current_time=current_time)
        
        # 3. Add to H_U_data (H_U_data already contains (rho*Vol/Δt)U_n)
        # H_U_data_new[i][k_comp] = H_U_data_old[i][k_comp] + (∇⋅(μ∇U_k))_i * Vol_i
        for i_cell in 1:num_cells
            current_vec_val = H_U_data[i_cell]
            laplacian_term_val = laplacian_U_k_scalar_field.data[i_cell] * mesh.cells[i_cell].volume
            new_component_val = current_vec_val[k_comp] + laplacian_term_val
            H_U_data[i_cell] = setindex(current_vec_val, new_component_val, k_comp)
        end
    end
    # println("compute_H_U!: Diffusion term processed.") # For debugging

    # --- Convection Term: - Vol * ρ ∇⋅(U^n U^n) ---
    # This term is subtracted from H_U_data.
    # H_U_data_new[i] = H_U_data_old[i] - mesh.cells[i].volume * (ρ ∇⋅(U^n U^n))_i
    # where (ρ ∇⋅(U^n U^n))_i is a vector.

    # This typically involves:
    #   1. Numerics.fvc.convection_term(rho, U_n_field, SomeConvectionScheme())
    #      (This fvc.convection_term should return a VectorField of cell-centered ρ∇⋅(UU) values)
    #   2. Let conv_vector_field = result of above.
    #   3. For i in 1:num_cells:
    #        H_U_data[i] = H_U_data[i] - conv_vector_field.data[i] * mesh.cells[i].volume
    # Actual implementation for Convection Term (using placeholder fvc.convection_term):
    # 1. Define the convection scheme to use.
    #    For now, using CentralDifferencing as a placeholder interpolation within StandardConvectionScheme.
    conv_scheme = StandardConvectionScheme(CentralDifferencing())

    # 2. Call fvc.convection_term
    #    This is expected to return a VectorField of cell-centered ρ∇⋅(U^nU^n) values.
    conv_vector_field = fvc.convection_term(rho, U_n_field, conv_scheme, current_time=current_time)

    # 3. Subtract from H_U_data
    #    H_U_data_new[i] = H_U_data_old[i] - (ρ∇⋅(U^nU^n))_i * Vol_i
    for i_cell in 1:num_cells
        H_U_data[i_cell] = H_U_data[i_cell] - conv_vector_field.data[i_cell] * mesh.cells[i_cell].volume
    end
    # println("compute_H_U!: Convection term (placeholder) processed.") # For debugging

    # --- Other Source Terms (e.g., body forces) S_U ---
    # If there are other explicit source terms S_U (vector per cell):
    # H_U_data_new[i] = H_U_data_old[i] + S_U[i] * mesh.cells[i].volume
    # println("Placeholder: compute_H_U! - Add other source terms if any.")

    # Final H_U_data should be: (rho*Vol/Δt)U^n + Vol*(∇⋅(μ∇U^n)) - Vol*(ρ∇⋅(U^nU^n)) + Vol*S_U
    # println("compute_H_U! executed with placeholders for fvc calls.")
end

# Computes volumetric face fluxes (U_f ⋅ S_f)
function compute_face_volumetric_fluxes!(
    face_flux_data::Vector{Float64},  # Output: volumetric flux U_f ⋅ S_f for each face
    U_cell_field::VectorField,        # Input: cell-centered velocity field
    mesh::AbstractMesh;
    current_time::Float64 = 0.0,      # Input: current simulation time for time-dependent BCs
    interpolation_scheme::AbstractInterpolationScheme = CentralDifferencing() # Default scheme
)
    num_faces = length(mesh.faces)

    if !(eltype(U_cell_field.data) <: SVector)
        error("U_cell_field.data must contain SVector elements for compute_face_volumetric_fluxes!")
    end

    # 1. Interpolate cell-centered velocity to face centers
    # fvc.interpolate_vector_to_faces returns a Vector of SVectors, one for each face.
    U_f_vectors = fvc.interpolate_vector_to_faces(U_cell_field, interpolation_scheme, current_time=current_time)

    if length(U_f_vectors) != num_faces
        error("Interpolated face velocities vector length ($(length(U_f_vectors))) does not match number of faces ($(num_faces)).")
    end

    # 2. Compute dot product of U_f with face normal area vector S_f
    for f_idx in 1:num_faces
        face = mesh.faces[f_idx]
        U_at_face = U_f_vectors[f_idx]
        
        surface_vector = face.normal * face.area
        face_flux_data[f_idx] = dot(U_at_face, surface_vector)
    end
    # println("compute_face_volumetric_fluxes! executed using fvc.interpolate_vector_to_faces.") # For debugging
end

end # module IncompressibleSolvers
