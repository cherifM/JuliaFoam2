# src/Numerics/fvm.jl
module fvm

using ..Core # Access to Mesh, Field, BoundaryCondition types
using SparseArrays
using LinearAlgebra

# Placeholder for scheme types if specific fvm schemes are needed.
# For now, we assume schemes like CentralDifferencing might be implicitly used or passed.

"""
    laplacian(gamma::Number, field::ScalarField)
    laplacian(gamma_field::ScalarField, field::ScalarField)

Constructs the sparse matrix `A` and source vector `b` for the implicit discretization
of the Laplacian term: ∇ ⋅ (γ∇φ).
The equation is of the form Aφ = b.

Handles Dirichlet and Neumann boundary conditions.
"""
function laplacian(gamma_val::Number, phi_field::ScalarField; current_time::Float64 = 0.0)
    mesh = phi_field.mesh
    num_cells = length(mesh.cells)

    # Ensure boundary conditions are defined for all boundary patches
    # This is a simplified check; a more robust one might be needed
    for (patch_name, faces_indices) in mesh.boundaries
        if !haskey(phi_field.boundary_conditions, patch_name)
            error("Boundary condition for patch '$patch_name' not found in field '$(phi_field.name)'")
        end
    end

    I = Int[] # Row indices for sparse matrix
    J = Int[] # Column indices for sparse matrix
    V = Float64[] # Values for sparse matrix
    b = zeros(Float64, num_cells)

    # Iterate over all faces
    for face_idx in 1:length(mesh.faces)
        face = mesh.faces[face_idx]
        owner_cell_idx = face.owner
        
        # Face normal vector (points from owner to neighbor)
        # S_f_vec = face.normal * face.area # Not directly used in this formulation yet
        
        if face.boundary
            # Boundary face
            bc = nothing
            # Find which boundary patch this face belongs to
            for (patch_name, faces_indices) in mesh.boundaries
                if face_idx in faces_indices
                    bc = phi_field.boundary_conditions[patch_name]
                    break
                end
            end
            if isnothing(bc)
                error("Face $face_idx is a boundary face but no BC found.")
            end

            # Distance from owner cell center to face center (approximation for d_perp)
            dist_to_face = norm(face.center - mesh.cells[owner_cell_idx].center) 
            dist_to_face = max(dist_to_face, 1e-9) # Avoid division by zero

            coeff_bc = gamma_val * face.area / dist_to_face

            if typeof(bc) == DirichletBC
                # Contribution to A[P,P] * φ_P = ... - γ * φ_face / δ_P * Area_f
                # A_pp contribution: - γ * Area_f / δ_P
                push!(I, owner_cell_idx); push!(J, owner_cell_idx); push!(V, -coeff_bc)
                
                # Source term part: γ * bc.value * Area_f / δ_P
                b[owner_cell_idx] += coeff_bc * bc.value(face.center..., current_time)

            elseif typeof(bc) == NeumannBC
                # Gradient boundary condition: (∇φ ⋅ n)_face = g_spec
                # Flux term: γ * g_spec * Area_f
                # This is a source term for the owner cell equation.
                specified_gradient_val = bc.gradient(face.center..., current_time) # This is dφ/dn
                b[owner_cell_idx] += gamma_val * specified_gradient_val * face.area
                
            # elseif typeof(bc) == RobinBC
                # α φ + β (∇φ ⋅ n) = γ_func
                # TODO: Implement Robin BC
            else
                error("Unsupported boundary condition type: $(typeof(bc))")
            end

        else
            # Internal face
            neighbor_cell_idx = face.neighbor

            d_vec = mesh.cells[neighbor_cell_idx].center - mesh.cells[owner_cell_idx].center
            dist_centers = norm(d_vec)
            dist_centers = max(dist_centers, 1e-9)
            
            # Standard central difference coefficient for orthogonal meshes
            coeff_internal = gamma_val * face.area / dist_centers

            # Owner cell (P) contributions
            push!(I, owner_cell_idx); push!(J, owner_cell_idx); push!(V, -coeff_internal) # Diagonal term for P from this face
            push!(I, owner_cell_idx); push!(J, neighbor_cell_idx); push!(V, coeff_internal)  # Off-diagonal term for P due to N

            # Neighbor cell (N) contributions
            push!(I, neighbor_cell_idx); push!(J, neighbor_cell_idx); push!(V, -coeff_internal) # Diagonal term for N from this face
            push!(I, neighbor_cell_idx); push!(J, owner_cell_idx); push!(V, coeff_internal)  # Off-diagonal term for N due to P
        end
    end
    
    # The sparse constructor automatically sums V values for duplicate (I,J) pairs.
    A = sparse(I, J, V, num_cells, num_cells)

    return A, b
end

function laplacian(gamma_field::ScalarField, phi_field::ScalarField; current_time::Float64 = 0.0)
    # TODO: Implement version where gamma is also a field.
    # This would involve interpolating gamma to face centers.
    if all(g -> g == gamma_field.data[1], gamma_field.data)
        return laplacian(gamma_field.data[1], phi_field, current_time=current_time)
    else
        error("fvm.laplacian with spatially varying gamma (ScalarField) is not yet implemented.")
    end
end


"""
    div_flux(face_total_flux_field::ScalarField, mesh::AbstractMesh)

Computes the divergence of a total flux defined at face centers.
`face_total_flux_field.data[f]` = total flux through face `f` (e.g., U_f ⋅ S_f).
Positive flux is out of owner, into neighbor.
Returns a source vector `s` for cell centers, where s_P = ∑_faces_of_P (flux_f).
Used for terms like ∇⋅(ρU) or ∇⋅(U) on the RHS of equations.
`face_total_flux_field.data` should store scalar total flux values for each face.
"""
function div_flux(face_total_flux_field::ScalarField, mesh::AbstractMesh)
    # This assumes face_total_flux_field.data is a vector of length num_faces
    # and that its 'mesh' attribute might be irrelevant or a dummy for this specific use.
    # A dedicated FaceScalarField type would be cleaner.
    if length(face_total_flux_field.data) != length(mesh.faces)
         error("face_total_flux_field data length does not match number of faces in mesh.")
    end

    num_cells = length(mesh.cells)
    s = zeros(Float64, num_cells)

    for face_idx in 1:length(mesh.faces)
        face = mesh.faces[face_idx]
        flux_val_at_face = face_total_flux_field.data[face_idx] # Total flux through the face

        # Flux is positive if leaving owner, negative if entering owner.
        # So, for owner cell P, sum of fluxes is sum(F_f)
        s[face.owner] += flux_val_at_face
        
        # For neighbor cell N, flux_val_at_face (which is F_owner->neighbor) is an inflow.
        # So, its contribution to sum(F_f) for cell N is -flux_val_at_face.
        if !face.boundary
            s[face.neighbor] -= flux_val_at_face
        end
    end
    return s
end

"""
    ddt(phi_field::ScalarField, phi_old_field::ScalarField, Δt::Float64)

Computes coefficients for the time derivative term (∂φ/∂t) using Euler implicit:
(φⁿ⁺¹ - φⁿ)/Δt for a generic scalar field φ.
Returns (A_diag_coeffs, b_source_terms) such that the term contributes
`A_diag_coeffs .* φⁿ⁺¹` to the LHS and `b_source_terms` to the RHS.
`A_diag_coeffs = (1/Δt)` for each cell.
`b_source_terms = (1/Δt) * φⁿ_data` for each cell.
"""
function ddt(phi_field::ScalarField, phi_old_field::ScalarField, Δt::Float64)
    if Δt <= 0
        error("Δt must be positive for ddt.")
    end
    # Assuming phi_field.mesh and phi_old_field.mesh are the same
    num_cells = length(phi_field.mesh.cells)
    
    # Cell volumes are implicitly V_P / V_P = 1 here. If equations are multiplied by V_P, adjust accordingly.
    # For (φⁿ⁺¹ - φⁿ)/Δt * V_P, then A_diag = V_P/Δt, b_source = V_P/Δt * φⁿ
    # Current form assumes the equation is NOT multiplied by cell volume V_P yet.
    A_diag_coeffs = (1.0 / Δt) .* ones(num_cells)
    b_source_terms = (1.0 / Δt) .* phi_old_field.data # data is assumed to be cell-centered values
    
    return A_diag_coeffs, b_source_terms
end


end # module fvm
