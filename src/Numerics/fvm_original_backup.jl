# src/Numerics/fvm.jl
module fvm

using ...CFDCore # Access to Mesh, Field, BoundaryCondition types
using ...CFDCore: AbstractMesh, ScalarField, VectorField, Field, AbstractBoundaryCondition, DirichletBC, NeumannBC
using SparseArrays
using LinearAlgebra

# Interpolation schemes for div operator
abstract type AbstractInterpolationScheme end

struct UpwindScheme <: AbstractInterpolationScheme end
struct CentralDifferencingScheme <: AbstractInterpolationScheme end
struct LinearUpwindScheme <: AbstractInterpolationScheme end
struct LimitedLinearScheme <: AbstractInterpolationScheme 
    limiter::Float64
    LimitedLinearScheme(limiter::Float64 = 1.0) = new(limiter)
end

# Matrix type for finite volume discretization
mutable struct FvMatrix{T}
    A::SparseMatrixCSC{T,Int}
    b::Vector{T}
end

"""
    laplacian(gamma::Number, field::ScalarField)
    laplacian(gamma_field::ScalarField, field::ScalarField)

Constructs the sparse matrix `A` and source vector `b` for the implicit discretization
of the Laplacian term: -∇ ⋅ (γ∇φ).

IMPORTANT: This function returns the matrix for -∇²φ (negative Laplacian), which is
the standard FVM convention. To solve ∇²φ = f, you need to solve -A*φ = f.

The equation is of the form Aφ = b, where A represents -∇·(γ∇φ).

Handles Dirichlet and Neumann boundary conditions.
Includes non-orthogonal correction for skewed meshes.
"""
function laplacian(gamma_val::Number, phi_field::ScalarField; current_time::Float64 = 0.0, non_orthogonal_correction::Bool = true)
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

    # Check mesh quality
    max_non_orthogonality = 0.0
    has_significant_non_orthogonality = false

    # Iterate over all faces
    for face_idx in 1:length(mesh.faces)
        face = mesh.faces[face_idx]
        owner_cell_idx = face.owner  # Already 1-based indexing
        
        # Face normal vector (points from owner to neighbor)
        S_f_vec = face.normal * face.area  # Area vector
        mag_S_f = face.area # Area magnitude
        
        if face.boundary
            # Boundary face handling
            bc = nothing
            # Find which boundary patch this face belongs to
            bc_patch_name = ""
            for (patch_name, faces_indices) in mesh.boundaries
                if face_idx in faces_indices
                    bc_patch_name = patch_name
                    if haskey(phi_field.boundary_conditions, patch_name)
                        bc = phi_field.boundary_conditions[patch_name]
                        break
                    end
                end
            end
            if isnothing(bc)
                # Use a default boundary condition if not found
                bc = NeumannBC((x,y,z,t) -> 0.0)
                @warn "Face $face_idx is a boundary face but no BC found. Using default Neumann BC."
            end

            # Distance from owner cell center to face center (perpendicular distance)
            dist_to_face = norm(face.center - mesh.cells[owner_cell_idx].center) 
            dist_to_face = max(dist_to_face, 1e-9) # Avoid division by zero

            # Diffusion coefficient for this face
            coeff_bc = gamma_val * face.area / dist_to_face

            if bc isa DirichletBC
                # For Laplacian: diagonal gets positive contribution (standard FVM formulation)
                # A_pp contribution: γ * Area_f / δ_P
                push!(I, owner_cell_idx); push!(J, owner_cell_idx); push!(V, coeff_bc)
                
                # Source term part: γ * bc.value * Area_f / δ_P
                b[owner_cell_idx] += coeff_bc * bc.value(face.center..., current_time)

            elseif bc isa NeumannBC
                # Gradient boundary condition: (∇φ ⋅ n)_face = g_spec
                # Flux term: γ * g_spec * Area_f
                specified_gradient_val = bc.gradient(face.center..., current_time) # This is dφ/dn
                b[owner_cell_idx] += gamma_val * specified_gradient_val * face.area
                
            # elseif typeof(bc) == RobinBC
                # α φ + β (∇φ ⋅ n) = γ_func
                # TODO: Implement Robin BC
            else
                error("Unsupported boundary condition type: $(typeof(bc))")
            end

        else
            # Internal face handling
            neighbor_cell_idx = face.neighbor  # Already 1-based indexing

            # Vector from owner to neighbor
            d_vec = mesh.cells[neighbor_cell_idx].center - mesh.cells[owner_cell_idx].center
            dist_centers = norm(d_vec)  # Distance between cell centers
            dist_centers = max(dist_centers, 1e-9)  # Avoid division by zero
            
            # Calculate non-orthogonality angle
            unit_d = d_vec / dist_centers  # Unit vector from P to N
            unit_n = face.normal / norm(face.normal)  # Unit normal vector
            cos_angle = dot(unit_d, unit_n)
            angle = acos(min(1.0, max(-1.0, cos_angle))) * 180 / π
            non_orthogonality = angle  # For orthogonal mesh, angle should be 0°
            
            # Update max non-orthogonality
            max_non_orthogonality = max(max_non_orthogonality, abs(non_orthogonality))
            if abs(non_orthogonality) > 5.0
                has_significant_non_orthogonality = true
            end
            
            if non_orthogonal_correction && abs(non_orthogonality) > 5.0
                # Non-orthogonal correction
                # Decompose d_vec into orthogonal and non-orthogonal parts
                d_orthogonal = dot(d_vec, unit_n) * unit_n
                d_non_orthogonal = d_vec - d_orthogonal
                
                # Orthogonal coefficient (implicit part)
                dist_orthogonal = norm(d_orthogonal)
                dist_orthogonal = max(dist_orthogonal, 1e-9)
                coeff_orthogonal = gamma_val * face.area / dist_orthogonal
                
                # Owner cell (P) contributions - orthogonal part
                # For Laplacian: diagonal positive, off-diagonal negative (standard FVM convention)
                push!(I, owner_cell_idx); push!(J, owner_cell_idx); push!(V, coeff_orthogonal)
                push!(I, owner_cell_idx); push!(J, neighbor_cell_idx); push!(V, -coeff_orthogonal)
                
                # Neighbor cell (N) contributions - orthogonal part
                push!(I, neighbor_cell_idx); push!(J, neighbor_cell_idx); push!(V, coeff_orthogonal)
                push!(I, neighbor_cell_idx); push!(J, owner_cell_idx); push!(V, -coeff_orthogonal)
                
                # Non-orthogonal correction (explicit part - added to source term)
                if norm(d_non_orthogonal) / dist_centers > 0.1  # Significant non-orthogonality
                    # Iterative approach - use interpolated gradient at face
                    # This is explicit in SIMPLE algorithm iterations
                    grad_face = (phi_field.data[neighbor_cell_idx] - phi_field.data[owner_cell_idx]) / dist_centers
                    
                    # Non-orthogonal flux correction - dot product with non-orthogonal component
                    non_orthogonal_flux = gamma_val * face.area * grad_face * dot(d_non_orthogonal, unit_n) / dist_orthogonal
                    
                    # Apply correction via source terms
                    b[owner_cell_idx] -= non_orthogonal_flux   # Subtract from owner
                    b[neighbor_cell_idx] += non_orthogonal_flux  # Add to neighbor
                end
            else
                # Standard central difference coefficient for orthogonal meshes
                coeff_internal = gamma_val * face.area / dist_centers

                # Add entries with correct signs (standard FVM convention)
                # For Laplacian: diagonal positive, off-diagonal negative
                push!(I, owner_cell_idx); push!(J, owner_cell_idx); push!(V, coeff_internal)
                push!(I, owner_cell_idx); push!(J, neighbor_cell_idx); push!(V, -coeff_internal)

                # Neighbor cell (N) contributions
                push!(I, neighbor_cell_idx); push!(J, neighbor_cell_idx); push!(V, coeff_internal)
                push!(I, neighbor_cell_idx); push!(J, owner_cell_idx); push!(V, -coeff_internal)
            end
        end
    end
    
    # Store mesh non-orthogonality info in mesh object for later use
    # This requires a way to cache this info - for now, just print a warning
    if has_significant_non_orthogonality
        @info "Mesh has significant non-orthogonality (max = $(round(max_non_orthogonality, digits=2)) degrees). Using correction."
    end
    
    # The sparse constructor automatically sums V values for duplicate (I,J) pairs.
    A = sparse(I, J, V, num_cells, num_cells)

    return FvMatrix(A, b)
end

function laplacian(gamma_field::ScalarField, phi_field::ScalarField; current_time::Float64 = 0.0, non_orthogonal_correction::Bool = true)
    # TODO: Implement version where gamma is also a field.
    # This would involve interpolating gamma to face centers.
    if all(g -> g == gamma_field.data[1], gamma_field.data)
        return laplacian(gamma_field.data[1], phi_field; current_time=current_time, non_orthogonal_correction=non_orthogonal_correction)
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
        s[face.owner] += flux_val_at_face  # Already 1-based indexing
        
        # For neighbor cell N, flux_val_at_face (which is F_owner->neighbor) is an inflow.
        # So, its contribution to sum(F_f) for cell N is -flux_val_at_face.
        if !face.boundary
            s[face.neighbor] -= flux_val_at_face  # Already 1-based indexing
        end
    end
    # Convert to FvMatrix format with zero matrix (this is a pure source term)
    A = spzeros(Float64, num_cells, num_cells)
    return FvMatrix(A, s)
end

"""
    ddt(phi_field::ScalarField, phi_old_field::ScalarField, Δt::Float64; scheme::Symbol=:euler_implicit)

Computes coefficients for the time derivative term (∂φ/∂t) using various time discretization schemes:
- :euler_implicit: (φⁿ⁺¹ - φⁿ)/Δt (default)
- :crank_nicolson: (φⁿ⁺¹ - φⁿ)/Δt with θ = 0.5 blending

Returns (A_diag_coeffs, b_source_terms) such that the term contributes
`A_diag_coeffs .* φⁿ⁺¹` to the LHS and `b_source_terms` to the RHS.
"""
function ddt(phi_field::ScalarField, phi_old_field::ScalarField, Δt::Float64; scheme::Symbol=:euler_implicit)
    if Δt <= 0
        error("Δt must be positive for ddt.")
    end
    # Assuming phi_field.mesh and phi_old_field.mesh are the same
    num_cells = length(phi_field.mesh.cells)
    
    if scheme == :euler_implicit
        # Standard Euler implicit: (φⁿ⁺¹ - φⁿ)/Δt
        A_diag_coeffs = (1.0 / Δt) .* ones(num_cells)
        b_source_terms = (1.0 / Δt) .* phi_old_field.data
        
    elseif scheme == :crank_nicolson
        # Crank-Nicolson with θ = 0.5: θ*(φⁿ⁺¹ - φⁿ)/Δt + (1-θ)*(φⁿ - φⁿ⁻¹)/Δt
        # For first order: (φⁿ⁺¹ - φⁿ)/Δt with implicit coefficient 1/Δt
        θ = 0.5
        A_diag_coeffs = (θ / Δt) .* ones(num_cells)
        b_source_terms = (θ / Δt) .* phi_old_field.data
        
    else
        error("Unsupported time discretization scheme: $scheme. Available: :euler_implicit, :crank_nicolson")
    end
    
    # Build diagonal matrix for time derivative
    A = spdiagm(A_diag_coeffs)
    return FvMatrix(A, b_source_terms)
end

"""
    ddt(phi_field::ScalarField, phi_old_field::ScalarField, phi_older_field::ScalarField, Δt::Float64; scheme::Symbol=:crank_nicolson)

Three-level time discretization schemes for higher-order accuracy.
Requires φⁿ, φⁿ⁻¹, and φⁿ⁻² for multi-step schemes.
"""
function ddt(phi_field::ScalarField, phi_old_field::ScalarField, phi_older_field::ScalarField, Δt::Float64; scheme::Symbol=:crank_nicolson)
    if Δt <= 0
        error("Δt must be positive for ddt.")
    end
    num_cells = length(phi_field.mesh.cells)
    
    if scheme == :crank_nicolson
        # Three-level Crank-Nicolson: (3φⁿ⁺¹ - 4φⁿ + φⁿ⁻¹)/(2Δt)
        A_diag_coeffs = (3.0 / (2.0 * Δt)) .* ones(num_cells)
        b_source_terms = (4.0 / (2.0 * Δt)) .* phi_old_field.data - (1.0 / (2.0 * Δt)) .* phi_older_field.data
        
    elseif scheme == :adams_bashforth
        # Second-order Adams-Bashforth: (φⁿ⁺¹ - φⁿ)/Δt = 1.5*f(φⁿ) - 0.5*f(φⁿ⁻¹)
        # This is for explicit schemes, so only source term contribution
        A_diag_coeffs = (1.0 / Δt) .* ones(num_cells)
        b_source_terms = (1.0 / Δt) .* phi_old_field.data
        
    else
        error("Unsupported three-level time discretization scheme: $scheme. Available: :crank_nicolson, :adams_bashforth")
    end
    
    A = spdiagm(A_diag_coeffs)
    return FvMatrix(A, b_source_terms)
end


"""
    grad(field::ScalarField)

Constructs the sparse matrix `A` and source vector `b` for the implicit discretization
of the gradient term: ∇φ.
Returns an FvMatrix where the solution represents the gradient at cell centers.
"""
function grad(phi_field::ScalarField; current_time::Float64 = 0.0)
    mesh = phi_field.mesh
    num_cells = length(mesh.cells)
    
    # For gradient, we need to solve for gradient components at cell centers
    # This creates a system where Ax = b and x contains gradient values
    # The implementation here is simplified - full implementation would handle
    # proper gradient reconstruction schemes
    
    I = Int[] 
    J = Int[] 
    V = Float64[] 
    b = zeros(Float64, num_cells)
    
    # Simple Green-Gauss gradient reconstruction
    for cell_idx in 1:num_cells
        cell = mesh.cells[cell_idx]
        
        # Diagonal coefficient (for stability)
        push!(I, cell_idx); push!(J, cell_idx); push!(V, 1.0)
        
        # Gradient contribution from faces
        gradient_contribution = 0.0
        for face_idx in 1:length(mesh.faces)
            face = mesh.faces[face_idx]
            
            if face.owner == cell_idx
                # This face belongs to current cell
                if face.boundary
                    # Boundary face - use boundary value
                    bc = nothing
                    for (patch_name, faces_indices) in mesh.boundaries
                        if face_idx in faces_indices
                            if haskey(phi_field.boundary_conditions, patch_name)
                                bc = phi_field.boundary_conditions[patch_name]
                                break
                            end
                        end
                    end
                    if isnothing(bc)
                        bc = NeumannBC((x,y,z,t) -> 0.0)
                    end
                    
                    if bc isa DirichletBC
                        face_value = bc.value(face.center..., current_time)
                        gradient_contribution += face_value * norm(face.normal)
                    end
                else
                    # Internal face - use neighbor value
                    neighbor_idx = face.neighbor
                    # Contribution: (phi_neighbor - phi_owner) * face_area / distance
                    push!(I, cell_idx); push!(J, neighbor_idx); push!(V, norm(face.normal) / cell.volume)
                    push!(I, cell_idx); push!(J, cell_idx); push!(V, -norm(face.normal) / cell.volume)
                end
            end
        end
        
        b[cell_idx] = gradient_contribution / cell.volume
    end
    
    A = sparse(I, J, V, num_cells, num_cells)
    return FvMatrix(A, b)
end

"""
    div(face_flux::ScalarField, field::ScalarField, scheme::AbstractInterpolationScheme)

Constructs the sparse matrix for implicit discretization of divergence term: ∇⋅(φU).
This is used for convection terms in transport equations.
Supports various interpolation schemes for different accuracy/stability trade-offs.
"""
function div(face_flux::ScalarField, phi_field::ScalarField; scheme::AbstractInterpolationScheme=UpwindScheme())
    mesh = phi_field.mesh
    num_cells = length(mesh.cells)
    
    if length(face_flux.data) != length(mesh.faces)
        error("face_flux data length does not match number of faces in mesh.")
    end
    
    I = Int[]
    J = Int[]
    V = Float64[]
    b = zeros(Float64, num_cells)
    
    # Iterate over faces to build convection matrix
    for face_idx in 1:length(mesh.faces)
        face = mesh.faces[face_idx]
        flux = face_flux.data[face_idx]
        
        if face.boundary
            # Boundary face
            owner_idx = face.owner  # Already 1-based indexing
            
            # Find boundary condition
            bc = nothing
            for (patch_name, faces_indices) in mesh.boundaries
                if face_idx in faces_indices
                    if haskey(phi_field.boundary_conditions, patch_name)
                        bc = phi_field.boundary_conditions[patch_name]
                        break
                    end
                end
            end
            if isnothing(bc)
                bc = NeumannBC((x,y,z,t) -> 0.0)
            end
            
            if bc isa DirichletBC
                # Fixed value boundary
                boundary_value = bc.value(face.center..., 0.0)
                b[owner_idx] += flux * boundary_value
            end
        else
            # Internal face - use specified scheme
            owner_idx = face.owner  # Already 1-based indexing
            neighbor_idx = face.neighbor  # Already 1-based indexing
            
            _apply_interpolation_scheme!(I, J, V, scheme, flux, owner_idx, neighbor_idx)
        end
    end
    
    A = sparse(I, J, V, num_cells, num_cells)
    return FvMatrix(A, b)
end

"""
Helper function to apply different interpolation schemes for internal faces.
"""
function _apply_interpolation_scheme!(I, J, V, scheme::UpwindScheme, flux, owner_idx, neighbor_idx)
    if flux > 0  # Flow from owner to neighbor
        # Upwind: use owner value
        push!(I, owner_idx); push!(J, owner_idx); push!(V, flux)
        push!(I, neighbor_idx); push!(J, owner_idx); push!(V, -flux)
    else  # Flow from neighbor to owner
        # Upwind: use neighbor value
        push!(I, owner_idx); push!(J, neighbor_idx); push!(V, flux)
        push!(I, neighbor_idx); push!(J, neighbor_idx); push!(V, -flux)
    end
end

function _apply_interpolation_scheme!(I, J, V, scheme::CentralDifferencingScheme, flux, owner_idx, neighbor_idx)
    # Central differencing: φ_face = 0.5*(φ_owner + φ_neighbor)
    coeff = 0.5 * flux
    
    # Owner contributions
    push!(I, owner_idx); push!(J, owner_idx); push!(V, coeff)
    push!(I, owner_idx); push!(J, neighbor_idx); push!(V, coeff)
    
    # Neighbor contributions (opposite sign due to divergence theorem)
    push!(I, neighbor_idx); push!(J, owner_idx); push!(V, -coeff)
    push!(I, neighbor_idx); push!(J, neighbor_idx); push!(V, -coeff)
end

function _apply_interpolation_scheme!(I, J, V, scheme::LinearUpwindScheme, flux, owner_idx, neighbor_idx)
    # Linear upwind: higher order upwind with gradient reconstruction
    # For now, fall back to upwind (full implementation requires gradient calculation)
    _apply_interpolation_scheme!(I, J, V, UpwindScheme(), flux, owner_idx, neighbor_idx)
end

function _apply_interpolation_scheme!(I, J, V, scheme::LimitedLinearScheme, flux, owner_idx, neighbor_idx)
    # Limited linear: blend between upwind and central differencing
    α = scheme.limiter  # α = 0: upwind, α = 1: central differencing
    
    # Upwind contribution
    if flux > 0
        push!(I, owner_idx); push!(J, owner_idx); push!(V, (1-α) * flux)
        push!(I, neighbor_idx); push!(J, owner_idx); push!(V, -(1-α) * flux)
    else
        push!(I, owner_idx); push!(J, neighbor_idx); push!(V, (1-α) * flux)
        push!(I, neighbor_idx); push!(J, neighbor_idx); push!(V, -(1-α) * flux)
    end
    
    # Central differencing contribution
    coeff = α * 0.5 * flux
    push!(I, owner_idx); push!(J, owner_idx); push!(V, coeff)
    push!(I, owner_idx); push!(J, neighbor_idx); push!(V, coeff)
    push!(I, neighbor_idx); push!(J, owner_idx); push!(V, -coeff)
    push!(I, neighbor_idx); push!(J, neighbor_idx); push!(V, -coeff)
end

"""
    convection(U_field::VectorField, phi_field::ScalarField)

Constructs implicit discretization for convection term: ∇⋅(Uφ).
This combines velocity field and scalar field for transport equations.
"""
function convection(U_field::VectorField, phi_field::ScalarField)
    mesh = phi_field.mesh
    num_faces = length(mesh.faces)
    
    # Calculate face fluxes from velocity field
    face_flux_data = zeros(Float64, num_faces)
    
    for face_idx in 1:num_faces
        face = mesh.faces[face_idx]
        
        if face.boundary
            # Boundary face - use owner cell velocity
            face_velocity = U_field.data[face.owner]  # Already 1-based indexing
            face_flux_data[face_idx] = dot(face_velocity, face.normal) * face.area
        else
            # Internal face - interpolate velocity
            owner_velocity = U_field.data[face.owner]  # Already 1-based indexing
            neighbor_velocity = U_field.data[face.neighbor]  # Already 1-based indexing
            face_velocity = 0.5 * (owner_velocity + neighbor_velocity)
            face_flux_data[face_idx] = dot(face_velocity, face.normal) * face.area
        end
    end
    
    # Create face flux field
    face_flux = ScalarField(:face_flux, mesh, face_flux_data, Dict{String, AbstractBoundaryCondition}())
    
    # Use div operator with face fluxes
    return div(face_flux, phi_field)
end

"""
    Sp(sp_field::ScalarField, phi_field::ScalarField)
    Sp(sp_val::Number, phi_field::ScalarField)

Constructs implicit source term contribution Sp*φ to the diagonal of the matrix.
In the linearized equation Aφ = b, this adds Sp to the diagonal entries of A.
Used for linearization of source terms like S(φ) ≈ Sp*φ + Su.
"""
function Sp(sp_val::Number, phi_field::ScalarField)
    mesh = phi_field.mesh
    num_cells = length(mesh.cells)
    
    # Create diagonal matrix with Sp values
    A = spdiagm(-sp_val .* ones(num_cells))  # Negative because it goes to LHS
    b = zeros(Float64, num_cells)
    
    return FvMatrix(A, b)
end

function Sp(sp_field::ScalarField, phi_field::ScalarField)
    mesh = phi_field.mesh
    num_cells = length(mesh.cells)
    
    if length(sp_field.data) != num_cells
        error("sp_field data length does not match number of cells in mesh.")
    end
    
    # Create diagonal matrix with spatially varying Sp values
    A = spdiagm(-sp_field.data)  # Negative because it goes to LHS
    b = zeros(Float64, num_cells)
    
    return FvMatrix(A, b)
end

"""
    Su(su_field::ScalarField)
    Su(su_val::Number, phi_field::ScalarField)

Constructs explicit source term contribution Su to the RHS vector.
In the linearized equation Aφ = b, this adds Su to the b vector.
Used for explicit parts of source terms like S(φ) ≈ Sp*φ + Su.
"""
function Su(su_val::Number, phi_field::ScalarField)
    mesh = phi_field.mesh
    num_cells = length(mesh.cells)
    
    # Create zero matrix and source vector with Su values
    A = spzeros(Float64, num_cells, num_cells)
    b = su_val .* ones(num_cells)
    
    return FvMatrix(A, b)
end

function Su(su_field::ScalarField)
    mesh = su_field.mesh
    num_cells = length(mesh.cells)
    
    # Create zero matrix and source vector with spatially varying Su values
    A = spzeros(Float64, num_cells, num_cells)
    b = copy(su_field.data)
    
    return FvMatrix(A, b)
end

# Matrix combination operators for FvMatrix
import Base: +, -, *

"""
    +(A::FvMatrix, B::FvMatrix)

Combines two FvMatrix objects by adding their matrices and source vectors.
"""
function +(A::FvMatrix{T}, B::FvMatrix{S}) where {T,S}
    R = promote_type(T, S)
    return FvMatrix{R}(A.A + B.A, A.b + B.b)
end

"""
    -(A::FvMatrix, B::FvMatrix)

Combines two FvMatrix objects by subtracting B from A.
"""
function -(A::FvMatrix{T}, B::FvMatrix{S}) where {T,S}
    R = promote_type(T, S)
    return FvMatrix{R}(A.A - B.A, A.b - B.b)
end

"""
    *(α::Number, A::FvMatrix)

Scales an FvMatrix by a scalar factor.
"""
function *(α::Number, A::FvMatrix{T}) where T
    R = promote_type(typeof(α), T)
    return FvMatrix{R}(α * A.A, α * A.b)
end

"""
    *(A::FvMatrix, α::Number)

Scales an FvMatrix by a scalar factor.
"""
function *(A::FvMatrix{T}, α::Number) where T
    return α * A
end

"""
    snGrad(phi_field::ScalarField)

Computes the surface normal gradient (snGrad) at face centers.
Returns a vector field containing the normal gradient at each face.
This is the component of the gradient normal to the face surface.
"""
function snGrad(phi_field::ScalarField; current_time::Float64 = 0.0)
    mesh = phi_field.mesh
    num_faces = length(mesh.faces)
    
    # Store normal gradient values for each face
    sn_grad_data = zeros(Float64, num_faces)
    
    for face_idx in 1:num_faces
        face = mesh.faces[face_idx]
        
        if face.boundary
            # Boundary face
            owner_idx = face.owner  # Already 1-based indexing
            
            # Find boundary condition
            bc = nothing
            for (patch_name, faces_indices) in mesh.boundaries
                if face_idx in faces_indices
                    if haskey(phi_field.boundary_conditions, patch_name)
                        bc = phi_field.boundary_conditions[patch_name]
                        break
                    end
                end
            end
            if isnothing(bc)
                bc = NeumannBC((x,y,z,t) -> 0.0)
            end
            
            if bc isa DirichletBC
                # For Dirichlet BC: snGrad = (phi_boundary - phi_owner) / distance
                boundary_value = bc.value(face.center..., current_time)
                owner_value = phi_field.data[owner_idx]
                distance = norm(face.center - mesh.cells[owner_idx].center)
                distance = max(distance, 1e-9)  # Avoid division by zero
                
                sn_grad_data[face_idx] = (boundary_value - owner_value) / distance
                
            elseif bc isa NeumannBC
                # For Neumann BC: snGrad is directly specified
                sn_grad_data[face_idx] = bc.gradient(face.center..., current_time)
            end
        else
            # Internal face
            owner_idx = face.owner  # Already 1-based indexing
            neighbor_idx = face.neighbor  # Already 1-based indexing
            
            # Central difference: snGrad = (phi_neighbor - phi_owner) / distance
            owner_value = phi_field.data[owner_idx]
            neighbor_value = phi_field.data[neighbor_idx]
            distance = norm(mesh.cells[neighbor_idx].center - mesh.cells[owner_idx].center)
            distance = max(distance, 1e-9)  # Avoid division by zero
            
            sn_grad_data[face_idx] = (neighbor_value - owner_value) / distance
        end
    end
    
    # Return as ScalarField with face data
    return ScalarField(:snGrad, mesh, sn_grad_data, Dict{String, AbstractBoundaryCondition}())
end

"""
    relax!(fv_matrix::FvMatrix, relaxation_factor::Float64)

Applies under-relaxation to an FvMatrix for improved iterative convergence.
Modifies the matrix in-place using: A_new = A/α, b_new = b + (1-α)/α * A_diag * φ_old
where α is the relaxation factor (0 < α ≤ 1).
"""
function relax!(fv_matrix::FvMatrix{T}, φ_old::Vector{T}, relaxation_factor::Float64) where T
    if !(0.0 < relaxation_factor <= 1.0)
        error("Relaxation factor must be between 0 and 1, got: $relaxation_factor")
    end
    
    if relaxation_factor ≈ 1.0
        return  # No relaxation needed
    end
    
    α = relaxation_factor
    A = fv_matrix.A
    b = fv_matrix.b
    
    # Extract diagonal entries
    A_diag = diag(A)
    
    # Apply under-relaxation
    # A_new = A/α
    fv_matrix.A = A / α
    
    # b_new = b + (1-α)/α * A_diag * φ_old
    fv_matrix.b = b + ((1.0 - α) / α) .* A_diag .* φ_old
    
    return nothing
end

"""
    relax(fv_matrix::FvMatrix, relaxation_factor::Float64)

Non-mutating version of relax! that returns a new relaxed FvMatrix.
"""
function relax(fv_matrix::FvMatrix{T}, φ_old::Vector{T}, relaxation_factor::Float64) where T
    new_matrix = FvMatrix(copy(fv_matrix.A), copy(fv_matrix.b))
    relax!(new_matrix, φ_old, relaxation_factor)
    return new_matrix
end

"""
    solve(fv_matrix::FvMatrix; relaxation_factor::Float64=1.0, φ_old::Vector=nothing)

Convenience function to solve an FvMatrix system with optional under-relaxation.
If relaxation_factor < 1.0, φ_old must be provided for under-relaxation.
"""
function solve(fv_matrix::FvMatrix{T}; relaxation_factor::Float64=1.0, φ_old::Union{Vector{T}, Nothing}=nothing) where T
    if relaxation_factor < 1.0
        if φ_old === nothing
            error("φ_old must be provided when using under-relaxation (relaxation_factor < 1.0)")
        end
        relaxed_matrix = relax(fv_matrix, φ_old, relaxation_factor)
        return relaxed_matrix.A \ relaxed_matrix.b
    else
        return fv_matrix.A \ fv_matrix.b
    end
end

end # module fvm
