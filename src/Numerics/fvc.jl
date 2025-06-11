# src/Numerics/fvc.jl - Fixed Finite Volume Calculus (Explicit) Operators
module fvc

import ...CFDCore     # Access to CFD.CFDCore (e.g., ScalarField, VectorField, mesh types)
using ...CFDCore: AbstractMesh, ScalarField, VectorField, Field, AbstractBoundaryCondition
using ..Numerics  # Access to types in the outer Numerics module (e.g., GaussGradient, LinearInterpolation)
using LinearAlgebra
using SparseArrays
using StaticArrays

"""
    grad(field::ScalarField, scheme::AbstractGradientScheme; current_time=0.0)

Compute gradient of scalar field using Green-Gauss theorem: ∇φ = (1/V) ∑ φ_f S_f

FIXED IMPLEMENTATION:
- Correct face indexing (1-based throughout)
- Proper boundary condition handling
- Accurate distance-weighted interpolation
- Robust volume checking
"""
function grad(field::ScalarField{TF_base, NF_idx, M_type}, scheme::AbstractGradientScheme; current_time::Float64 = 0.0) where {TF_base, NF_idx, M_type<:AbstractMesh}
    mesh = field.mesh
    num_cells = length(mesh.cells)
    num_faces = length(mesh.faces)

    if isempty(mesh.nodes)
        error("Mesh has no nodes, cannot determine dimensionality for gradient.")
    end
    N_dims = length(mesh.nodes[1].coords) # Infer dimensionality from first node

    grad_data = [zero(SVector{N_dims, TF_base}) for _ in 1:num_cells]

    if scheme isa GaussGradient
        # Use Green-Gauss theorem: ∇φ = (1/V) ∑ φ_f S_f

        # Process all faces (internal and boundary)
        for f_idx in 1:num_faces
            face = mesh.faces[f_idx]
            owner_idx = face.owner  # Already 1-based in our mesh structure

            # Ensure valid owner index
            if owner_idx < 1 || owner_idx > num_cells
                @warn "Invalid owner index $owner_idx for face $f_idx, skipping"
                continue
            end

            if !face.boundary && face.neighbor > 0 && face.neighbor <= num_cells
                # Internal face - use linear interpolation
                neighbor_idx = face.neighbor

                # Distance-weighted interpolation
                d_owner = norm(face.center - mesh.cells[owner_idx].center)
                d_neighbor = norm(face.center - mesh.cells[neighbor_idx].center)
                d_total = d_owner + d_neighbor

                if d_total > 1e-12  # Avoid division by zero
                    g_f = d_neighbor / d_total  # Weight for owner
                    phi_at_face = g_f * field.data[owner_idx] + (1 - g_f) * field.data[neighbor_idx]
                else
                    phi_at_face = 0.5 * (field.data[owner_idx] + field.data[neighbor_idx])
                end

                S_f_vec = face.normal * face.area

                # Add contribution to both cells (with correct signs)
                grad_data[owner_idx] += phi_at_face * S_f_vec
                grad_data[neighbor_idx] -= phi_at_face * S_f_vec
            else
                # Boundary face - handle with boundary conditions
                phi_b = get_boundary_face_value(field, f_idx, face, current_time)
                S_f_vec = face.normal * face.area
                grad_data[owner_idx] += phi_b * S_f_vec
            end
        end

        # Divide by cell volume to complete gradient calculation
        for i_cell in 1:num_cells
            cell_volume = mesh.cells[i_cell].volume
            if cell_volume <= 1e-15
                error("Cell $(i_cell) has zero or negative volume: $(cell_volume) for gradient calculation.")
            end
            grad_data[i_cell] = grad_data[i_cell] / cell_volume
        end
    elseif scheme isa LeastSquaresGradient
        # Implement least squares gradient reconstruction for better accuracy on non-orthogonal meshes
        for cell_idx in 1:num_cells
            cell = mesh.cells[cell_idx]

            # Build least squares system for this cell: A * grad = b
            A = zeros(TF_base, N_dims, N_dims)
            b = zeros(TF_base, N_dims)

            # Add contributions from each neighbor
            n_neighbors = 0
            for f_idx in cell.faces
                if f_idx < 1 || f_idx > length(mesh.faces)
                    continue
                end

                face = mesh.faces[f_idx]

                if face.boundary
                    continue  # Skip boundary faces for LS reconstruction
                end

                # Get neighbor cell index
                neighbor_idx = (face.owner == cell_idx) ? face.neighbor : face.owner
                if neighbor_idx < 1 || neighbor_idx > num_cells || neighbor_idx == cell_idx
                    continue  # Skip invalid neighbors
                end

                # Vector from cell center to neighbor center
                d_vec = mesh.cells[neighbor_idx].center - cell.center
                d_norm = norm(d_vec)

                if d_norm < 1e-12
                    continue  # Skip degenerate cases
                end

                w = 1.0 / d_norm  # Weight by inverse distance

                # Build normal equations components: A = ∑(w² d⊗d), b = ∑(w² d Δφ)
                A += w^2 * (d_vec * d_vec')
                b += w^2 * d_vec * (field.data[neighbor_idx] - field.data[cell_idx])
                n_neighbors += 1
            end

            # Solve system if we have enough neighbors and A is invertible
            if n_neighbors >= N_dims && det(A) > 1e-12
                try
                    grad_data[cell_idx] = SVector{N_dims, TF_base}(A \ b)
                catch
                    # Fallback to zero gradient if system is singular
                    grad_data[cell_idx] = zero(SVector{N_dims, TF_base})
                end
            end
        end
    else
        error("Unsupported gradient scheme: $(typeof(scheme)) in fvc.grad")
    end

    return VectorField(Symbol(string(field.name)*"_grad_fvc"), mesh, grad_data, field.boundary_conditions, nothing, nothing)
end

"""
    get_boundary_face_value(field, face_idx, face, current_time)

Get the value of a field at a boundary face based on boundary conditions.
"""
function get_boundary_face_value(field::ScalarField, face_idx::Int, face, current_time::Float64)
    # Find which boundary patch this face belongs to
    patch_name = ""
    for (pname, face_indices) in field.mesh.boundaries
        if face_idx in face_indices
            patch_name = pname
            break
        end
    end

    if isempty(patch_name)
        @warn "Boundary face $face_idx not found in any patch, using owner cell value"
        return field.data[face.owner]
    end

    if !haskey(field.boundary_conditions, patch_name)
        @warn "No boundary condition for patch '$patch_name', using owner cell value"
        return field.data[face.owner]
    end

    bc = field.boundary_conditions[patch_name]

    if bc isa CFDCore.DirichletBC
        # Fixed value boundary condition
        coords = face.center
        if length(coords) == 2
            return bc.value(coords[1], coords[2], 0.0, current_time)
        elseif length(coords) == 3
            return bc.value(coords[1], coords[2], coords[3], current_time)
        else
            return bc.value(coords..., current_time)
        end
    elseif bc isa CFDCore.NeumannBC
        # Zero gradient or fixed gradient - use cell center value
        # For gradient BC: φ_face = φ_cell + ∇φ·d where d is distance to face
        owner_idx = face.owner
        d_vec = face.center - field.mesh.cells[owner_idx].center
        grad_val = bc.gradient(face.center..., current_time)
        return field.data[owner_idx] + grad_val * norm(d_vec)
    else
        # Unknown BC type - use cell center value
        return field.data[face.owner]
    end
end

"""
    div(field::VectorField, scheme::AbstractDivergenceScheme)

Compute divergence of vector field using Gauss theorem: ∇·U = (1/V) ∑ U_f · S_f

FIXED IMPLEMENTATION:
- Correct flux calculation with proper face interpolation
- Proper boundary condition handling
- Conservative flux accounting
"""
function div(field::Union{VectorField{SVecTF, NF, M}, Field{SVecTF, NF, M}}, scheme::AbstractDivergenceScheme) where {SVecTF<:SVector, NF, M<:AbstractMesh}
    mesh = field.mesh
    n_cells = length(mesh.cells)
    TF = eltype(SVecTF)
    divergence_data = zeros(TF, n_cells)

    for face_idx in 1:length(mesh.faces)
        face = mesh.faces[face_idx]
        owner_idx = face.owner  # Already 1-based indexing

        # Ensure valid owner index
        if owner_idx < 1 || owner_idx > n_cells
            @warn "Invalid owner index $owner_idx for face $face_idx, skipping"
            continue
        end

        # Interpolate vector field to face
        U_f = if !face.boundary && face.neighbor > 0 && face.neighbor <= n_cells
            # Internal face - distance-weighted interpolation
            neighbor_idx = face.neighbor
            d_owner = norm(face.center - mesh.cells[owner_idx].center)
            d_neighbor = norm(face.center - mesh.cells[neighbor_idx].center)
            d_total = d_owner + d_neighbor

            if d_total > 1e-12
                g_f = d_neighbor / d_total
                g_f * field.data[owner_idx] + (1 - g_f) * field.data[neighbor_idx]
            else
                0.5 * (field.data[owner_idx] + field.data[neighbor_idx])
            end
        else
            # Boundary face - get boundary value
            get_boundary_vector_value(field, face_idx, face, 0.0)
        end

        # Calculate flux: U_f · S_f
        flux = dot(U_f, face.normal) * face.area

        # Add flux to owner cell
        divergence_data[owner_idx] += flux

        # Subtract flux from neighbor cell (conservation)
        if !face.boundary && face.neighbor > 0 && face.neighbor <= n_cells
            divergence_data[face.neighbor] -= flux
        end
    end

    # Divide by cell volume to get divergence
    for i in 1:n_cells
        cell_volume = mesh.cells[i].volume
        if cell_volume <= 1e-15
            error("Cell $i has zero or negative volume: $cell_volume")
        end
        divergence_data[i] /= cell_volume
    end

    return CFDCore.ScalarField(Symbol(string(field.name)*"_div"), mesh, divergence_data, field.boundary_conditions, nothing, nothing)
end

"""
    get_boundary_vector_value(field, face_idx, face, current_time)

Get the value of a vector field at a boundary face based on boundary conditions.
"""
function get_boundary_vector_value(field::Union{VectorField, Field}, face_idx::Int, face, current_time::Float64)
    # Find which boundary patch this face belongs to
    patch_name = ""
    for (pname, face_indices) in field.mesh.boundaries
        if face_idx in face_indices
            patch_name = pname
            break
        end
    end

    if isempty(patch_name)
        @warn "Boundary face $face_idx not found in any patch, using owner cell value"
        return field.data[face.owner]
    end

    if !haskey(field.boundary_conditions, patch_name)
        @warn "No boundary condition for patch '$patch_name', using owner cell value"
        return field.data[face.owner]
    end

    bc = field.boundary_conditions[patch_name]

    if bc isa CFDCore.DirichletBC
        # Fixed value boundary condition
        coords = face.center
        # For vector BC, the value function should return a vector
        try
            if length(coords) == 2
                return bc.value(coords[1], coords[2], 0.0, current_time)
            elseif length(coords) == 3
                return bc.value(coords[1], coords[2], coords[3], current_time)
            else
                return bc.value(coords..., current_time)
            end
        catch
            # If BC value function fails, use cell center value
            return field.data[face.owner]
        end
    elseif bc isa CFDCore.NeumannBC
        # Zero gradient - use cell center value
        return field.data[face.owner]
    else
        # Unknown BC type - use cell center value
        return field.data[face.owner]
    end
end

"""
    div(field::VectorField, scheme::CentralDifferencing; rhie_chow_data=nothing)

Specific implementation for CentralDifferencing scheme with optional Rhie-Chow correction.
"""
function div(field::Union{VectorField{SVecTF, NF, M}, Field{SVecTF, NF, M}}, scheme::CentralDifferencing;
            rhie_chow_data=nothing) where {SVecTF<:SVector, NF, M<:AbstractMesh}

    # Use the general divergence implementation for CentralDifferencing
    # The Rhie-Chow correction is advanced functionality that can be added later
    return div(field, scheme)
end

"""
    face_distance_weight(face, owner_cell, neighbor_cell)

Calculate linear interpolation weight based on distance from cell centers to face center.
Returns weight for owner cell (0 to 1).
"""
function face_distance_weight(face, owner_cell, neighbor_cell)
    # Distance from owner to face center
    d_owner = norm(face.center - owner_cell.center)

    # Distance from neighbor to face center
    d_neighbor = norm(face.center - neighbor_cell.center)

    # Total distance
    d_total = d_owner + d_neighbor

    # Avoid division by zero
    if d_total < 1e-12
        return 0.5
    end

    # Linear interpolation weight for neighbor (distance-weighted)
    return d_neighbor / d_total
end

"""
    get_boundary_patch_name(face_idx, mesh)

Find which boundary patch a face belongs to.
"""
function get_boundary_patch_name(face_idx, mesh)
    for (patch_name, faces_indices) in mesh.boundaries
        if face_idx in faces_indices
            return patch_name
        end
    end
    return ""
end

"""
    laplacian(γ_val::Number, field::ScalarField, scheme::AbstractLaplacianScheme; current_time=0.0)

Compute Laplacian of scalar field: ∇·(γ∇φ) = (1/V) ∑ γ (∇φ·n) A_f

FIXED IMPLEMENTATION:
- Correct indexing (no +1 offset)
- Proper boundary condition handling
- Robust distance calculations
- Conservative flux accounting
"""
function laplacian(γ_val::Number, field::ScalarField{TF, NF, M}, scheme::AbstractLaplacianScheme; current_time::Float64 = 0.0) where {TF, NF, M<:AbstractMesh}
    mesh = field.mesh
    n_cells = length(mesh.cells)
    laplacian_data = zeros(TF, n_cells)

    for face_idx in 1:length(mesh.faces)
        face = mesh.faces[face_idx]
        owner_idx = face.owner  # Already 1-based indexing

        # Ensure valid owner index
        if owner_idx < 1 || owner_idx > n_cells
            @warn "Invalid owner index $owner_idx for face $face_idx, skipping"
            continue
        end

        if face.boundary
            # Boundary face - handle with boundary conditions
            phi_b = get_boundary_face_value(field, face_idx, face, current_time)
            phi_owner = field.data[owner_idx]

            # Distance from cell center to face center
            dist_to_face = norm(face.center - mesh.cells[owner_idx].center)
            dist_to_face = max(dist_to_face, 1e-12)  # Avoid division by zero

            # Calculate flux: γ * (∇φ·n) * A = γ * (φ_face - φ_cell) / d * A
            flux = γ_val * (phi_b - phi_owner) / dist_to_face * face.area
            laplacian_data[owner_idx] += flux

        else
            # Internal face
            neighbor_idx = face.neighbor

            # Ensure valid neighbor index
            if neighbor_idx < 1 || neighbor_idx > n_cells
                @warn "Invalid neighbor index $neighbor_idx for face $face_idx, skipping"
                continue
            end

            # Distance between cell centers
            dist_centers = norm(mesh.cells[neighbor_idx].center - mesh.cells[owner_idx].center)
            dist_centers = max(dist_centers, 1e-12)  # Avoid division by zero

            phi_owner = field.data[owner_idx]
            phi_neighbor = field.data[neighbor_idx]

            # Calculate flux: γ * (φ_neighbor - φ_owner) / d * A
            flux = γ_val * (phi_neighbor - phi_owner) / dist_centers * face.area

            # Add flux to owner, subtract from neighbor (conservation)
            laplacian_data[owner_idx] += flux
            laplacian_data[neighbor_idx] -= flux
        end
    end

    # Divide by cell volume to get Laplacian
    for i in 1:n_cells
        cell_volume = mesh.cells[i].volume
        if cell_volume <= 1e-15
            error("Cell $i has zero or negative volume: $cell_volume")
        end
        laplacian_data[i] /= cell_volume
    end

    return CFDCore.ScalarField(Symbol(string(field.name)*"_laplacian_fvc"), mesh, laplacian_data, field.boundary_conditions, nothing, nothing)
end

function convection_term(rho::Float64, U_field::VectorField{SVector{N, TF_base}, N, M_type}, scheme::StandardConvectionScheme; current_time::Float64 = 0.0) where {N, TF_base, M_type<:AbstractMesh}
    mesh = U_field.mesh
    num_cells = length(mesh.cells)
    num_faces = length(mesh.faces)
    
    conv_term_data = [zero(SVector{N, TF_base}) for _ in 1:num_cells]

    interpolation_scheme = scheme.interpolation_scheme
    U_f_face_data = interpolate_vector_to_faces(U_field, interpolation_scheme, current_time=current_time)

    phi_mass_face_data = zeros(TF_base, num_faces)
    for f_idx in 1:num_faces
        face = mesh.faces[f_idx]
        U_f_val_at_face = U_f_face_data[f_idx]
        S_f_vec = face.normal * face.area
        phi_mass_face_data[f_idx] = rho * dot(U_f_val_at_face, S_f_vec)
    end

    for k_comp in 1:N
        U_k_cell_field = CFDCore.extract_scalar_component(U_field, k_comp, component_name_suffix="_conv_comp$(k_comp)")
        U_k_face_data = interpolate(U_k_cell_field, interpolation_scheme, current_time=current_time)
        conv_flux_U_k_face_data = phi_mass_face_data .* U_k_face_data
        
        div_scheme = GaussDivergence() 
        div_conv_U_k_scalar_field = div_face_flux(conv_flux_U_k_face_data, mesh, div_scheme, 
                                                  Symbol("div_conv_flux_U$(k_comp)"), U_k_cell_field.boundary_conditions)
        
        for i_cell in 1:num_cells
            current_vec = conv_term_data[i_cell]
            conv_term_data[i_cell] = setindex(current_vec, div_conv_U_k_scalar_field.data[i_cell], k_comp)
        end
    end

    return VectorField(Symbol(string(U_field.name)*"_convection_fvc"), mesh, conv_term_data, U_field.boundary_conditions, nothing, nothing)
end

"""
    interpolate(field::ScalarField, scheme::AbstractInterpolationScheme; current_time=0.0)

Interpolate scalar field values to face centers.

FIXED IMPLEMENTATION:
- Uses improved boundary condition handling
- Proper distance-weighted interpolation for internal faces
- Robust error handling
"""
function interpolate(field::ScalarField{TF, NF, M}, scheme::AbstractInterpolationScheme; current_time::Float64 = 0.0) where {TF, NF, M<:AbstractMesh}
    mesh = field.mesh
    num_faces = length(mesh.faces)
    face_values = zeros(TF, num_faces)

    for f_idx in 1:num_faces
        face = mesh.faces[f_idx]
        owner_idx = face.owner  # Already 1-based indexing

        # Ensure valid owner index
        if owner_idx < 1 || owner_idx > length(field.data)
            @warn "Invalid owner index $owner_idx for face $f_idx, using zero"
            face_values[f_idx] = zero(TF)
            continue
        end

        owner_val = field.data[owner_idx]

        if face.boundary
            # Use the improved boundary value function
            face_values[f_idx] = get_boundary_face_value(field, f_idx, face, current_time)
        else
            # Internal face
            neighbor_idx = face.neighbor

            # Ensure valid neighbor index
            if neighbor_idx < 1 || neighbor_idx > length(field.data)
                @warn "Invalid neighbor index $neighbor_idx for face $f_idx, using owner value"
                face_values[f_idx] = owner_val
                continue
            end

            neighbor_val = field.data[neighbor_idx]

            if scheme isa LinearInterpolation || scheme isa CentralDifferencing
                # Distance-weighted interpolation
                d_owner = norm(face.center - mesh.cells[owner_idx].center)
                d_neighbor = norm(face.center - mesh.cells[neighbor_idx].center)
                d_total = d_owner + d_neighbor

                if d_total > 1e-12
                    g_f = d_neighbor / d_total
                    face_values[f_idx] = g_f * owner_val + (1 - g_f) * neighbor_val
                else
                    face_values[f_idx] = 0.5 * (owner_val + neighbor_val)
                end
            elseif scheme isa UpwindInterpolation
                # For upwind, we need velocity information - default to linear for now
                @warn "UpwindInterpolation requires velocity field information. Using linear interpolation."
                face_values[f_idx] = 0.5 * (owner_val + neighbor_val)
            else
                error("Unsupported interpolation scheme $(typeof(scheme)) for internal face $f_idx.")
            end
        end
    end
    return face_values
end

# Overloaded function that takes a field directly (for test compatibility)
function div_face_flux(surface_field::ScalarField{TF, NF, M}) where {TF, NF, M<:AbstractMesh}
    scheme = GaussDivergence()
    return div_face_flux(surface_field.data, surface_field.mesh, scheme, surface_field.name, surface_field.boundary_conditions)
end

function div_face_flux(face_flux_data::Vector{TF}, mesh::M, scheme::AbstractDivergenceScheme, base_field_name::Symbol, original_bcs::Dict{String, AbstractBoundaryCondition}) where {TF <: Number, M <: AbstractMesh}
    num_cells = length(mesh.cells)
    div_data = zeros(TF, num_cells)

    if !(scheme isa GaussDivergence)
        error("Unsupported divergence scheme: $(typeof(scheme))")
    end

    for f_idx in 1:length(mesh.faces)
        face = mesh.faces[f_idx]
        flux_val = face_flux_data[f_idx]
        div_data[face.owner] += flux_val  # Already 1-based indexing
        if !face.boundary
            div_data[face.neighbor] -= flux_val  # Already 1-based indexing
        end
    end

    for i_cell in 1:num_cells
        if mesh.cells[i_cell].volume <= 0
            error("Cell $(i_cell) has zero or negative volume: $(mesh.cells[i_cell].volume)")
        end
        div_data[i_cell] /= mesh.cells[i_cell].volume
    end

    return CFDCore.ScalarField(Symbol(string(base_field_name)*"_div_face_flux"), mesh, div_data, original_bcs, nothing, nothing)
end

function interpolate_vector_to_faces(vector_field::VectorField{SVector{N, TF}, N, M}, 
                                     scheme::AbstractInterpolationScheme; 
                                     current_time::Float64 = 0.0) where {N, TF, M<:AbstractMesh}
    mesh = vector_field.mesh
    num_faces = length(mesh.faces)
    
    face_vectors = Vector{SVector{N, TF}}(undef, num_faces)

    component_face_values = Vector{Vector{TF}}(undef, N)
    for k_comp in 1:N
        scalar_comp_field = CFDCore.extract_scalar_component(vector_field, k_comp, component_name_suffix="_interp_comp$(k_comp)")
        component_face_values[k_comp] = interpolate(scalar_comp_field, scheme, current_time=current_time)
    end

    for f_idx in 1:num_faces
        face_vectors[f_idx] = SVector{N, TF}(component_face_values[k_comp][f_idx] for k_comp in 1:N)
    end

    return face_vectors
end

# ============================================================================
# Convenience functions with default schemes for easy use
# ============================================================================

"""
Gradient operator with default Gauss gradient scheme
"""
function grad(field::ScalarField{TF, NF, M}; current_time::Float64 = 0.0) where {TF, NF, M<:AbstractMesh}
    return grad(field, GaussGradient(), current_time=current_time)
end

"""
Divergence operator with default central differencing scheme  
"""
function div(field::Union{VectorField{SVecTF, NF, M}, Field{SVecTF, NF, M}}; current_time::Float64 = 0.0) where {SVecTF<:SVector, NF, M<:AbstractMesh}
    return div(field, CentralDifferencing())
end

"""
Laplacian operator with default scheme
"""
function laplacian(γ_val::Number, field::ScalarField{TF, NF, M}; current_time::Float64 = 0.0) where {TF, NF, M<:AbstractMesh}
    return laplacian(γ_val, field, DefaultFvcLaplacian(), current_time=current_time)
end

"""
Simple laplacian operator (γ = 1.0)
"""
function laplacian(field::ScalarField{TF, NF, M}; current_time::Float64 = 0.0) where {TF, NF, M<:AbstractMesh}
    return laplacian(1.0, field, DefaultFvcLaplacian(), current_time=current_time)
end

end # module fvc
