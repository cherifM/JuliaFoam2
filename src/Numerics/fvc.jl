# src/Numerics/fvc.jl
module fvc

import ...CFDCore     # Access to CFD.CFDCore (e.g., ScalarField, VectorField, mesh types)
using ...CFDCore: AbstractMesh, ScalarField, VectorField, Field, AbstractBoundaryCondition
using ..Numerics  # Access to types in the outer Numerics module (e.g., GaussGradient, LinearInterpolation)
using LinearAlgebra
using SparseArrays
using StaticArrays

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
        face_interpolation_scheme = LinearInterpolation() # Or CentralDifferencing()
        phi_f_values = fvc.interpolate(field, face_interpolation_scheme, current_time=current_time)

        for f_idx in 1:num_faces
            face = mesh.faces[f_idx]
            phi_at_face = phi_f_values[f_idx]
            S_f_vec = face.normal * face.area
            
            owner_idx = face.owner  # Already 1-based indexing
            grad_data[owner_idx] = grad_data[owner_idx] + phi_at_face * S_f_vec
            
            if !face.boundary && face.neighbor >= 0
                neighbor_idx = face.neighbor  # Already 1-based indexing
                grad_data[neighbor_idx] = grad_data[neighbor_idx] - phi_at_face * S_f_vec
            end
        end

        for i_cell in 1:num_cells
            if mesh.cells[i_cell].volume <= 0
                error("Cell $(i_cell) has zero or negative volume: $(mesh.cells[i_cell].volume) for gradient calculation.")
            end
            grad_data[i_cell] = grad_data[i_cell] / mesh.cells[i_cell].volume
        end
        
    else
        error("Unsupported gradient scheme: $(typeof(scheme)) in fvc.grad")
    end

    return VectorField(Symbol(string(field.name)*"_grad_fvc"), mesh, grad_data, field.boundary_conditions, nothing, nothing)
end

# General divergence function for vector fields
function div(field::Union{VectorField{SVecTF, NF, M}, Field{SVecTF, NF, M}}, scheme::AbstractDivergenceScheme) where {SVecTF<:SVector, NF, M<:AbstractMesh}
    mesh = field.mesh
    n_cells = length(mesh.cells)
    TF = eltype(SVecTF)
    divergence_data = zeros(TF, n_cells)

    for face in mesh.faces
        owner_idx = face.owner  # Already 1-based indexing
        
        U_f = if face.neighbor >= 0 && !face.boundary
            neighbor_idx = face.neighbor
            0.5 * (field.data[owner_idx] + field.data[neighbor_idx])
        else 
            field.data[owner_idx]
        end
        
        flux = dot(U_f, face.normal) * face.area
        divergence_data[owner_idx] += flux
        if face.neighbor >= 0 && !face.boundary
            neighbor_idx = face.neighbor
            divergence_data[neighbor_idx] -= flux
        end
    end

    for i in 1:n_cells
        divergence_data[i] /= mesh.cells[i].volume
    end

    return CFDCore.ScalarField(Symbol(string(field.name)*"_div"), mesh, divergence_data, field.boundary_conditions, nothing, nothing)
end

# Specific implementation for CentralDifferencing scheme
function div(field::Union{VectorField{SVecTF, NF, M}, Field{SVecTF, NF, M}}, scheme::CentralDifferencing) where {SVecTF<:SVector, NF, M<:AbstractMesh}
    mesh = field.mesh
    n_cells = length(mesh.cells)
    TF = eltype(SVecTF)
    divergence_data = zeros(TF, n_cells)

    for face in mesh.faces
        owner_idx = face.owner  # Already 1-based indexing
        
        U_f = if face.neighbor >= 0 && !face.boundary
            neighbor_idx = face.neighbor
            0.5 * (field.data[owner_idx] + field.data[neighbor_idx])
        else 
            field.data[owner_idx]
        end
        
        flux = dot(U_f, face.normal) * face.area
        divergence_data[owner_idx] += flux
        if face.neighbor >= 0 && !face.boundary
            neighbor_idx = face.neighbor
            divergence_data[neighbor_idx] -= flux
        end
    end

    for i in 1:n_cells
        divergence_data[i] /= mesh.cells[i].volume
    end

    return CFDCore.ScalarField(Symbol(string(field.name)*"_div"), mesh, divergence_data, field.boundary_conditions, nothing, nothing)
end

function laplacian(γ_val::Number, field::ScalarField{TF, NF, M}, scheme::AbstractLaplacianScheme; current_time::Float64 = 0.0) where {TF, NF, M<:AbstractMesh}
    mesh = field.mesh
    n_cells = length(mesh.cells)
    laplacian_data = zeros(TF, n_cells)

    for face_idx in 1:length(mesh.faces)
        face = mesh.faces[face_idx]
        owner_cell_idx = face.owner + 1  # Convert to 1-based indexing
        
        if face.boundary
            bc_patch_name = ""
            for (patch_name, faces_indices) in mesh.boundaries
                if face.id in faces_indices
                    bc_patch_name = patch_name
                    break
                end
            end
            if bc_patch_name == ""
                error("Boundary face $(face.id) not found in any mesh boundary patch.")
            end
            if !haskey(field.boundary_conditions, bc_patch_name)
                 error("Boundary condition for patch '$bc_patch_name' not found in field '$(field.name)' for face $(face.id)")
            end
            bc = field.boundary_conditions[bc_patch_name]

            dist_to_face = norm(face.center - mesh.cells[owner_cell_idx].center)
            dist_to_face = max(dist_to_face, 1e-9)

            flux = 0.0
            if bc isa CFDCore.DirichletBC
                phi_face = 0.0
                coords = Tuple(face.center)
                if length(coords) == 2
                    phi_face = bc.value(coords[1], coords[2], 0.0, current_time)
                elseif length(coords) == 3
                    phi_face = bc.value(coords[1], coords[2], coords[3], current_time)
                else
                    error("Unsupported face coordinate dimensions: $(length(coords))")
                end
                
                phi_owner = field.data[owner_cell_idx]
                flux = γ_val * (phi_face - phi_owner) / dist_to_face * face.area
                laplacian_data[owner_cell_idx] += flux

            elseif bc isa CFDCore.NeumannBC
                specified_gradient_val = 0.0
                coords = Tuple(face.center)
                if length(coords) == 2
                    specified_gradient_val = bc.gradient(coords[1], coords[2], 0.0, current_time)
                elseif length(coords) == 3
                    specified_gradient_val = bc.gradient(coords[1], coords[2], coords[3], current_time)
                else
                    error("Unsupported face coordinate dimensions: $(length(coords))")
                end
                flux = γ_val * specified_gradient_val * face.area
                laplacian_data[owner_cell_idx] += flux
            else
                error("Unsupported boundary condition type: $(typeof(bc)) for patch $(bc_patch_name)")
            end
        else 
            neighbor_cell_idx = face.neighbor  # Already 1-based indexing
            dist_centers = norm(mesh.cells[neighbor_cell_idx].center - mesh.cells[owner_cell_idx].center)
            dist_centers = max(dist_centers, 1e-9)
            
            phi_owner = field.data[owner_cell_idx]
            phi_neighbor = field.data[neighbor_cell_idx]
            flux = γ_val * (phi_neighbor - phi_owner) / dist_centers * face.area
            
            laplacian_data[owner_cell_idx] += flux
            laplacian_data[neighbor_cell_idx] -= flux
        end
    end

    for i in 1:n_cells
        laplacian_data[i] /= mesh.cells[i].volume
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

function interpolate(field::ScalarField{TF, NF, M}, scheme::AbstractInterpolationScheme; current_time::Float64 = 0.0) where {TF, NF, M<:AbstractMesh}
    mesh = field.mesh
    num_faces = length(mesh.faces)
    face_values = zeros(TF, num_faces)

    for f_idx in 1:num_faces
        face = mesh.faces[f_idx]
        owner_idx = face.owner  # Already 1-based indexing
        owner_val = field.data[owner_idx]

        if face.boundary
            bc_patch_name = ""
            for (patch_name, faces_indices) in mesh.boundaries
                if face.id in faces_indices
                    bc_patch_name = patch_name
                    break
                end
            end
            
            # Handle case where face isn't found in any patch
            if bc_patch_name == ""
                @warn "Boundary face $(face.id) not found in any mesh boundary patch. Using owner cell value for interpolation."
                face_values[f_idx] = owner_val
                continue
            end
            
            # Handle case where boundary condition for patch isn't defined
            if !haskey(field.boundary_conditions, bc_patch_name)
                @warn "Boundary condition for patch '$bc_patch_name' not found in field '$(field.name)' for face $(face.id). Using owner cell value for interpolation."
                face_values[f_idx] = owner_val
                continue
            end
            
            bc = field.boundary_conditions[bc_patch_name]

            if scheme isa LinearInterpolation || scheme isa CentralDifferencing
                if bc isa CFDCore.DirichletBC
                    coords = Tuple(face.center)
                    if length(coords) == 2
                        face_values[f_idx] = bc.value(coords[1], coords[2], 0.0, current_time)
                    elseif length(coords) == 3
                        face_values[f_idx] = bc.value(coords[1], coords[2], coords[3], current_time)
                    else
                        @warn "Unsupported face coordinate dimensions: $(length(coords)). Using owner cell value."
                        face_values[f_idx] = owner_val
                    end
                elseif bc isa CFDCore.NeumannBC
                    face_values[f_idx] = owner_val
                else
                    @warn "Unhandled BC type $(typeof(bc)) for face $(face.id) with LinearInterpolation. Using owner cell value."
                    face_values[f_idx] = owner_val
                end
            elseif scheme isa UpwindInterpolation
                @warn "UpwindInterpolation BC handling not fully implemented in fvc.interpolate. Using owner value for now."
                face_values[f_idx] = owner_val
            else
                @warn "Unsupported interpolation scheme $(typeof(scheme)) for boundary face $(face.id). Using owner cell value."
            end
        else 
            neighbor_idx = face.neighbor  # Already 1-based indexing
            neighbor_val = field.data[neighbor_idx]
            if scheme isa LinearInterpolation || scheme isa CentralDifferencing
                face_values[f_idx] = 0.5 * (owner_val + neighbor_val)
            elseif scheme isa UpwindInterpolation
                @warn "UpwindInterpolation for internal faces not implemented in fvc.interpolate. Using linear for now."
                face_values[f_idx] = 0.5 * (owner_val + neighbor_val) 
            else
                error("Unsupported interpolation scheme $(typeof(scheme)) for internal face $(face.id).")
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
