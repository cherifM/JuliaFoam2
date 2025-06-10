# src/Numerics/fvc_corrected.jl
# Mathematically correct finite volume calculus (FVC) operators

module fvc_corrected

using ...CFDCore: AbstractMesh, ScalarField, VectorField, Field, AbstractBoundaryCondition, DirichletBC, NeumannBC
using LinearAlgebra
using SparseArrays
using StaticArrays

"""
    grad(field::ScalarField; scheme=:gauss)

Compute gradient of a scalar field using Green-Gauss theorem:
∇φ = (1/V) ∫∫ φ n̂ dS = (1/V) Σ φ_f S_f

This is the correct implementation of the gradient operator.
"""
function grad(field::ScalarField; scheme::Symbol=:gauss, current_time::Float64=0.0)
    mesh = field.mesh
    num_cells = length(mesh.cells)
    
    # Determine dimensionality
    if isempty(mesh.nodes)
        error("Mesh has no nodes")
    end
    N_dims = length(mesh.nodes[1].coords)
    
    # Initialize gradient field
    grad_data = [zero(SVector{N_dims, Float64}) for _ in 1:num_cells]
    
    if scheme == :gauss
        # Green-Gauss gradient: ∇φ = (1/V) Σ φ_f S_f
        
        # Process all faces
        for face_idx in 1:length(mesh.faces)
            face = mesh.faces[face_idx]
            owner_idx = face.owner
            
            # Compute face value φ_f and face vector S_f
            if face.boundary
                # Boundary face - get value from boundary condition
                phi_f = get_boundary_face_value(field, face_idx, face, current_time)
                S_f = face.normal * face.area
                
                # Add contribution to owner cell only
                grad_data[owner_idx] += phi_f * S_f
            else
                # Internal face - interpolate between owner and neighbor
                neighbor_idx = face.neighbor
                
                # Linear interpolation weights based on distance
                # g_f = d_N / (d_P + d_N), where d_P and d_N are distances to face
                d_P = norm(face.center - mesh.cells[owner_idx].center)
                d_N = norm(face.center - mesh.cells[neighbor_idx].center)
                g_f = d_N / (d_P + d_N)
                
                # Face value
                phi_f = g_f * field.data[owner_idx] + (1.0 - g_f) * field.data[neighbor_idx]
                
                # Face vector (points from owner to neighbor)
                S_f = face.normal * face.area
                
                # Add contributions (owner gets +S_f, neighbor gets -S_f)
                grad_data[owner_idx] += phi_f * S_f
                grad_data[neighbor_idx] -= phi_f * S_f
            end
        end
        
        # Divide by cell volumes
        for cell_idx in 1:num_cells
            grad_data[cell_idx] /= mesh.cells[cell_idx].volume
        end
        
    else
        error("Gradient scheme $scheme not implemented")
    end
    
    # Create gradient field
    grad_bc = Dict{String, AbstractBoundaryCondition}()
    return VectorField(:grad, mesh, grad_data, grad_bc, nothing, nothing)
end

"""
    div(field::VectorField)

Compute divergence of a vector field using Gauss theorem:
∇·U = (1/V) ∫∫ U·n̂ dS = (1/V) Σ U_f·S_f

This is the correct implementation of the divergence operator.
"""
function div(field::VectorField; current_time::Float64=0.0)
    mesh = field.mesh
    num_cells = length(mesh.cells)
    
    # Initialize divergence field
    div_data = zeros(Float64, num_cells)
    
    # Gauss divergence: ∇·U = (1/V) Σ U_f·S_f
    for face_idx in 1:length(mesh.faces)
        face = mesh.faces[face_idx]
        owner_idx = face.owner
        
        if face.boundary
            # Boundary face - get velocity from boundary condition
            U_f = get_boundary_face_vector(field, face_idx, face, current_time)
            S_f = face.normal * face.area
            
            # Flux = U_f · S_f
            flux = dot(U_f, S_f)
            
            # Add contribution to owner cell only
            div_data[owner_idx] += flux
        else
            # Internal face - interpolate between owner and neighbor
            neighbor_idx = face.neighbor
            
            # Linear interpolation
            d_P = norm(face.center - mesh.cells[owner_idx].center)
            d_N = norm(face.center - mesh.cells[neighbor_idx].center)
            g_f = d_N / (d_P + d_N)
            
            # Face velocity
            U_f = g_f * field.data[owner_idx] + (1.0 - g_f) * field.data[neighbor_idx]
            
            # Face vector
            S_f = face.normal * face.area
            
            # Flux = U_f · S_f
            flux = dot(U_f, S_f)
            
            # Add contributions (conservation: flux out of owner = flux into neighbor)
            div_data[owner_idx] += flux
            div_data[neighbor_idx] -= flux
        end
    end
    
    # Divide by cell volumes
    for cell_idx in 1:num_cells
        div_data[cell_idx] /= mesh.cells[cell_idx].volume
    end
    
    # Create divergence field
    div_bc = Dict{String, AbstractBoundaryCondition}()
    return ScalarField(:div, mesh, div_data, div_bc, nothing, nothing)
end

"""
    laplacian(gamma::Float64, field::ScalarField)

Compute Laplacian of a scalar field: ∇·(γ∇φ)
This is the correct implementation with proper signs and matrix structure.
"""
function laplacian(gamma::Float64, field::ScalarField; current_time::Float64=0.0)
    # First compute gradient
    grad_field = grad(field; current_time=current_time)
    
    # Then compute divergence of γ∇φ
    # For constant γ, this is γ∇·(∇φ) = γ∇²φ
    mesh = field.mesh
    num_cells = length(mesh.cells)
    
    # Initialize Laplacian field
    laplacian_data = zeros(Float64, num_cells)
    
    # Compute ∇·(γ∇φ) = (1/V) Σ γ(∇φ)_f·S_f
    for face_idx in 1:length(mesh.faces)
        face = mesh.faces[face_idx]
        owner_idx = face.owner
        
        if face.boundary
            # Boundary face - compute gradient at face from boundary condition
            grad_f = get_boundary_face_gradient(field, face_idx, face, current_time)
            S_f = face.normal * face.area
            
            # Flux = γ * grad_f · S_f
            flux = gamma * dot(grad_f, S_f)
            
            # Add contribution to owner cell
            laplacian_data[owner_idx] += flux
        else
            # Internal face - interpolate gradient
            neighbor_idx = face.neighbor
            
            # Linear interpolation of gradient
            d_P = norm(face.center - mesh.cells[owner_idx].center)
            d_N = norm(face.center - mesh.cells[neighbor_idx].center)
            g_f = d_N / (d_P + d_N)
            
            # Face gradient
            grad_f = g_f * grad_field.data[owner_idx] + (1.0 - g_f) * grad_field.data[neighbor_idx]
            
            # Face vector
            S_f = face.normal * face.area
            
            # Flux = γ * grad_f · S_f
            flux = gamma * dot(grad_f, S_f)
            
            # Add contributions
            laplacian_data[owner_idx] += flux
            laplacian_data[neighbor_idx] -= flux
        end
    end
    
    # Divide by cell volumes
    for cell_idx in 1:num_cells
        laplacian_data[cell_idx] /= mesh.cells[cell_idx].volume
    end
    
    # Create Laplacian field
    laplacian_bc = Dict{String, AbstractBoundaryCondition}()
    return ScalarField(:laplacian, mesh, laplacian_data, laplacian_bc, nothing, nothing)
end

"""
Helper function to get boundary face value for scalar field
"""
function get_boundary_face_value(field::ScalarField, face_idx::Int, face, current_time::Float64)
    # Find which boundary patch this face belongs to
    for (patch_name, faces_indices) in field.mesh.boundaries
        if face_idx in faces_indices
            if haskey(field.boundary_conditions, patch_name)
                bc = field.boundary_conditions[patch_name]
                if bc isa DirichletBC
                    return bc.value(face.center..., current_time)
                elseif bc isa NeumannBC
                    # For Neumann BC, use owner cell value
                    return field.data[face.owner]
                end
            end
        end
    end
    
    # Default: use owner cell value
    return field.data[face.owner]
end

"""
Helper function to get boundary face vector for vector field
"""
function get_boundary_face_vector(field::VectorField, face_idx::Int, face, current_time::Float64)
    # Find which boundary patch this face belongs to
    for (patch_name, faces_indices) in field.mesh.boundaries
        if face_idx in faces_indices
            if haskey(field.boundary_conditions, patch_name)
                bc = field.boundary_conditions[patch_name]
                if bc isa DirichletBC
                    # Assume BC value function returns a vector
                    return bc.value(face.center..., current_time)
                elseif bc isa NeumannBC
                    # For Neumann BC, use owner cell value
                    return field.data[face.owner]
                end
            end
        end
    end
    
    # Default: use owner cell value
    return field.data[face.owner]
end

"""
Helper function to get boundary face gradient
"""
function get_boundary_face_gradient(field::ScalarField, face_idx::Int, face, current_time::Float64)
    owner_idx = face.owner
    owner_center = field.mesh.cells[owner_idx].center
    
    # Find which boundary patch this face belongs to
    for (patch_name, faces_indices) in field.mesh.boundaries
        if face_idx in faces_indices
            if haskey(field.boundary_conditions, patch_name)
                bc = field.boundary_conditions[patch_name]
                if bc isa DirichletBC
                    # Compute gradient from cell center to boundary value
                    boundary_value = bc.value(face.center..., current_time)
                    cell_value = field.data[owner_idx]
                    distance_vec = face.center - owner_center
                    distance = norm(distance_vec)
                    
                    if distance > 1e-12
                        # Normal gradient component
                        normal_grad = (boundary_value - cell_value) / distance
                        return normal_grad * (distance_vec / distance)
                    end
                elseif bc isa NeumannBC
                    # Use specified gradient
                    grad_value = bc.gradient(face.center..., current_time)
                    return grad_value * face.normal
                end
            end
        end
    end
    
    # Default: zero gradient
    N_dims = length(owner_center)
    return zero(SVector{N_dims, Float64})
end

end # module fvc_corrected