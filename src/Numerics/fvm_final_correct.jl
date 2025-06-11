# src/Numerics/fvm_final_correct.jl
# FINAL CORRECT implementation based on external tools (PyFVTool + XCALibre.jl)

module fvm_final_correct

using ...CFDCore: AbstractMesh, ScalarField, VectorField, Field, AbstractBoundaryCondition, DirichletBC, NeumannBC
using LinearAlgebra
using SparseArrays
using StaticArrays

# Matrix type for finite volume discretization
mutable struct FvMatrix{T}
    A::SparseMatrixCSC{T,Int}
    b::Vector{T}
end

"""
    laplacian(gamma::Float64, field::ScalarField; current_time::Float64=0.0)

CORRECTLY implements FV Laplacian following PyFVTool/XCALibre approach:
- NEGATIVE diagonal coefficients in the diffusion matrix
- POSITIVE off-diagonal coefficients  
- The equation is solved as: (other_terms - diffusion_matrix) * φ = RHS
- This makes the final system have positive diagonal when subtracted
"""
function laplacian(gamma::Float64, field::ScalarField; current_time::Float64=0.0)
    mesh = field.mesh
    num_cells = length(mesh.cells)
    
    # Storage for matrix assembly
    I = Int[]      
    J = Int[]      
    V = Float64[]  
    b = zeros(Float64, num_cells)
    
    # Process all faces following PyFVTool pattern
    for face_idx in 1:length(mesh.faces)
        face = mesh.faces[face_idx]
        owner_idx = face.owner
        
        if face.boundary
            # Boundary face handling
            bc = get_boundary_condition(field, face_idx)
            
            # Distance from cell center to face center
            d_Cf = norm(face.center - mesh.cells[owner_idx].center)
            d_Cf = max(d_Cf, 1e-12)
            
            # Diffusion coefficient
            D_f = gamma * face.area / d_Cf
            
            if bc isa DirichletBC
                # Following PyFVTool boundary condition pattern
                # For Dirichlet BC: modify matrix diagonal and RHS
                
                # Add to diagonal (this will be negative, following PyFVTool)
                push!(I, owner_idx)
                push!(J, owner_idx)
                push!(V, -D_f)  # NEGATIVE diagonal contribution
                
                # Add boundary value to RHS
                boundary_value = bc.value(face.center..., current_time)
                b[owner_idx] += D_f * boundary_value
                
            elseif bc isa NeumannBC
                # Neumann BC: add flux directly to RHS
                gradient_value = bc.gradient(face.center..., current_time)
                b[owner_idx] += gamma * face.area * gradient_value
            end
            
        else
            # Internal face - following PyFVTool pattern exactly
            neighbor_idx = face.neighbor
            
            # Distance between cell centers
            d_PN = norm(mesh.cells[neighbor_idx].center - mesh.cells[owner_idx].center)
            d_PN = max(d_PN, 1e-12)
            
            # Diffusion coefficient
            D_f = gamma * face.area / d_PN
            
            # PyFVTool pattern: AE and AW are positive, diagonal APx = -(AE+AW)
            # This gives negative diagonal, positive off-diagonal
            
            # Owner cell: gets -D_f on diagonal, +D_f to neighbor
            push!(I, owner_idx); push!(J, owner_idx); push!(V, -D_f)     # Negative diagonal
            push!(I, owner_idx); push!(J, neighbor_idx); push!(V, D_f)   # Positive off-diagonal
            
            # Neighbor cell: gets -D_f on diagonal, +D_f to owner  
            push!(I, neighbor_idx); push!(J, neighbor_idx); push!(V, -D_f) # Negative diagonal
            push!(I, neighbor_idx); push!(J, owner_idx); push!(V, D_f)     # Positive off-diagonal
        end
    end
    
    # Assemble sparse matrix - NO volume normalization (PyFVTool doesn't do it)
    A = sparse(I, J, V, num_cells, num_cells)
    
    return FvMatrix(A, b)
end

"""
Helper function to get boundary condition for a face
"""
function get_boundary_condition(field::ScalarField, face_idx::Int)
    for (patch_name, faces_indices) in field.mesh.boundaries
        if face_idx in faces_indices
            if haskey(field.boundary_conditions, patch_name)
                return field.boundary_conditions[patch_name]
            end
        end
    end
    
    # Default Neumann BC
    return NeumannBC((x,y,z,t) -> 0.0)
end

"""
Solve diffusion equation following PyFVTool pattern:
For steady diffusion: -∇·(γ∇φ) = source
Matrix equation: -M_diffusion * φ = source  (note the negative sign!)
Rearranged: M_diffusion * φ = -source
"""
function solve_diffusion(gamma::Float64, field::ScalarField, source::Vector{Float64}; current_time::Float64=0.0)
    # Get diffusion matrix
    diff_matrix = laplacian(gamma, field, current_time=current_time)
    
    # PyFVTool solves: M_diffusion * φ = -source + boundary_terms
    # So we need to negate the source
    rhs = -source + diff_matrix.b
    
    # Solve the system
    solution = diff_matrix.A \ rhs
    
    return solution
end

end # module fvm_final_correct