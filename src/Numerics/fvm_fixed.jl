# src/Numerics/fvm_fixed.jl
# PROPERLY FIXED finite volume method based on claude.txt

module fvm_fixed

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

CORRECTLY implements finite volume Laplacian based on claude.txt:
- Simple D_f = gamma * area / distance calculation
- Positive diagonal, negative off-diagonal
- Proper boundary condition treatment
- NO complex volume normalization that breaks things
"""
function laplacian(gamma::Float64, field::ScalarField; current_time::Float64=0.0)
    mesh = field.mesh
    num_cells = length(mesh.cells)
    
    # Storage for matrix assembly
    I = Int[]      # Row indices
    J = Int[]      # Column indices  
    V = Float64[]  # Values
    b = zeros(Float64, num_cells)  # RHS vector
    
    # Pre-allocate diagonal accumulator
    diag_coeffs = zeros(Float64, num_cells)
    
    # Process all faces
    for face_idx in 1:length(mesh.faces)
        face = mesh.faces[face_idx]
        owner_idx = face.owner
        
        if face.boundary
            # ==== BOUNDARY FACE HANDLING ====
            bc = get_boundary_condition(field, face_idx)
            
            # Distance from cell center to face center
            d_Cf = norm(face.center - mesh.cells[owner_idx].center)
            d_Cf = max(d_Cf, 1e-12)
            
            # Simple diffusion coefficient
            D_f = gamma * face.area / d_Cf
            
            if bc isa DirichletBC
                # Dirichlet BC: φ_f = φ_b
                # This creates an implicit connection: D_f * (φ_b - φ_P) / distance
                # Matrix: +D_f on diagonal
                # RHS: +D_f * φ_b
                
                diag_coeffs[owner_idx] += D_f
                boundary_value = bc.value(face.center..., current_time)
                b[owner_idx] += D_f * boundary_value
                
            elseif bc isa NeumannBC
                # Neumann BC: specified flux
                gradient_value = bc.gradient(face.center..., current_time)
                b[owner_idx] += gamma * face.area * gradient_value
            end
            
        else
            # ==== INTERNAL FACE HANDLING ====
            neighbor_idx = face.neighbor
            
            # Distance between cell centers
            d_PN = mesh.cells[neighbor_idx].center - mesh.cells[owner_idx].center
            d_PN_mag = norm(d_PN)
            d_PN_mag = max(d_PN_mag, 1e-12)
            
            # Simple diffusion coefficient (NO complex Ef calculation)
            D_f = gamma * face.area / d_PN_mag
            
            # CORRECT SIGN CONVENTION from claude.txt:
            # Each cell gets +D_f on diagonal, -D_f off-diagonal to neighbor
            
            # Owner contributions
            diag_coeffs[owner_idx] += D_f           # Positive diagonal
            push!(I, owner_idx)
            push!(J, neighbor_idx) 
            push!(V, -D_f)                          # Negative off-diagonal
            
            # Neighbor contributions  
            diag_coeffs[neighbor_idx] += D_f        # Positive diagonal
            push!(I, neighbor_idx)
            push!(J, owner_idx)
            push!(V, -D_f)                          # Negative off-diagonal
        end
    end
    
    # Add diagonal coefficients to matrix
    for i in 1:num_cells
        push!(I, i)
        push!(J, i)
        push!(V, diag_coeffs[i])
    end
    
    # Assemble sparse matrix - NO VOLUME NORMALIZATION!
    # The finite volume discretization should work without extra volume scaling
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

end # module fvm_fixed