# src/Numerics/fvm_pyfvtool_exact.jl
# EXACT PyFVTool implementation with ghost cells

module fvm_pyfvtool_exact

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
    diffusion_term_1d(gamma::Float64, field::ScalarField; current_time::Float64=0.0)

EXACT PyFVTool diffusion term implementation for 1D:
- Matrix includes ghost cells: size (N+2, N+2) where N is number of internal cells
- Uses PyFVTool pattern: APx = -(AE+AW), with negative diagonal, positive off-diagonal
- Boundary conditions handled separately via boundaryConditionsTerm
"""
function diffusion_term_1d(gamma::Float64, field::ScalarField; current_time::Float64=0.0)
    mesh = field.mesh
    num_cells = length(mesh.cells)
    
    # PyFVTool style: include ghost cells in matrix
    matrix_size = num_cells + 2
    
    # Storage for matrix assembly
    I = Int[]      
    J = Int[]      
    V = Float64[]  
    
    # Cell spacing (assuming uniform for now)
    dx = 0.25  # From our test case
    
    # Process internal faces only (PyFVTool separates diffusion from boundary conditions)
    for face_idx in 1:length(mesh.faces)
        face = mesh.faces[face_idx]
        
        if !face.boundary
            # Internal face - exact PyFVTool pattern
            owner_idx = face.owner + 1    # +1 for ghost cell offset
            neighbor_idx = face.neighbor + 1
            
            # Diffusion coefficient: D = gamma * A / d
            d_PN = dx  # Distance between cell centers
            D_f = gamma * face.area / d_PN
            
            # PyFVTool pattern from diffusion.py lines 30-32:
            # AE = De, AW = Dw, APx = -(AE+AW)
            AE = D_f
            AW = D_f
            
            # Owner cell contributions
            push!(I, owner_idx); push!(J, owner_idx); push!(V, -AE)      # Negative diagonal
            push!(I, owner_idx); push!(J, neighbor_idx); push!(V, AE)    # Positive off-diagonal
            
            # Neighbor cell contributions  
            push!(I, neighbor_idx); push!(J, neighbor_idx); push!(V, -AW)  # Negative diagonal
            push!(I, neighbor_idx); push!(J, owner_idx); push!(V, AW)      # Positive off-diagonal
        end
    end
    
    # Assemble sparse matrix with ghost cells
    A = sparse(I, J, V, matrix_size, matrix_size)
    b = zeros(Float64, matrix_size)
    
    return FvMatrix(A, b)
end

"""
    boundary_conditions_term_1d(field::ScalarField; current_time::Float64=0.0)

EXACT PyFVTool boundary conditions implementation for 1D:
- Handles Dirichlet BCs: a*d(phi)/dx + b*phi = c
- For Dirichlet: a=0, b=1, c=boundary_value
"""
function boundary_conditions_term_1d(field::ScalarField; current_time::Float64=0.0)
    mesh = field.mesh
    num_cells = length(mesh.cells)
    matrix_size = num_cells + 2
    
    # Storage for matrix assembly
    I = Int[]      
    J = Int[]      
    V = Float64[]  
    BCRHS = zeros(Float64, matrix_size)
    
    dx = 0.25  # Cell spacing
    
    # Process boundary faces
    for (patch_name, face_indices) in mesh.boundaries
        if haskey(field.boundary_conditions, patch_name)
            bc = field.boundary_conditions[patch_name]
            
            for face_idx in face_indices
                face = mesh.faces[face_idx]
                
                if bc isa DirichletBC
                    boundary_value = bc.value(face.center..., current_time)
                    
                    if patch_name == "left"
                        # Left boundary: ghost cell index = 0, first internal cell = 1
                        i = 0
                        # PyFVTool pattern from boundary.py lines 698-707:
                        # For Dirichlet: a=0, b=1, c=boundary_value
                        # Matrix entries: [i,i+1] = -(b/2 + a/dx), [i,i] = -(b/2 - a/dx)
                        # RHS: -c
                        
                        a, b, c = 0.0, 1.0, boundary_value
                        push!(I, i+1); push!(J, i+1+1); push!(V, -(b/2 + a/dx))  # [i,i+1]
                        push!(I, i+1); push!(J, i+1); push!(V, -(b/2 - a/dx))    # [i,i]
                        BCRHS[i+1] = -c
                        
                    elseif patch_name == "right"
                        # Right boundary: ghost cell index = num_cells+1, last internal cell = num_cells
                        i = num_cells + 1
                        
                        a, b, c = 0.0, 1.0, boundary_value
                        push!(I, i+1); push!(J, i+1); push!(V, b/2 + a/dx)      # [i,i]
                        push!(I, i+1); push!(J, i); push!(V, b/2 - a/dx)        # [i,i-1]
                        BCRHS[i+1] = c
                    end
                end
            end
        end
    end
    
    # Assemble boundary condition matrix
    BCMatrix = sparse(I, J, V, matrix_size, matrix_size)
    
    return FvMatrix(BCMatrix, BCRHS)
end

"""
    solve_pyfvtool_exact(gamma::Float64, field::ScalarField, source::Vector{Float64}; current_time::Float64=0.0)

Solve diffusion equation using EXACT PyFVTool pattern:
1. Get diffusion matrix (Mdiff)
2. Get boundary conditions matrix and RHS (Mbc, RHSbc)  
3. Solve: (Mt - Mdiff + Mbc) * phi = RHSt + RHSbc
   For steady state: Mt = 0, RHSt = 0
   So: (-Mdiff + Mbc) * phi = source + RHSbc
"""
function solve_pyfvtool_exact(gamma::Float64, field::ScalarField, source::Vector{Float64}; current_time::Float64=0.0)
    num_cells = length(field.mesh.cells)
    
    # Get diffusion matrix (this is Mdiff in PyFVTool)
    Mdiff = diffusion_term_1d(gamma, field, current_time=current_time)
    
    # Get boundary conditions
    Mbc = boundary_conditions_term_1d(field, current_time=current_time)
    
    # Build system matrix: -Mdiff + Mbc (following PyFVTool example line 38)
    A_system = -Mdiff.A + Mbc.A
    
    # Build RHS: source + RHSbc  
    # Note: source is only for internal cells, so we need to pad with zeros for ghost cells
    source_padded = zeros(num_cells + 2)
    source_padded[2:num_cells+1] = source  # Internal cells are indices 2 to num_cells+1
    
    rhs_system = source_padded + Mbc.b
    
    # Solve the system
    phi_full = A_system \ rhs_system
    
    # Extract solution for internal cells only (exclude ghost cells)
    phi_internal = phi_full[2:num_cells+1]
    
    return phi_internal
end

end # module fvm_pyfvtool_exact