# src/Numerics/fvm.jl
# Mathematically correct finite volume method (FVM) operators for implicit discretization

module fvm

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
    laplacian(gamma::Float64, field::ScalarField)

Construct matrix for implicit discretization of Laplacian term: ∇·(γ∇φ)

CRITICAL: This follows XCALibre sign conventions:
- Matrix represents -∇·(γ∇φ) 
- Use -(A*φ - b) to get +∇·(γ∇φ)
- Negative diagonal coefficients for internal cells
- Positive off-diagonal coefficients  
- Proper boundary condition handling

The resulting matrix A satisfies: -∇·(γ∇φ) = A*φ - b
"""
function laplacian(gamma::Float64, field::ScalarField; current_time::Float64=0.0)
    mesh = field.mesh
    num_cells = length(mesh.cells)
    
    # Matrix assembly arrays
    I = Int[]
    J_vec = Int[]
    V = Float64[]
    b = zeros(Float64, num_cells)
    
    # Process all faces for matrix assembly
    for face_idx in 1:length(mesh.faces)
        face = mesh.faces[face_idx]
        owner_idx = face.owner
        
        if face.boundary
            # Boundary face handling
            bc = get_boundary_condition(field, face_idx)
            
            if bc isa DirichletBC
                # Dirichlet BC: fixed value at boundary
                # In finite differences, this represents a "ghost cell" connection
                
                # EXACT XCALibre Dirichlet boundary implementation
                # From @define_boundary Dirichlet Laplacian{Linear}
                
                # XCALibre boundary calculation
                J = gamma  # term.flux[fID] in XCALibre
                area = face.area
                delta = norm(face.center - mesh.cells[owner_idx].center)
                delta = max(delta, 1e-12)
                
                # Try using half cell-width for more symmetric stencil
                # delta = mesh.cells[owner_idx].volume / area / 2  # dx/2 for 1D
                
                # XCALibre exact formula: flux = J*area/delta, ap = term.sign*(-flux)
                flux = J * area / delta
                ap = -flux  # term.sign*(-flux) where term.sign = 1 for Laplacian
                boundary_value = bc.value(face.center..., current_time)
                an = ap * boundary_value
                
                # XCALibre matrix assembly: diagonal += ap, RHS += an
                # Matrix diagonal contribution: ap gets ADDED to diagonal
                push!(I, owner_idx); push!(J_vec, owner_idx); push!(V, ap)
                
                # RHS contribution: an = ap * bc.value
                b[owner_idx] += an
                
            elseif bc isa NeumannBC
                # Neumann BC: specified gradient ∂φ/∂n = g
                # Flux: γ * g * A_f
                
                specified_gradient = bc.gradient(face.center..., current_time)
                flux = gamma * specified_gradient * face.area
                b[owner_idx] += flux
                
            end
        else
            # Internal face handling - EXACT XCALibre implementation
            neighbor_idx = face.neighbor
            
            # XCALibre's exact calculation from lines 49-58
            area = face.area
            normal = face.normal
            delta = norm(mesh.cells[neighbor_idx].center - mesh.cells[owner_idx].center)
            delta = max(delta, 1e-12)
            
            # XCALibre's effective face area calculation
            dPN = mesh.cells[neighbor_idx].center - mesh.cells[owner_idx].center
            n = normal  # ns = 1 for internal faces typically
            Ef = dPN * (dot(n,n) / dot(dPN,n)) * area
            Ef_mag = norm(Ef)
            
            # XCALibre coefficient: ap = term.sign*(term.flux[fID] * Ef_mag)/delta
            # For Laplacian: term.sign = 1, term.flux = gamma
            ap = gamma * Ef_mag / delta
            
            # XCALibre matrix assembly: ac = -ap, an = ap
            # Owner cell contributions
            push!(I, owner_idx); push!(J_vec, owner_idx); push!(V, -ap)       # ac = -ap (diagonal)
            push!(I, owner_idx); push!(J_vec, neighbor_idx); push!(V, ap)     # an = ap (off-diagonal)
            
            # Neighbor cell contributions  
            push!(I, neighbor_idx); push!(J_vec, neighbor_idx); push!(V, -ap) # ac = -ap (diagonal)
            push!(I, neighbor_idx); push!(J_vec, owner_idx); push!(V, ap)     # an = ap (off-diagonal)
        end
    end
    
    # CORRECT FINITE VOLUME NORMALIZATION
    # For finite volume method: ∇²φ = (1/V) * Σ(face_fluxes)
    # This is required for proper Laplacian units and conservation
    for cell_idx in 1:num_cells
        cell_volume = mesh.cells[cell_idx].volume
        
        # Normalize matrix coefficients for this cell's row to get proper ∇²φ
        for k in 1:length(I)
            if I[k] == cell_idx
                V[k] /= cell_volume
            end
        end
        
        # Normalize source term
        b[cell_idx] /= cell_volume
    end
    
    # Assemble sparse matrix
    A = sparse(I, J_vec, V, num_cells, num_cells)
    
    return FvMatrix(A, b)
end

"""
    div(flux_field::ScalarField, phi_field::ScalarField; scheme::Symbol=:upwind)

Construct matrix for convection term: ∇·(φU) where U is the velocity field
flux_field contains face fluxes F_f = U_f · S_f

CRITICAL: Implements proper upwind/central differencing with correct signs
"""
function div(flux_field::ScalarField, phi_field::ScalarField; scheme::Symbol=:upwind, current_time::Float64=0.0)
    mesh = phi_field.mesh
    num_cells = length(mesh.cells)
    
    if length(flux_field.data) != length(mesh.faces)
        error("flux_field must have face data (one value per face)")
    end
    
    # Matrix assembly arrays
    I = Int[]
    J_vec = Int[]
    V = Float64[]
    b = zeros(Float64, num_cells)
    
    # Process all faces
    for face_idx in 1:length(mesh.faces)
        face = mesh.faces[face_idx]
        owner_idx = face.owner
        flux = flux_field.data[face_idx]  # F_f = U_f · S_f
        
        if face.boundary
            # Boundary face
            bc = get_boundary_condition(phi_field, face_idx)
            
            if bc isa DirichletBC
                # Fixed value at boundary
                boundary_value = bc.value(face.center..., current_time)
                b[owner_idx] += flux * boundary_value
            end
            
        else
            # Internal face - apply interpolation scheme
            neighbor_idx = face.neighbor
            
            if scheme == :upwind
                # Upwind scheme: use upstream value
                if flux > 0  # Flow from owner to neighbor
                    # Use owner value: φ_f = φ_P
                    push!(I, owner_idx); push!(J_vec, owner_idx); push!(V, flux)
                    push!(I, neighbor_idx); push!(J_vec, owner_idx); push!(V, -flux)
                else  # Flow from neighbor to owner
                    # Use neighbor value: φ_f = φ_N
                    push!(I, owner_idx); push!(J_vec, neighbor_idx); push!(V, flux)
                    push!(I, neighbor_idx); push!(J_vec, neighbor_idx); push!(V, -flux)
                end
                
            elseif scheme == :central
                # Central differencing: φ_f = 0.5*(φ_P + φ_N)
                coeff = 0.5 * flux
                
                # Owner contributions
                push!(I, owner_idx); push!(J_vec, owner_idx); push!(V, coeff)
                push!(I, owner_idx); push!(J_vec, neighbor_idx); push!(V, coeff)
                
                # Neighbor contributions (opposite signs)
                push!(I, neighbor_idx); push!(J_vec, owner_idx); push!(V, -coeff)
                push!(I, neighbor_idx); push!(J_vec, neighbor_idx); push!(V, -coeff)
                
            else
                error("Unknown convection scheme: $scheme")
            end
        end
    end
    
    # Assemble sparse matrix
    A = sparse(I, J_vec, V, num_cells, num_cells)
    
    return FvMatrix(A, b)
end

"""
    ddt(phi_field::ScalarField, phi_old::ScalarField, dt::Float64)

Time derivative term: ∂φ/∂t using Euler implicit scheme
Returns matrix for (φ^{n+1} - φ^n)/Δt
"""
function ddt(phi_field::ScalarField, phi_old::ScalarField, dt::Float64)
    mesh = phi_field.mesh
    num_cells = length(mesh.cells)
    
    if dt <= 0
        error("Time step must be positive")
    end
    
    # Diagonal matrix: (1/Δt) * V * I
    diagonal_coeffs = zeros(Float64, num_cells)
    b = zeros(Float64, num_cells)
    
    for cell_idx in 1:num_cells
        cell = mesh.cells[cell_idx]
        coeff = cell.volume / dt
        
        diagonal_coeffs[cell_idx] = coeff
        b[cell_idx] = coeff * phi_old.data[cell_idx]
    end
    
    A = spdiagm(diagonal_coeffs)
    return FvMatrix(A, b)
end

"""
    Su(source::Union{Float64, Vector{Float64}}, field::ScalarField)

Explicit source term: adds to RHS vector
"""
function Su(source::Union{Float64, Vector{Float64}}, field::ScalarField)
    mesh = field.mesh
    num_cells = length(mesh.cells)
    
    A = spzeros(Float64, num_cells, num_cells)
    
    if source isa Float64
        # Uniform source
        b = fill(source, num_cells)
    else
        # Cell-wise source
        if length(source) != num_cells
            error("Source vector length must match number of cells")
        end
        b = copy(source)
    end
    
    return FvMatrix(A, b)
end

"""
    Sp(source::Union{Float64, Vector{Float64}}, field::ScalarField)

Implicit source term: adds to diagonal matrix (for linearization)
"""
function Sp(source::Union{Float64, Vector{Float64}}, field::ScalarField)
    mesh = field.mesh
    num_cells = length(mesh.cells)
    
    if source isa Float64
        # Uniform source
        diagonal_coeffs = fill(-source, num_cells)  # Negative because goes to LHS
    else
        # Cell-wise source
        if length(source) != num_cells
            error("Source vector length must match number of cells")
        end
        diagonal_coeffs = -source  # Negative because goes to LHS
    end
    
    A = spdiagm(diagonal_coeffs)
    b = zeros(Float64, num_cells)
    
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

# Matrix combination operators
import Base: +, -, *

function +(A::FvMatrix{T}, B::FvMatrix{S}) where {T,S}
    R = promote_type(T, S)
    return FvMatrix{R}(A.A + B.A, A.b + B.b)
end

function -(A::FvMatrix{T}, B::FvMatrix{S}) where {T,S}
    R = promote_type(T, S)
    return FvMatrix{R}(A.A - B.A, A.b - B.b)
end

function *(α::Number, A::FvMatrix{T}) where T
    R = promote_type(typeof(α), T)
    return FvMatrix{R}(α * A.A, α * A.b)
end

*(A::FvMatrix{T}, α::Number) where T = α * A

"""
Under-relaxation for iterative solvers
"""
function relax!(fv_matrix::FvMatrix{T}, phi_old::Vector{T}, alpha::Float64) where T
    if !(0.0 < alpha <= 1.0)
        error("Relaxation factor must be between 0 and 1")
    end
    
    if alpha ≈ 1.0
        return  # No relaxation
    end
    
    # Extract diagonal
    A_diag = diag(fv_matrix.A)
    
    # Apply under-relaxation: A_new = A/α, b_new = b + (1-α)/α * A_diag * φ_old
    fv_matrix.A ./= alpha
    fv_matrix.b .+= ((1.0 - alpha) / alpha) .* A_diag .* phi_old
    
    return nothing
end

"""
Solve the linear system
"""
function solve(fv_matrix::FvMatrix; phi_old::Union{Vector, Nothing}=nothing, alpha::Float64=1.0)
    if alpha < 1.0 && phi_old !== nothing
        # Apply under-relaxation
        relaxed_matrix = FvMatrix(copy(fv_matrix.A), copy(fv_matrix.b))
        relax!(relaxed_matrix, phi_old, alpha)
        return relaxed_matrix.A \ relaxed_matrix.b
    else
        return fv_matrix.A \ fv_matrix.b
    end
end

end # module fvm