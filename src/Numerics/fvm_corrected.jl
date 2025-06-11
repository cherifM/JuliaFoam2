# src/Numerics/fvm_corrected.jl
# CORRECTED finite volume method (FVM) operators with proper sign conventions

module fvm_corrected

using ...CFDCore: AbstractMesh, ScalarField, VectorField, Field, AbstractBoundaryCondition, DirichletBC, NeumannBC
using LinearAlgebra
using SparseArrays
using StaticArrays
using Printf

# ============================================================================
# FVM MATRIX TYPE WITH ENHANCED FEATURES
# ============================================================================

"""
Enhanced FVM Matrix type that supports under-relaxation and verification
"""
mutable struct FvMatrix{T}
    A::SparseMatrixCSC{T,Int}  # Coefficient matrix
    b::Vector{T}                # Source vector
    diag_relaxation::Vector{T}  # For under-relaxation storage
end

FvMatrix(A::SparseMatrixCSC{T,Int}, b::Vector{T}) where T = FvMatrix(A, b, zeros(T, size(A,1)))

# ============================================================================
# CORRECTED LAPLACIAN OPERATOR WITH PROPER SIGNS
# ============================================================================

"""
    laplacian(gamma::Float64, field::ScalarField; current_time::Float64=0.0)

Constructs the CORRECT Laplacian matrix for: ∇·(γ∇φ) = source

CRITICAL CORRECTIONS:
- POSITIVE diagonal coefficients (for stability)
- NEGATIVE off-diagonal coefficients (for diffusion)
- Proper boundary condition handling
- Conservation property maintained

The resulting matrix A satisfies: A*φ - b = ∇·(γ∇φ)
"""
function laplacian(gamma::Float64, field::ScalarField; current_time::Float64=0.0)
    mesh = field.mesh
    num_cells = length(mesh.cells)
    
    # Storage for matrix assembly
    I = Int[]      # Row indices
    J = Int[]      # Column indices  
    V = Float64[]  # Values
    b = zeros(Float64, num_cells)  # RHS vector
    
    # Pre-allocate diagonal accumulator for efficiency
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
            d_Cf = max(d_Cf, 1e-12)  # Avoid division by zero
            
            # Diffusion coefficient for this face
            D_f = gamma * face.area / d_Cf
            
            if bc isa DirichletBC
                # Dirichlet BC: φ_f = φ_b (specified value)
                # Flux = γ * A_f * (φ_b - φ_P) / d_Cf
                # Matrix contribution: +D_f to diagonal (POSITIVE)
                diag_coeffs[owner_idx] += D_f
                
                # RHS contribution: D_f * φ_b
                boundary_value = bc.value(face.center..., current_time)
                b[owner_idx] += D_f * boundary_value
                
            elseif bc isa NeumannBC
                # Neumann BC: ∂φ/∂n = g (specified gradient)
                # Flux = γ * A_f * g
                # No matrix contribution (zero flux condition)
                
                gradient_value = bc.gradient(face.center..., current_time)
                b[owner_idx] += gamma * face.area * gradient_value
            end
            
        else
            # ==== INTERNAL FACE HANDLING ====
            neighbor_idx = face.neighbor
            
            # CRITICAL: Ensure indices are valid
            if neighbor_idx < 1 || neighbor_idx > num_cells
                error("Invalid neighbor index $neighbor_idx for face $face_idx")
            end
            
            # Vector from owner to neighbor cell centers
            d_PN = mesh.cells[neighbor_idx].center - mesh.cells[owner_idx].center
            d_PN_mag = norm(d_PN)
            d_PN_mag = max(d_PN_mag, 1e-12)
            
            # Unit vector from P to N
            e_PN = d_PN / d_PN_mag
            
            # Face normal (should point from owner to neighbor)
            n_f = normalize(face.normal)
            
            # Check for non-orthogonality
            cos_theta = dot(e_PN, n_f)
            orthogonality_angle = acos(clamp(cos_theta, -1.0, 1.0)) * 180/π
            
            if abs(orthogonality_angle) > 60.0
                @debug "High non-orthogonality detected: $(orthogonality_angle)° at face $face_idx"
            end
            
            # ORTHOGONAL CONTRIBUTION (implicit treatment)
            # Effective distance (orthogonal component)
            d_orthogonal = abs(dot(d_PN, n_f))
            d_orthogonal = max(d_orthogonal, 0.1 * d_PN_mag)  # Limit correction
            
            # Diffusion coefficient
            D_f = gamma * face.area / d_orthogonal
            
            # CORRECT SIGN CONVENTION:
            # Owner cell (P): coefficient +D_f on diagonal, -D_f off-diagonal
            # Neighbor cell (N): coefficient +D_f on diagonal, -D_f off-diagonal
            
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
            
            # NON-ORTHOGONAL CORRECTION (explicit treatment)
            # This would be added to the source term in an iterative solver
            # For now, we skip this for the basic implementation
        end
    end
    
    # Add diagonal coefficients to matrix
    for i in 1:num_cells
        push!(I, i)
        push!(J, i)
        push!(V, diag_coeffs[i])
    end
    
    # FINITE VOLUME NORMALIZATION
    # For finite volume method: ∇²φ = (1/V) * Σ(face_fluxes)
    for k in 1:length(I)
        cell_idx = I[k]
        V[k] /= mesh.cells[cell_idx].volume
    end
    
    # Normalize source term
    for cell_idx in 1:num_cells
        b[cell_idx] /= mesh.cells[cell_idx].volume
    end
    
    # Assemble sparse matrix
    A = sparse(I, J, V, num_cells, num_cells)
    
    return FvMatrix(A, b)
end

# ============================================================================
# CORRECTED DIVERGENCE OPERATOR WITH CONSERVATION
# ============================================================================

"""
    div(flux_field::ScalarField, phi_field::ScalarField; scheme::Symbol=:upwind)

Constructs divergence matrix for convection term: ∇·(φU)
where flux_field contains face fluxes F_f = ρ U_f · S_f

Ensures discrete conservation properties.
"""
function div(flux_field::ScalarField, phi_field::ScalarField; scheme::Symbol=:upwind, current_time::Float64=0.0)
    mesh = phi_field.mesh
    num_cells = length(mesh.cells)
    
    if length(flux_field.data) != length(mesh.faces)
        error("flux_field must have face data (one value per face)")
    end
    
    I = Int[]
    J = Int[]
    V = Float64[]
    b = zeros(Float64, num_cells)
    
    # Process all faces
    for face_idx in 1:length(mesh.faces)
        face = mesh.faces[face_idx]
        owner_idx = face.owner
        F_f = flux_field.data[face_idx]  # Mass flux through face
        
        if face.boundary
            # Boundary face
            bc = get_boundary_condition(phi_field, face_idx)
            
            if bc isa DirichletBC
                # Fixed value: use boundary value
                phi_b = bc.value(face.center..., current_time)
                b[owner_idx] += F_f * phi_b
                
            elseif bc isa NeumannBC
                # Zero gradient: use owner value
                push!(I, owner_idx)
                push!(J, owner_idx)
                push!(V, F_f)
            end
            
        else
            # Internal face
            neighbor_idx = face.neighbor
            
            if scheme == :upwind
                # First-order upwind
                if F_f >= 0
                    # Flow from owner to neighbor: use owner value
                    push!(I, owner_idx); push!(J, owner_idx); push!(V, F_f)
                    push!(I, neighbor_idx); push!(J, owner_idx); push!(V, -F_f)
                else
                    # Flow from neighbor to owner: use neighbor value
                    push!(I, owner_idx); push!(J, neighbor_idx); push!(V, F_f)
                    push!(I, neighbor_idx); push!(J, neighbor_idx); push!(V, -F_f)
                end
                
            elseif scheme == :central
                # Central differencing: φ_f = 0.5*(φ_P + φ_N)
                push!(I, owner_idx); push!(J, owner_idx); push!(V, 0.5*F_f)
                push!(I, owner_idx); push!(J, neighbor_idx); push!(V, 0.5*F_f)
                push!(I, neighbor_idx); push!(J, owner_idx); push!(V, -0.5*F_f)
                push!(I, neighbor_idx); push!(J, neighbor_idx); push!(V, -0.5*F_f)
                
            elseif scheme == :blend
                # Placeholder for blended schemes
                error("Blended scheme not yet implemented")
            end
        end
    end
    
    # Normalize by cell volume
    for k in 1:length(I)
        cell_idx = I[k]
        V[k] /= mesh.cells[cell_idx].volume
    end
    
    for cell_idx in 1:num_cells
        b[cell_idx] /= mesh.cells[cell_idx].volume
    end
    
    A = sparse(I, J, V, num_cells, num_cells)
    
    return FvMatrix(A, b)
end

# ============================================================================
# TIME DERIVATIVE OPERATOR
# ============================================================================

"""
    ddt(rho::Float64, phi_field::ScalarField, phi_old::ScalarField, dt::Float64)

Time derivative using Euler implicit: ρ*(φ^{n+1} - φ^n)/Δt
"""
function ddt(rho::Float64, phi_field::ScalarField, phi_old::ScalarField, dt::Float64)
    mesh = phi_field.mesh
    num_cells = length(mesh.cells)
    
    if dt <= 0
        error("Time step must be positive")
    end
    
    # Diagonal matrix coefficients
    diagonal_coeffs = zeros(Float64, num_cells)
    b = zeros(Float64, num_cells)
    
    for i in 1:num_cells
        coeff = rho * mesh.cells[i].volume / dt
        diagonal_coeffs[i] = coeff
        b[i] = coeff * phi_old.data[i]
    end
    
    A = spdiagm(0 => diagonal_coeffs)
    return FvMatrix(A, b)
end

# ============================================================================
# RHIE-CHOW INTERPOLATION
# ============================================================================

"""
    rhie_chow_interpolation!(face_fluxes, U_field, p_field, A_diag, mesh)

Applies Rhie-Chow interpolation to prevent pressure-velocity decoupling.
This is CRITICAL for collocated grids to avoid checkerboard patterns.
"""
function rhie_chow_interpolation!(face_fluxes, U_field, p_field, A_diag, mesh)
    num_faces = length(mesh.faces)
    
    for face_idx in 1:num_faces
        face = mesh.faces[face_idx]
        
        if !face.boundary
            owner_idx = face.owner
            neighbor_idx = face.neighbor
            
            # Interpolation weights (distance-based)
            d_Pf = norm(face.center - mesh.cells[owner_idx].center)
            d_Nf = norm(face.center - mesh.cells[neighbor_idx].center)
            w_f = d_Nf / (d_Pf + d_Nf)  # Weight for owner contribution
            
            # 1. Interpolate velocity to face (standard)
            U_P = U_field.data[owner_idx]
            U_N = U_field.data[neighbor_idx]
            U_f_standard = w_f * U_P + (1-w_f) * U_N
            
            # 2. Face area vector
            S_f = face.normal * face.area
            
            # 3. Standard flux
            flux_standard = dot(U_f_standard, S_f)
            
            # 4. Rhie-Chow correction terms
            # Interpolate 1/A_diag to face
            inv_A_P = 1.0 / A_diag[owner_idx]
            inv_A_N = 1.0 / A_diag[neighbor_idx]
            inv_A_f = w_f * inv_A_P + (1-w_f) * inv_A_N
            
            # Pressure gradient
            d_PN = mesh.cells[neighbor_idx].center - mesh.cells[owner_idx].center
            d_PN_mag = norm(d_PN)
            
            # Pressure difference
            Δp = p_field.data[neighbor_idx] - p_field.data[owner_idx]
            
            # Rhie-Chow correction flux
            correction = inv_A_f * Δp * face.area / d_PN_mag
            
            # Final corrected flux
            face_fluxes[face_idx] = flux_standard - correction
        else
            # Boundary face: use boundary conditions
            owner_idx = face.owner
            U_b = U_field.data[owner_idx]  # Simple treatment for now
            face_fluxes[face_idx] = dot(U_b, face.normal * face.area)
        end
    end
end

# ============================================================================
# UNDER-RELAXATION
# ============================================================================

"""
    apply_under_relaxation!(fv_matrix, phi_old, alpha)

Applies under-relaxation to improve iterative convergence:
A' = A/α, b' = b + (1-α)/α * diag(A) * φ_old
"""
function apply_under_relaxation!(fv_matrix::FvMatrix, phi_old, alpha::Float64)
    if !(0.0 < alpha <= 1.0)
        error("Relaxation factor must be in (0,1], got $alpha")
    end
    
    if alpha ≈ 1.0
        return  # No relaxation needed
    end
    
    n = size(fv_matrix.A, 1)
    
    # Extract and store original diagonal
    for i in 1:n
        fv_matrix.diag_relaxation[i] = fv_matrix.A[i,i]
    end
    
    # Scale entire matrix
    fv_matrix.A ./= alpha
    
    # Add relaxation source term
    relax_factor = (1.0 - alpha) / alpha
    for i in 1:n
        fv_matrix.b[i] += relax_factor * fv_matrix.diag_relaxation[i] * phi_old[i]
    end
end

# ============================================================================
# VERIFICATION FUNCTIONS
# ============================================================================

"""
    verify_laplacian_matrix(A, b, name)

Verifies that the Laplacian matrix has correct properties:
- Positive diagonal elements
- Negative off-diagonal elements
- Row sum = 0 for internal cells (conservation)
"""
function verify_laplacian_matrix(A, b, name="Matrix")
    n = size(A, 1)
    
    # Check diagonal elements
    diag_negative = false
    for i in 1:n
        if A[i,i] < 0
            @warn "$name: Negative diagonal at row $i: $(A[i,i])"
            diag_negative = true
        end
    end
    
    # Check off-diagonal elements
    rows = rowvals(A)
    vals = nonzeros(A)
    offdiag_positive = false
    for col in 1:n
        for idx in nzrange(A, col)
            row = rows[idx]
            if row != col && vals[idx] > 1e-12
                @warn "$name: Positive off-diagonal at ($row,$col): $(vals[idx])"
                offdiag_positive = true
            end
        end
    end
    
    # Check conservation (row sums)
    conservation_error = false
    for i in 1:n
        row_sum = sum(A[i,:])
        if abs(row_sum) > 1e-10 && abs(b[i]) < 1e-10
            @debug "$name: Non-zero row sum at row $i: $row_sum (b=$b[i])"
            conservation_error = true
        end
    end
    
    return !diag_negative && !offdiag_positive && !conservation_error
end

"""
    verify_conservation(A, b, flux_field, name)

Verifies discrete conservation for divergence operator.
"""
function verify_conservation(A, b, flux_field, name="Divergence")
    # Global conservation: sum of all divergences should equal net boundary flux
    n = size(A, 1)
    ones_vec = ones(n)
    total_div = sum(A * ones_vec) + sum(b)
    
    total_boundary_flux = 0.0
    mesh = flux_field.mesh
    for (i, flux) in enumerate(flux_field.data)
        if mesh.faces[i].boundary
            total_boundary_flux += flux
        end
    end
    
    conservation_error = abs(total_div - total_boundary_flux)
    if conservation_error > 1e-10
        @warn "$name: Conservation error: div=$total_div, boundary_flux=$total_boundary_flux, error=$conservation_error"
        return false
    end
    
    return true
end

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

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

# ============================================================================
# SOURCE TERM FUNCTIONS
# ============================================================================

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
        b = [source * mesh.cells[i].volume for i in 1:num_cells]
    else
        # Cell-wise source
        if length(source) != num_cells
            error("Source vector length must match number of cells")
        end
        b = [source[i] * mesh.cells[i].volume for i in 1:num_cells]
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
        diagonal_coeffs = [-source * mesh.cells[i].volume for i in 1:num_cells]
    else
        # Cell-wise source
        if length(source) != num_cells
            error("Source vector length must match number of cells")
        end
        diagonal_coeffs = [-source[i] * mesh.cells[i].volume for i in 1:num_cells]
    end
    
    A = spdiagm(0 => diagonal_coeffs)
    b = zeros(Float64, num_cells)
    
    return FvMatrix(A, b)
end

# ============================================================================
# MATRIX OPERATIONS
# ============================================================================

import Base: +, -, *

function +(A::FvMatrix{T}, B::FvMatrix{S}) where {T,S}
    R = promote_type(T, S)
    return FvMatrix{R}(A.A + B.A, A.b + B.b, zeros(R, size(A.A,1)))
end

function -(A::FvMatrix{T}, B::FvMatrix{S}) where {T,S}
    R = promote_type(T, S)
    return FvMatrix{R}(A.A - B.A, A.b - B.b, zeros(R, size(A.A,1)))
end

function *(α::Number, A::FvMatrix{T}) where T
    R = promote_type(typeof(α), T)
    return FvMatrix{R}(α * A.A, α * A.b, zeros(R, size(A.A,1)))
end

*(A::FvMatrix{T}, α::Number) where T = α * A

# ============================================================================
# SOLVE FUNCTION
# ============================================================================

"""
Solve the linear system with optional under-relaxation
"""
function solve(fv_matrix::FvMatrix; phi_old::Union{Vector, Nothing}=nothing, alpha::Float64=1.0)
    if alpha < 1.0 && phi_old !== nothing
        # Apply under-relaxation
        relaxed_matrix = FvMatrix(copy(fv_matrix.A), copy(fv_matrix.b), copy(fv_matrix.diag_relaxation))
        apply_under_relaxation!(relaxed_matrix, phi_old, alpha)
        return relaxed_matrix.A \ relaxed_matrix.b
    else
        return fv_matrix.A \ fv_matrix.b
    end
end

end # module fvm_corrected