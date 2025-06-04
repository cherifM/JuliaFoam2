# src/Solvers/LinearSolvers.jl
module LinearSolvers

export AbstractLinearSolver, AbstractPreconditioner
export PCG, BiCGSTAB, GMRES, AMG, MatrixFreeAMG, ParallelAMG
export JacobiPreconditioner, ILUPreconditioner, AMGPreconditioner
export solve!, solve

using LinearAlgebra
using SparseArrays
using MPI
using CUDA
using Base.Threads
using LoopVectorization

# Abstract types
abstract type AbstractLinearSolver end
abstract type AbstractPreconditioner end
abstract type AbstractAMGSolver <: AbstractLinearSolver end

# Solver result type
struct SolverResult{T}
    x::Vector{T}
    converged::Bool
    iterations::Int
    residual::T
    residual_history::Vector{T}
end

# ============================================================================
# Preconditioners
# ============================================================================

struct JacobiPreconditioner{T} <: AbstractPreconditioner
    diag::Vector{T}
end

function JacobiPreconditioner(A::SparseMatrixCSC)
    JacobiPreconditioner(1.0 ./ diag(A))
end

function apply!(y::Vector, P::JacobiPreconditioner, x::Vector)
    @turbo for i in eachindex(y)
        y[i] = P.diag[i] * x[i]
    end
end

struct ILUPreconditioner{T} <: AbstractPreconditioner
    L::SparseMatrixCSC{T,Int}
    U::SparseMatrixCSC{T,Int}
end

function ILUPreconditioner(A::SparseMatrixCSC; droptol=1e-4)
    n = size(A, 1)
    L = spzeros(n, n)
    U = spzeros(n, n)
    
    # Incomplete LU factorization
    for i = 1:n
        for k in nzrange(A, i)
            j = A.rowval[k]
            if j <= i
                L[i,j] = A[k,j]
                for p = 1:j-1
                    if L[i,p] != 0 && U[p,j] != 0
                        L[i,j] -= L[i,p] * U[p,j]
                    end
                end
                if j < i
                    L[i,j] /= U[j,j]
                else
                    U[i,i] = L[i,i]
                end
            else
                U[i,j] = A[k,j]
                for p = 1:i-1
                    if L[i,p] != 0 && U[p,j] != 0
                        U[i,j] -= L[i,p] * U[p,j]
                    end
                end
            end
        end
    end
    
    # Apply drop tolerance
    droptol!(L, droptol)
    droptol!(U, droptol)
    
    return ILUPreconditioner(L, U)
end

function apply!(y::Vector, P::ILUPreconditioner, x::Vector)
    # Solve L*U*y = x
    z = similar(x)
    
    # Forward substitution: L*z = x
    ldiv!(z, LowerTriangular(P.L), x)
    
    # Backward substitution: U*y = z
    ldiv!(y, UpperTriangular(P.U), z)
end

# ============================================================================
# Standard Iterative Solvers
# ============================================================================

struct PCG <: AbstractLinearSolver
    tol::Float64
    maxiter::Int
    preconditioner::Union{Nothing, AbstractPreconditioner}
    verbose::Bool
end

PCG(; tol=1e-6, maxiter=1000, preconditioner=nothing, verbose=false) = 
    PCG(tol, maxiter, preconditioner, verbose)

function solve(solver::PCG, A::SparseMatrixCSC{T}, b::Vector{T}, x0::Union{Nothing,Vector{T}}=nothing) where T
    n = length(b)
    x = x0 === nothing ? zeros(T, n) : copy(x0)
    
    r = b - A * x
    residual_history = T[]
    
    if solver.preconditioner !== nothing
        z = similar(r)
        apply!(z, solver.preconditioner, r)
        p = copy(z)
        rz_old = dot(r, z)
    else
        p = copy(r)
        rz_old = dot(r, r)
    end
    
    push!(residual_history, sqrt(abs(rz_old)))
    
    for iter = 1:solver.maxiter
        Ap = A * p
        α = rz_old / dot(p, Ap)
        
        @turbo for i in eachindex(x)
            x[i] += α * p[i]
            r[i] -= α * Ap[i]
        end
        
        if solver.preconditioner !== nothing
            apply!(z, solver.preconditioner, r)
            rz_new = dot(r, z)
        else
            rz_new = dot(r, r)
        end
        
        res_norm = sqrt(abs(rz_new))
        push!(residual_history, res_norm)
        
        if solver.verbose && iter % 10 == 0
            println("PCG iteration $iter: residual = $res_norm")
        end
        
        if res_norm < solver.tol
            return SolverResult(x, true, iter, res_norm, residual_history)
        end
        
        β = rz_new / rz_old
        
        if solver.preconditioner !== nothing
            @turbo for i in eachindex(p)
                p[i] = z[i] + β * p[i]
            end
        else
            @turbo for i in eachindex(p)
                p[i] = r[i] + β * p[i]
            end
        end
        
        rz_old = rz_new
    end
    
    return SolverResult(x, false, solver.maxiter, sqrt(abs(rz_old)), residual_history)
end

struct BiCGSTAB <: AbstractLinearSolver
    tol::Float64
    maxiter::Int
    preconditioner::Union{Nothing, AbstractPreconditioner}
    verbose::Bool
end

BiCGSTAB(; tol=1e-6, maxiter=1000, preconditioner=nothing, verbose=false) = 
    BiCGSTAB(tol, maxiter, preconditioner, verbose)

function solve(solver::BiCGSTAB, A::SparseMatrixCSC{T}, b::Vector{T}, x0::Union{Nothing,Vector{T}}=nothing) where T
    n = length(b)
    x = x0 === nothing ? zeros(T, n) : copy(x0)
    
    r = b - A * x
    r0 = copy(r)
    
    ρ_old = α = ω = one(T)
    v = zeros(T, n)
    p = zeros(T, n)
    
    residual_history = T[]
    push!(residual_history, norm(r))
    
    for iter = 1:solver.maxiter
        ρ = dot(r0, r)
        
        if abs(ρ) < eps(T)
            return SolverResult(x, false, iter, norm(r), residual_history)
        end
        
        β = (ρ / ρ_old) * (α / ω)
        
        @turbo for i in eachindex(p)
            p[i] = r[i] + β * (p[i] - ω * v[i])
        end
        
        # Apply preconditioner if available
        if solver.preconditioner !== nothing
            p_hat = similar(p)
            apply!(p_hat, solver.preconditioner, p)
            v = A * p_hat
        else
            v = A * p
        end
        
        α = ρ / dot(r0, v)
        
        s = similar(r)
        @turbo for i in eachindex(s)
            s[i] = r[i] - α * v[i]
        end
        
        # Check for early convergence
        s_norm = norm(s)
        if s_norm < solver.tol
            @turbo for i in eachindex(x)
                x[i] += α * p[i]
            end
            return SolverResult(x, true, iter, s_norm, residual_history)
        end
        
        # Apply preconditioner if available
        if solver.preconditioner !== nothing
            s_hat = similar(s)
            apply!(s_hat, solver.preconditioner, s)
            t = A * s_hat
        else
            t = A * s
        end
        
        ω = dot(t, s) / dot(t, t)
        
        @turbo for i in eachindex(x)
            x[i] += α * p[i] + ω * s[i]
            r[i] = s[i] - ω * t[i]
        end
        
        res_norm = norm(r)
        push!(residual_history, res_norm)
        
        if solver.verbose && iter % 10 == 0
            println("BiCGSTAB iteration $iter: residual = $res_norm")
        end
        
        if res_norm < solver.tol
            return SolverResult(x, true, iter, res_norm, residual_history)
        end
        
        ρ_old = ρ
    end
    
    return SolverResult(x, false, solver.maxiter, norm(r), residual_history)
end

struct GMRES <: AbstractLinearSolver
    tol::Float64
    maxiter::Int
    restart::Int
    preconditioner::Union{Nothing, AbstractPreconditioner}
    verbose::Bool
end

GMRES(; tol=1e-6, maxiter=1000, restart=30, preconditioner=nothing, verbose=false) = 
    GMRES(tol, maxiter, restart, preconditioner, verbose)

function solve(solver::GMRES, A::SparseMatrixCSC{T}, b::Vector{T}, x0::Union{Nothing,Vector{T}}=nothing) where T
    n = length(b)
    x = x0 === nothing ? zeros(T, n) : copy(x0)
    
    residual_history = T[]
    
    for outer = 1:div(solver.maxiter, solver.restart)
        r = b - A * x
        β = norm(r)
        push!(residual_history, β)
        
        if β < solver.tol
            return SolverResult(x, true, (outer-1)*solver.restart, β, residual_history)
        end
        
        V = zeros(T, n, solver.restart + 1)
        H = zeros(T, solver.restart + 1, solver.restart)
        
        V[:, 1] = r / β
        s = zeros(T, solver.restart + 1)
        s[1] = β
        
        for j = 1:solver.restart
            # Apply preconditioner if available
            if solver.preconditioner !== nothing
                w = similar(V[:, j])
                apply!(w, solver.preconditioner, V[:, j])
                w = A * w
            else
                w = A * V[:, j]
            end
            
            # Arnoldi process
            for i = 1:j
                H[i, j] = dot(w, V[:, i])
                @turbo for k in eachindex(w)
                    w[k] -= H[i, j] * V[k, i]
                end
            end
            
            H[j+1, j] = norm(w)
            
            if H[j+1, j] > eps(T)
                V[:, j+1] = w / H[j+1, j]
            end
            
            # Apply Givens rotations
            for i = 1:j-1
                temp = H[i, j]
                H[i, j] = H[i, i] / sqrt(H[i, i]^2 + H[i+1, i]^2) * temp +
                          H[i+1, i] / sqrt(H[i, i]^2 + H[i+1, i]^2) * H[i+1, j]
                H[i+1, j] = -H[i+1, i] / sqrt(H[i, i]^2 + H[i+1, i]^2) * temp +
                            H[i, i] / sqrt(H[i, i]^2 + H[i+1, i]^2) * H[i+1, j]
            end
            
            # New Givens rotation
            if abs(H[j+1, j]) > eps(T)
                r_norm = sqrt(H[j, j]^2 + H[j+1, j]^2)
                c = H[j, j] / r_norm
                s_rot = H[j+1, j] / r_norm
                H[j, j] = r_norm
                H[j+1, j] = 0
                
                temp = s[j]
                s[j] = c * temp
                s[j+1] = -s_rot * temp
            end
            
            res_norm = abs(s[j+1])
            push!(residual_history, res_norm)
            
            if solver.verbose && ((outer-1)*solver.restart + j) % 10 == 0
                println("GMRES iteration $((outer-1)*solver.restart + j): residual = $res_norm")
            end
            
            if res_norm < solver.tol
                # Solve upper triangular system
                y = H[1:j, 1:j] \ s[1:j]
                
                # Update solution
                for i = 1:j
                    @turbo for k in eachindex(x)
                        x[k] += y[i] * V[k, i]
                    end
                end
                
                return SolverResult(x, true, (outer-1)*solver.restart + j, res_norm, residual_history)
            end
        end
        
        # Solve upper triangular system
        y = H[1:solver.restart, 1:solver.restart] \ s[1:solver.restart]
        
        # Update solution
        for i = 1:solver.restart
            @turbo for k in eachindex(x)
                x[k] += y[i] * V[k, i]
            end
        end
    end
    
    return SolverResult(x, false, solver.maxiter, residual_history[end], residual_history)
end

# ============================================================================
# AMG Components
# ============================================================================

struct AMGLevel{T}
    A::Union{SparseMatrixCSC{T,Int}, Nothing}  # Nothing for matrix-free
    P::Union{SparseMatrixCSC{T,Int}, Nothing}  # Prolongation
    R::Union{SparseMatrixCSC{T,Int}, Nothing}  # Restriction
    smoother::AbstractLinearSolver
    level::Int
end

# Classical AMG coarsening
function classical_coarsening(A::SparseMatrixCSC{T}) where T
    n = size(A, 1)
    C = falses(n)  # Coarse points
    F = falses(n)  # Fine points
    U = trues(n)   # Undecided points
    
    # Compute strength matrix
    S = strength_matrix(A)
    
    # Compute lambda (number of strong connections)
    lambda = vec(sum(S, dims=2))
    
    while any(U)
        # Find undecided point with maximum lambda
        i = argmax(lambda .* U)
        
        # Make i a C-point
        C[i] = true
        U[i] = false
        
        # Make all undecided strongly connected points F-points
        for j in findnz(S[i, :])[1]
            if U[j]
                F[j] = true
                U[j] = false
            end
        end
        
        # Update lambda
        for j in findnz(S[:, i])[1]
            if U[j]
                lambda[j] += 1
            end
        end
    end
    
    return C, F
end

function strength_matrix(A::SparseMatrixCSC{T}, θ=0.25) where T
    n = size(A, 1)
    rows, cols, vals = Int[], Int[], T[]
    
    for i = 1:n
        # Find maximum off-diagonal element
        max_val = zero(T)
        for k in nzrange(A, i)
            j = A.rowval[k]
            if i != j && abs(A.nzval[k]) > max_val
                max_val = abs(A.nzval[k])
            end
        end
        
        # Mark strong connections
        for k in nzrange(A, i)
            j = A.rowval[k]
            if i != j && abs(A.nzval[k]) >= θ * max_val
                push!(rows, i)
                push!(cols, j)
                push!(vals, one(T))
            end
        end
    end
    
    return sparse(rows, cols, vals, n, n)
end

function build_interpolation(A::SparseMatrixCSC{T}, C::BitVector, F::BitVector) where T
    n = size(A, 1)
    nc = sum(C)
    
    # Map from fine to coarse indices
    coarse_idx = zeros(Int, n)
    idx = 1
    for i = 1:n
        if C[i]
            coarse_idx[i] = idx
            idx += 1
        end
    end
    
    # Build interpolation matrix
    rows, cols, vals = Int[], Int[], T[]
    
    for i = 1:n
        if C[i]
            # Coarse points interpolate to themselves
            push!(rows, i)
            push!(cols, coarse_idx[i])
            push!(vals, one(T))
        else
            # Fine points interpolate from coarse neighbors
            sum_weights = zero(T)
            coarse_neighbors = Int[]
            weights = T[]
            
            for k in nzrange(A, i)
                j = A.rowval[k]
                if C[j] && i != j
                    w = -A.nzval[k]
                    push!(coarse_neighbors, j)
                    push!(weights, w)
                    sum_weights += w
                end
            end
            
            # Normalize weights
            if sum_weights > eps(T)
                for (j, w) in zip(coarse_neighbors, weights)
                    push!(rows, i)
                    push!(cols, coarse_idx[j])
                    push!(vals, w / sum_weights)
                end
            end
        end
    end
    
    return sparse(rows, cols, vals, n, nc)
end

# ============================================================================
# Standard AMG Solver
# ============================================================================

struct AMG <: AbstractAMGSolver
    tol::Float64
    maxiter::Int
    n_levels::Int
    smoother_type::Symbol
    n_smooth::Int
    cycle_type::Symbol  # :V or :W
    verbose::Bool
end

AMG(; tol=1e-6, maxiter=100, n_levels=10, smoother_type=:jacobi, 
    n_smooth=3, cycle_type=:V, verbose=false) = 
    AMG(tol, maxiter, n_levels, smoother_type, n_smooth, cycle_type, verbose)

mutable struct AMGHierarchy{T}
    levels::Vector{AMGLevel{T}}
end

function setup_amg(solver::AMG, A::SparseMatrixCSC{T}) where T
    levels = AMGLevel{T}[]
    current_A = A
    
    for level = 1:solver.n_levels
        n = size(current_A, 1)
        
        # Create smoother for this level
        smoother = if solver.smoother_type == :jacobi
            PCG(tol=1e-10, maxiter=solver.n_smooth, 
                preconditioner=JacobiPreconditioner(current_A), verbose=false)
        elseif solver.smoother_type == :ilu
            PCG(tol=1e-10, maxiter=solver.n_smooth,
                preconditioner=ILUPreconditioner(current_A), verbose=false)
        else
            PCG(tol=1e-10, maxiter=solver.n_smooth, verbose=false)
        end
        
        if n <= 50 || level == solver.n_levels
            # Coarsest level - use direct solver
            push!(levels, AMGLevel(current_A, nothing, nothing, smoother, level))
            break
        end
        
        # Coarsen
        C, F = classical_coarsening(current_A)
        P = build_interpolation(current_A, C, F)
        R = P'  # Restriction is transpose of prolongation
        
        # Galerkin coarsening: A_coarse = R * A * P
        A_coarse = R * current_A * P
        
        push!(levels, AMGLevel(current_A, P, R, smoother, level))
        current_A = A_coarse
    end
    
    return AMGHierarchy(levels)
end

function amg_cycle!(x::Vector{T}, b::Vector{T}, hierarchy::AMGHierarchy{T}, 
                    level::Int, cycle_type::Symbol) where T
    if level == length(hierarchy.levels)
        # Coarsest level - solve exactly
        x .= hierarchy.levels[level].A \ b
        return
    end
    
    current_level = hierarchy.levels[level]
    
    # Pre-smoothing
    result = solve(current_level.smoother, current_level.A, b, x)
    x .= result.x
    
    # Compute residual
    r = b - current_level.A * x
    
    # Restrict residual
    r_coarse = current_level.R * r
    
    # Solve on coarse grid
    e_coarse = zeros(T, length(r_coarse))
    
    if cycle_type == :V
        amg_cycle!(e_coarse, r_coarse, hierarchy, level + 1, cycle_type)
    else  # W-cycle
        amg_cycle!(e_coarse, r_coarse, hierarchy, level + 1, cycle_type)
        amg_cycle!(e_coarse, r_coarse, hierarchy, level + 1, cycle_type)
    end
    
    # Prolongate correction
    e = current_level.P * e_coarse
    
    # Update solution
    x .+= e
    
    # Post-smoothing
    result = solve(current_level.smoother, current_level.A, b, x)
    x .= result.x
end

function solve(solver::AMG, A::SparseMatrixCSC{T}, b::Vector{T}, x0::Union{Nothing,Vector{T}}=nothing) where T
    hierarchy = setup_amg(solver, A)
    
    n = length(b)
    x = x0 === nothing ? zeros(T, n) : copy(x0)
    
    residual_history = T[]
    
    for iter = 1:solver.maxiter
        r = b - A * x
        res_norm = norm(r)
        push!(residual_history, res_norm)
        
        if solver.verbose && iter % 10 == 0
            println("AMG iteration $iter: residual = $res_norm")
        end
        
        if res_norm < solver.tol
            return SolverResult(x, true, iter, res_norm, residual_history)
        end
        
        amg_cycle!(x, b, hierarchy, 1, solver.cycle_type)
    end
    
    return SolverResult(x, false, solver.maxiter, residual_history[end], residual_history)
end

# ============================================================================
# Matrix-Free AMG
# ============================================================================

struct MatrixFreeOperator{F}
    apply::F  # Function that applies A*x
    n::Int
end

struct MatrixFreeAMGLevel{T}
    operator::MatrixFreeOperator
    prolongation::Union{MatrixFreeOperator, Nothing}
    restriction::Union{MatrixFreeOperator, Nothing}
    smoother::AbstractLinearSolver
    level::Int
end

struct MatrixFreeAMG <: AbstractAMGSolver
    tol::Float64
    maxiter::Int
    n_levels::Int
    smoother_type::Symbol
    n_smooth::Int
    cycle_type::Symbol
    verbose::Bool
end

MatrixFreeAMG(; tol=1e-6, maxiter=100, n_levels=5, smoother_type=:jacobi,
              n_smooth=3, cycle_type=:V, verbose=false) =
    MatrixFreeAMG(tol, maxiter, n_levels, smoother_type, n_smooth, cycle_type, verbose)

# Matrix-free Jacobi smoother
struct MatrixFreeJacobi{T}
    diag_inv::Vector{T}
    iterations::Int
end

function smooth!(x::Vector{T}, b::Vector{T}, op::MatrixFreeOperator, smoother::MatrixFreeJacobi{T}) where T
    r = similar(b)
    
    for iter = 1:smoother.iterations
        # Compute residual
        op.apply(r, x)
        @turbo for i in eachindex(r)
            r[i] = b[i] - r[i]
        end
        
        # Update solution
        @turbo for i in eachindex(x)
            x[i] += smoother.diag_inv[i] * r[i]
        end
    end
end

# Setup matrix-free hierarchy
function setup_matrix_free_amg