"""
Parallel Linear Algebra Module for CFD.jl

High-performance parallel sparse matrix operations, iterative solvers,
and distributed memory management for large-scale CFD simulations.
"""

module ParallelLinearAlgebra

using LinearAlgebra, SparseArrays

# Conditional timing support
const TIMER_AVAILABLE = try
    using TimerOutputs
    true
catch
    @warn "TimerOutputs not available, timing disabled"
    false
end

# Conditional MPI loading
const MPI_AVAILABLE = try
    using MPI
    true
catch
    @warn "MPI not available, parallel linear algebra disabled"
    false
end

# Fallback types when MPI is not available
if !MPI_AVAILABLE
    struct FallbackComm end
    struct FallbackRequest end
    
    # Create a minimal MPI interface
    module MPI
        using ..ParallelLinearAlgebra: FallbackComm, FallbackRequest
        const Comm = FallbackComm
        const Request = FallbackRequest
        const COMM_WORLD = FallbackComm()
    end
end

# Conditional optimization packages
const PREALLOCATION_AVAILABLE = try
    using PreallocationTools
    true
catch
    @warn "PreallocationTools not available, using standard allocation"
    false
end

const ARRAY_INTERFACE_AVAILABLE = try
    using ArrayInterface
    true
catch
    @warn "ArrayInterface not available, using standard array operations"
    false
end

export AbstractParallelMatrix, DistributedSparseMatrix
export AbstractParallelSolver, ParallelBiCGStab, ParallelGMRES, ParallelAMG
export parallel_solve!, setup_parallel_solver
export distribute_matrix, gather_vector, scatter_vector
export parallel_matvec!, parallel_dot, parallel_norm

# ============================================================================
# ABSTRACT TYPES AND INTERFACES
# ============================================================================

"""
    AbstractParallelMatrix{T}

Abstract type for parallel/distributed matrix implementations.
"""
abstract type AbstractParallelMatrix{T} <: AbstractMatrix{T} end

"""
    AbstractParallelSolver

Abstract type for parallel iterative solvers.
"""
abstract type AbstractParallelSolver end

# ============================================================================
# DISTRIBUTED SPARSE MATRIX
# ============================================================================

"""
    DistributedSparseMatrix{T}

Distributed sparse matrix with row-based partitioning across MPI processes.
Each process owns a contiguous block of rows and corresponding matrix entries.
"""
struct DistributedSparseMatrix{T} <: AbstractParallelMatrix{T}
    local_matrix::SparseMatrixCSC{T, Int}  # Local block of the matrix
    row_partition::Vector{Int}              # Row ranges for each process
    col_partition::Vector{Int}              # Column ranges for each process
    ghost_cols::Vector{Int}                 # Non-local columns needed
    comm::MPI.Comm                         # MPI communicator
    rank::Int                              # Process rank
    size::Int                              # Number of processes
    global_size::Tuple{Int, Int}           # Global matrix dimensions
    
    function DistributedSparseMatrix{T}(local_matrix::SparseMatrixCSC{T, Int},
                                       row_partition::Vector{Int},
                                       col_partition::Vector{Int},
                                       comm::MPI.Comm = MPI.COMM_WORLD) where T
        
        rank = MPI.Comm_rank(comm)
        size = MPI.Comm_size(comm)
        
        # Determine ghost columns (non-local columns referenced by local rows)
        ghost_cols = find_ghost_columns(local_matrix, col_partition, rank)
        
        # Calculate global matrix size
        global_rows = row_partition[end]
        global_cols = col_partition[end]
        global_size = (global_rows, global_cols)
        
        new{T}(local_matrix, row_partition, col_partition, ghost_cols,
               comm, rank, size, global_size)
    end
end

"""
    find_ghost_columns(local_matrix, col_partition, rank)

Identify columns that are referenced locally but owned by other processes.
"""
function find_ghost_columns(local_matrix::SparseMatrixCSC, col_partition::Vector{Int}, rank::Int)
    # Local column range for this process
    local_col_start = rank > 0 ? col_partition[rank] + 1 : 1
    local_col_end = col_partition[rank + 1]
    
    # Find all column indices in local matrix
    all_cols = Set{Int}()
    rows = rowvals(local_matrix)
    
    for col in 1:size(local_matrix, 2)
        for idx in nzrange(local_matrix, col)
            push!(all_cols, col)
        end
    end
    
    # Ghost columns are those outside local range
    ghost_cols = Int[]
    for col in all_cols
        if col < local_col_start || col > local_col_end
            push!(ghost_cols, col)
        end
    end
    
    return sort(ghost_cols)
end

# Matrix interface implementation
Base.size(A::DistributedSparseMatrix) = A.global_size
Base.eltype(A::DistributedSparseMatrix{T}) where T = T

# ============================================================================
# MATRIX DISTRIBUTION UTILITIES
# ============================================================================

"""
    distribute_matrix(A_global, comm=MPI.COMM_WORLD)

Distribute a global sparse matrix across MPI processes using row-based partitioning.
"""
function distribute_matrix(A_global::SparseMatrixCSC{T}, comm::MPI.Comm = MPI.COMM_WORLD) where T
    rank = MPI.Comm_rank(comm)
    comm_size = MPI.Comm_size(comm)
    
    m, n = size(A_global)
    
    # Create row and column partitions
    row_partition = partition_range(m, comm_size)
    col_partition = partition_range(n, comm_size)  # Assuming square-ish distribution
    
    # Extract local rows for this process
    local_row_start = rank > 0 ? row_partition[rank] + 1 : 1
    local_row_end = row_partition[rank + 1]
    local_rows = local_row_start:local_row_end
    
    # Extract local block of the matrix
    local_matrix = A_global[local_rows, :]
    
    return DistributedSparseMatrix{T}(local_matrix, row_partition, col_partition, comm)
end

"""
    partition_range(n, nparts)

Create a balanced partition of range 1:n into nparts pieces.
Returns cumulative partition sizes: [0, part1_end, part2_end, ..., n]
"""
function partition_range(n::Int, nparts::Int)
    partition = zeros(Int, nparts + 1)
    base_size = div(n, nparts)
    remainder = n % nparts
    
    for i in 1:nparts
        extra = i <= remainder ? 1 : 0
        partition[i + 1] = partition[i] + base_size + extra
    end
    
    return partition
end

# ============================================================================
# PARALLEL VECTOR OPERATIONS
# ============================================================================

"""
    parallel_matvec!(y, A, x, α=1.0, β=0.0)

Parallel matrix-vector multiplication: y = α*A*x + β*y
Handles communication for ghost values automatically.
"""
function parallel_matvec!(y::AbstractVector{T}, A::DistributedSparseMatrix{T}, 
                         x::AbstractVector{T}, α::T = one(T), β::T = zero(T)) where T
    
    # Initialize output vector
    if β == zero(T)
        fill!(y, zero(T))
    elseif β != one(T)
        rmul!(y, β)
    end
    
    # Communicate ghost values if needed
    x_with_ghosts = exchange_ghost_values(x, A)
    
    # Local matrix-vector multiplication
    local_rows = get_local_row_range(A)
    y_local = view(y, local_rows)
    
    mul!(y_local, A.local_matrix, x_with_ghosts, α, one(T))
    
    return y
end

"""
    exchange_ghost_values(x, A)

Exchange ghost values needed for local matrix-vector multiplication.
"""
function exchange_ghost_values(x::AbstractVector{T}, A::DistributedSparseMatrix{T}) where T
    if isempty(A.ghost_cols)
        return x  # No ghost values needed
    end
    
    # Create extended vector with space for ghost values
    local_size = length(x)
    ghost_size = length(A.ghost_cols)
    x_extended = zeros(T, local_size + ghost_size)
    
    # Copy local values
    x_extended[1:local_size] .= x
    
    # Communicate ghost values
    ghost_requests = Vector{MPI.Request}(undef, 2 * A.size)
    request_idx = 1
    
    # Send local values to processes that need them as ghosts
    for target_rank in 0:(A.size - 1)
        if target_rank != A.rank
            # Determine what values this rank needs from us
            send_indices = determine_send_indices(A, target_rank)
            if !isempty(send_indices)
                send_buffer = x[send_indices]
                ghost_requests[request_idx] = MPI.Isend(send_buffer, target_rank, 
                                                       target_rank, A.comm)
                request_idx += 1
            end
        end
    end
    
    # Receive ghost values from other processes
    for source_rank in 0:(A.size - 1)
        if source_rank != A.rank
            recv_indices = determine_recv_indices(A, source_rank)
            if !isempty(recv_indices)
                recv_buffer = Vector{T}(undef, length(recv_indices))
                ghost_requests[request_idx] = MPI.Irecv!(recv_buffer, source_rank,
                                                        A.rank, A.comm)
                request_idx += 1
                
                # Store where to put received values
                # (This is simplified - production code would handle mapping properly)
                x_extended[(local_size + 1):end] .= recv_buffer
            end
        end
    end
    
    # Wait for all communications to complete
    MPI.Waitall!(view(ghost_requests, 1:(request_idx - 1)))
    
    return x_extended
end

"""
    parallel_dot(x, y, comm=MPI.COMM_WORLD)

Parallel dot product with MPI reduction.
"""
function parallel_dot(x::AbstractVector{T}, y::AbstractVector{T}, 
                     comm::MPI.Comm = MPI.COMM_WORLD) where T
    local_dot = dot(x, y)
    return MPI.Allreduce(local_dot, MPI.SUM, comm)
end

"""
    parallel_norm(x, p=2, comm=MPI.COMM_WORLD)

Parallel vector norm with MPI reduction.
"""
function parallel_norm(x::AbstractVector{T}, p::Real = 2, 
                      comm::MPI.Comm = MPI.COMM_WORLD) where T
    if p == 2
        local_norm_sq = sum(abs2, x)
        global_norm_sq = MPI.Allreduce(local_norm_sq, MPI.SUM, comm)
        return sqrt(global_norm_sq)
    elseif p == 1
        local_norm = sum(abs, x)
        return MPI.Allreduce(local_norm, MPI.SUM, comm)
    elseif isinf(p)
        local_max = maximum(abs, x)
        return MPI.Allreduce(local_max, MPI.MAX, comm)
    else
        local_norm_p = sum(x -> abs(x)^p, x)
        global_norm_p = MPI.Allreduce(local_norm_p, MPI.SUM, comm)
        return global_norm_p^(1/p)
    end
end

# ============================================================================
# PARALLEL ITERATIVE SOLVERS
# ============================================================================

"""
    ParallelBiCGStab <: AbstractParallelSolver

Parallel Bi-Conjugate Gradient Stabilized solver for non-symmetric systems.
"""
struct ParallelBiCGStab <: AbstractParallelSolver
    max_iter::Int
    tol::Float64
    restart::Int
    comm::MPI.Comm
    
    ParallelBiCGStab(; max_iter=1000, tol=1e-6, restart=20, comm=MPI.COMM_WORLD) = 
        new(max_iter, tol, restart, comm)
end

"""
    ParallelGMRES <: AbstractParallelSolver

Parallel Generalized Minimal Residual solver.
"""
struct ParallelGMRES <: AbstractParallelSolver
    max_iter::Int
    tol::Float64
    restart::Int
    comm::MPI.Comm
    
    ParallelGMRES(; max_iter=1000, tol=1e-6, restart=30, comm=MPI.COMM_WORLD) = 
        new(max_iter, tol, restart, comm)
end

"""
    parallel_solve!(x, A, b, solver; x0=nothing, timer=TimerOutput())

Solve the linear system Ax = b using the specified parallel solver.
"""
function parallel_solve!(x::AbstractVector{T}, A::DistributedSparseMatrix{T}, 
                        b::AbstractVector{T}, solver::ParallelBiCGStab;
                        x0::Union{Nothing, AbstractVector{T}} = nothing,
                        timer::TimerOutput = TimerOutput()) where T
    
    @timeit timer "Parallel BiCGStab" begin
        
        # Initialize solution vector
        if x0 !== nothing
            x .= x0
        else
            fill!(x, zero(T))
        end
        
        # Allocate working vectors
        r = similar(b)      # Residual
        r_hat = similar(b)  # Shadow residual
        v = similar(b)      # Search direction
        p = similar(b)      # Conjugate direction
        s = similar(b)      # Intermediate vector
        t = similar(b)      # Temporary vector
        
        # Initial residual: r = b - A*x
        @timeit timer "Initial residual" begin
            parallel_matvec!(r, A, x, -one(T), zero(T))
            r .+= b
            r_hat .= r
        end
        
        # Check initial convergence
        bnorm = parallel_norm(b, 2, solver.comm)
        if bnorm == 0
            bnorm = 1.0
        end
        
        residual_norm = parallel_norm(r, 2, solver.comm)
        if residual_norm / bnorm < solver.tol
            return (converged = true, iterations = 0, residual = residual_norm / bnorm)
        end
        
        # BiCGStab iteration
        rho_old = one(T)
        alpha = one(T)
        omega = one(T)
        
        fill!(v, zero(T))
        fill!(p, zero(T))
        
        for iter in 1:solver.max_iter
            @timeit timer "BiCGStab iteration" begin
                
                # rho = r_hat^T * r
                rho = parallel_dot(r_hat, r, solver.comm)
                
                if abs(rho) < eps(T)
                    return (converged = false, iterations = iter, 
                           residual = residual_norm / bnorm,
                           error = "BiCGStab breakdown: rho = 0")
                end
                
                if iter == 1
                    p .= r
                else
                    beta = (rho / rho_old) * (alpha / omega)
                    # p = r + beta*(p - omega*v)
                    @. p = r + beta * (p - omega * v)
                end
                
                # v = A*p
                @timeit timer "Matrix-vector product" begin
                    parallel_matvec!(v, A, p)
                end
                
                # alpha = rho / (r_hat^T * v)
                r_hat_dot_v = parallel_dot(r_hat, v, solver.comm)
                if abs(r_hat_dot_v) < eps(T)
                    return (converged = false, iterations = iter,
                           residual = residual_norm / bnorm,
                           error = "BiCGStab breakdown: r_hat^T * v = 0")
                end
                
                alpha = rho / r_hat_dot_v
                
                # s = r - alpha*v
                @. s = r - alpha * v
                
                # Check convergence on s
                s_norm = parallel_norm(s, 2, solver.comm)
                if s_norm / bnorm < solver.tol
                    # x = x + alpha*p
                    @. x = x + alpha * p
                    return (converged = true, iterations = iter, 
                           residual = s_norm / bnorm)
                end
                
                # t = A*s
                @timeit timer "Matrix-vector product" begin
                    parallel_matvec!(t, A, s)
                end
                
                # omega = (t^T * s) / (t^T * t)
                t_dot_s = parallel_dot(t, s, solver.comm)
                t_dot_t = parallel_dot(t, t, solver.comm)
                
                if abs(t_dot_t) < eps(T)
                    return (converged = false, iterations = iter,
                           residual = residual_norm / bnorm,
                           error = "BiCGStab breakdown: t^T * t = 0")
                end
                
                omega = t_dot_s / t_dot_t
                
                # x = x + alpha*p + omega*s
                @. x = x + alpha * p + omega * s
                
                # r = s - omega*t
                @. r = s - omega * t
                
                # Check convergence
                residual_norm = parallel_norm(r, 2, solver.comm)
                if residual_norm / bnorm < solver.tol
                    return (converged = true, iterations = iter, 
                           residual = residual_norm / bnorm)
                end
                
                if abs(omega) < eps(T)
                    return (converged = false, iterations = iter,
                           residual = residual_norm / bnorm,
                           error = "BiCGStab breakdown: omega = 0")
                end
                
                rho_old = rho
            end
        end
        
        return (converged = false, iterations = solver.max_iter, 
               residual = residual_norm / bnorm,
               error = "Maximum iterations reached")
    end
end

# ============================================================================
# UTILITY FUNCTIONS
# ============================================================================

"""
    get_local_row_range(A::DistributedSparseMatrix)

Get the range of rows owned by the current process.
"""
function get_local_row_range(A::DistributedSparseMatrix)
    start_row = A.rank > 0 ? A.row_partition[A.rank] + 1 : 1
    end_row = A.row_partition[A.rank + 1]
    return start_row:end_row
end

"""
    gather_vector(x_local, A::DistributedSparseMatrix, root=0)

Gather distributed vector to root process.
"""
function gather_vector(x_local::AbstractVector{T}, A::DistributedSparseMatrix{T}, 
                      root::Int = 0) where T
    
    # Get sizes for gathering
    local_size = length(x_local)
    all_sizes = MPI.Allgather(local_size, A.comm)
    
    if MPI.Comm_rank(A.comm) == root
        # Root process collects all data
        x_global = Vector{T}(undef, sum(all_sizes))
        displs = cumsum([0; all_sizes[1:end-1]])
        
        MPI.Gatherv!(x_local, VBuffer(x_global, all_sizes, displs), root, A.comm)
        return x_global
    else
        # Non-root processes send data
        MPI.Gatherv!(x_local, nothing, root, A.comm)
        return nothing
    end
end

"""
    scatter_vector(x_global, A::DistributedSparseMatrix, root=0)

Scatter global vector from root to all processes.
"""
function scatter_vector(x_global::Union{AbstractVector{T}, Nothing}, 
                       A::DistributedSparseMatrix{T}, root::Int = 0) where T
    
    # Determine local size
    local_row_range = get_local_row_range(A)
    local_size = length(local_row_range)
    x_local = Vector{T}(undef, local_size)
    
    if MPI.Comm_rank(A.comm) == root && x_global !== nothing
        # Calculate sizes and displacements
        all_sizes = [length(get_local_row_range_for_rank(A, r)) for r in 0:(A.size-1)]
        displs = cumsum([0; all_sizes[1:end-1]])
        
        MPI.Scatterv!(VBuffer(x_global, all_sizes, displs), x_local, root, A.comm)
    else
        MPI.Scatterv!(nothing, x_local, root, A.comm)
    end
    
    return x_local
end

# Helper functions for communication patterns
function determine_send_indices(A::DistributedSparseMatrix, target_rank::Int)
    # Simplified implementation - production code would maintain proper index mapping
    return Int[]
end

function determine_recv_indices(A::DistributedSparseMatrix, source_rank::Int)
    # Simplified implementation - production code would maintain proper index mapping
    return Int[]
end

function get_local_row_range_for_rank(A::DistributedSparseMatrix, rank::Int)
    start_row = rank > 0 ? A.row_partition[rank] + 1 : 1
    end_row = A.row_partition[rank + 1]
    return start_row:end_row
end

end # module ParallelLinearAlgebra