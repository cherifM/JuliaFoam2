"""
GPU Acceleration Module for CFD.jl

CUDA and ROCm acceleration for turbulence calculations, field operations,
and iterative solvers with optimal memory management.
"""

module GPUAcceleration

# Conditional GPU package loading
const CUDA_AVAILABLE = try
    using CUDA
    true
catch
    @warn "CUDA not available, NVIDIA GPU acceleration disabled"
    false
end

const AMDGPU_AVAILABLE = try
    using AMDGPU
    true
catch
    @warn "AMDGPU not available, AMD GPU acceleration disabled"  
    false
end

const KERNEL_ABSTRACTIONS_AVAILABLE = try
    using KernelAbstractions, Adapt
    true
catch
    @warn "KernelAbstractions not available, using fallback implementations"
    false
end

# Standard dependencies
using StaticArrays
using ..CFDCore: AbstractMesh, ScalarField, VectorField

# Include GPU kernels module
include("GPUKernels.jl")
using .GPUKernels

# Conditional timing support
const TIMER_AVAILABLE = try
    using TimerOutputs
    true
catch
    @warn "TimerOutputs not available, timing disabled"
    false
end

# Conditional GPU array support
if CUDA_AVAILABLE || AMDGPU_AVAILABLE
    try
        using GPUArrays
    catch
        @warn "GPUArrays not available, using fallback implementations"
    end
end

# Conditional benchmarking
const BENCHMARKING_AVAILABLE = try
    using BenchmarkTools
    true
catch
    @warn "BenchmarkTools not available, benchmarking disabled"
    false
end

export GPUField, GPUMesh, AbstractGPUBackend
export CUDABackend, ROCmBackend, adapt_to_gpu, adapt_to_cpu
export gpu_turbulent_viscosity!, gpu_wall_functions!, gpu_strain_rate!
export gpu_gradient!, gpu_divergence!, gpu_laplacian!
export gpu_sparse_matvec!, gpu_iterative_solve!
export benchmark_gpu_operations, optimize_gpu_memory

# ============================================================================
# GPU BACKEND ABSTRACTION
# ============================================================================

"""
    AbstractGPUBackend

Abstract type for GPU backend implementations (CUDA, ROCm, etc.).
"""
abstract type AbstractGPUBackend end

"""
    CUDABackend <: AbstractGPUBackend

NVIDIA CUDA backend for GPU acceleration.
"""
struct CUDABackend <: AbstractGPUBackend
    device_id::Int
    stream::CuStream
    memory_pool::Union{Nothing, CUDA.MemoryPool}
    
    function CUDABackend(device_id::Int = 0)
        CUDA.device!(device_id)
        stream = CuStream()
        memory_pool = CUDA.default_memory_pool()
        new(device_id, stream, memory_pool)
    end
end

"""
    ROCmBackend <: AbstractGPUBackend

AMD ROCm backend for GPU acceleration.
"""
struct ROCmBackend <: AbstractGPUBackend
    device_id::Int
    
    function ROCmBackend(device_id::Int = 0)
        AMDGPU.device!(device_id)
        new(device_id)
    end
end

# ============================================================================
# GPU FIELD DATA STRUCTURES
# ============================================================================

"""
    GPUField{T, N, Backend, Array}

GPU-accelerated field with automatic memory management and backend abstraction.
"""
struct GPUField{T, N, Backend <: AbstractGPUBackend, Array <: AbstractGPUArray{T, N}}
    data::Array
    mesh_info::NamedTuple
    backend::Backend
    
    function GPUField{T, N}(data::AbstractArray{T, N}, mesh_info::NamedTuple, 
                           backend::Backend) where {T, N, Backend <: AbstractGPUBackend}
        gpu_data = adapt_to_gpu(data, backend)
        new{T, N, Backend, typeof(gpu_data)}(gpu_data, mesh_info, backend)
    end
end

"""
    GPUMesh{Backend}

GPU-optimized mesh data structure for accelerated computations.
"""
struct GPUMesh{Backend <: AbstractGPUBackend}
    # Geometry data on GPU
    cell_centers::AbstractGPUMatrix{Float32}     # Use Float32 for GPU efficiency
    cell_volumes::AbstractGPUVector{Float32}
    face_centers::AbstractGPUMatrix{Float32}
    face_areas::AbstractGPUVector{Float32}
    face_normals::AbstractGPUMatrix{Float32}
    
    # Connectivity data
    face_owners::AbstractGPUVector{Int32}
    face_neighbors::AbstractGPUVector{Int32}
    
    # Boundary information
    boundary_face_ranges::Dict{String, UnitRange{Int}}
    wall_face_indices::AbstractGPUVector{Int32}
    wall_distances::AbstractGPUVector{Float32}
    
    # Size information
    ncells::Int
    nfaces::Int
    nfaces_internal::Int
    
    backend::Backend
end

# ============================================================================
# GPU MEMORY MANAGEMENT
# ============================================================================

"""
    adapt_to_gpu(data, backend::CUDABackend)

Transfer data to GPU memory with optimal layout.
"""
function adapt_to_gpu(data::AbstractArray{T}, backend::CUDABackend) where T
    CUDA.device!(backend.device_id)
    
    # Convert to Float32 for better GPU performance if needed
    if T == Float64
        data_f32 = Float32.(data)
        return CuArray(data_f32)
    else
        return CuArray(data)
    end
end

function adapt_to_gpu(data::AbstractArray{T}, backend::ROCmBackend) where T
    AMDGPU.device!(backend.device_id)
    
    if T == Float64
        data_f32 = Float32.(data)
        return ROCArray(data_f32)
    else
        return ROCArray(data)
    end
end

"""
    adapt_to_cpu(gpu_data)

Transfer data back to CPU memory.
"""
function adapt_to_cpu(gpu_data::CuArray)
    return Array(gpu_data)
end

function adapt_to_cpu(gpu_data::ROCArray)
    return Array(gpu_data)
end

# ============================================================================
# GPU TURBULENCE KERNELS
# ============================================================================

"""
    gpu_turbulent_viscosity_kernel!(νt, k, ε, Cμ)

GPU kernel for turbulent viscosity calculation: νt = Cμ * k² / ε.
"""
@kernel function gpu_turbulent_viscosity_kernel!(νt, k, ε, Cμ)
    i = @index(Global, Linear)
    
    if i <= length(νt)
        # Ensure positive values and avoid division by zero
        k_pos = max(k[i], 1f-15)
        ε_pos = max(ε[i], 1f-15)
        
        @inbounds νt[i] = Cμ * k_pos * k_pos / ε_pos
    end
end

"""
    gpu_turbulent_viscosity!(νt, k, ε, backend, Cμ=0.09f0)

Launch turbulent viscosity calculation on GPU.
"""
function gpu_turbulent_viscosity!(νt::AbstractGPUArray, k::AbstractGPUArray, 
                                 ε::AbstractGPUArray, backend::AbstractGPUBackend,
                                 Cμ::Float32 = 0.09f0)
    
    kernel! = gpu_turbulent_viscosity_kernel!(get_gpu_backend(backend))
    kernel!(νt, k, ε, Cμ, ndrange=length(νt))
    synchronize_gpu(backend)
    
    return νt
end

"""
    gpu_strain_rate_kernel!(strain_mag, dudx, dudy, dudz, dvdx, dvdy, dvdz, dwdx, dwdy, dwdz)

GPU kernel for strain rate magnitude calculation.
"""
@kernel function gpu_strain_rate_kernel!(strain_mag, dudx, dudy, dudz, 
                                       dvdx, dvdy, dvdz, dwdx, dwdy, dwdz)
    i = @index(Global, Linear)
    
    if i <= length(strain_mag)
        # Strain rate tensor components: Sᵢⱼ = 0.5 * (∂uᵢ/∂xⱼ + ∂uⱼ/∂xᵢ)
        @inbounds begin
            S11 = dudx[i]
            S22 = dvdy[i]
            S33 = dwdz[i]
            S12 = 0.5f0 * (dudy[i] + dvdx[i])
            S13 = 0.5f0 * (dudz[i] + dwdx[i])
            S23 = 0.5f0 * (dvdz[i] + dwdy[i])
            
            # Magnitude: |S| = √(2 Sᵢⱼ Sᵢⱼ)
            S_mag_sq = 2.0f0 * (S11*S11 + S22*S22 + S33*S33 + 
                               2.0f0*(S12*S12 + S13*S13 + S23*S23))
            strain_mag[i] = sqrt(S_mag_sq)
        end
    end
end

"""
    gpu_wall_function_kernel!(y_plus, u_plus, wall_cells, U, ν, distances)

GPU kernel for wall function calculations with iterative y+ solution.
"""
@kernel function gpu_wall_function_kernel!(y_plus, u_plus, wall_cells, U, ν, distances)
    i = @index(Global, Linear)
    
    if i <= length(wall_cells)
        cell_idx = wall_cells[i]
        
        # Calculate velocity magnitude
        @inbounds begin
            U_mag = sqrt(U[1, cell_idx]^2 + U[2, cell_idx]^2 + U[3, cell_idx]^2)
            
            # Initial estimate of friction velocity
            u_tau = sqrt(0.09f0^0.25f0 * 0.5f0 * U_mag^2)
            
            # Newton-Raphson iteration for y+ (limited for GPU efficiency)
            for iter in 1:8
                y_plus_est = distances[i] * u_tau / ν
                
                # Wall function: u+ = y+ (viscous) or u+ = (1/κ)ln(E*y+) (log-law)
                u_plus_theory = if y_plus_est > 11.05f0
                    (1.0f0 / 0.41f0) * log(9.8f0 * y_plus_est)  # Log law
                else
                    y_plus_est  # Viscous sublayer
                end
                
                u_plus_actual = U_mag / u_tau
                residual = u_plus_actual - u_plus_theory
                
                # Check convergence
                if abs(residual) < 1f-6
                    break
                end
                
                # Newton-Raphson update with damping for stability
                if y_plus_est > 11.05f0
                    du_plus_du_tau = -(U_mag / u_tau^2) - (distances[i] / (0.41f0 * ν))
                else
                    du_plus_du_tau = -(U_mag / u_tau^2) + (distances[i] / ν)
                end
                
                # Damped update for GPU stability
                u_tau_new = u_tau - 0.5f0 * residual / du_plus_du_tau
                u_tau = max(u_tau_new, 1f-10)
            end
            
            # Final results
            y_plus[i] = distances[i] * u_tau / ν
            u_plus[i] = U_mag / u_tau
        end
    end
end

"""
    gpu_wall_functions!(y_plus, u_plus, wall_cells, U, ν, distances, backend)

Launch wall function calculations on GPU.
"""
function gpu_wall_functions!(y_plus::AbstractGPUArray, u_plus::AbstractGPUArray,
                            wall_cells::AbstractGPUArray, U::AbstractGPUArray,
                            ν::Float32, distances::AbstractGPUArray,
                            backend::AbstractGPUBackend)
    
    kernel! = gpu_wall_function_kernel!(get_gpu_backend(backend))
    kernel!(y_plus, u_plus, wall_cells, U, ν, distances, ndrange=length(wall_cells))
    synchronize_gpu(backend)
    
    return y_plus, u_plus
end

# ============================================================================
# GPU CFD OPERATORS
# ============================================================================

"""
    gpu_gradient_kernel!(grad_φ, φ, face_owners, face_neighbors, face_areas, 
                        face_normals, cell_volumes, nfaces_internal)

GPU kernel for gradient calculation using Green-Gauss theorem.
"""
@kernel function gpu_gradient_kernel!(grad_φ, φ, face_owners, face_neighbors,
                                    face_areas, face_normals, cell_volumes,
                                    nfaces_internal)
    f = @index(Global, Linear)
    
    if f <= nfaces_internal
        @inbounds begin
            owner = face_owners[f]
            neighbor = face_neighbors[f]
            
            # Face value interpolation
            φ_face = 0.5f0 * (φ[owner] + φ[neighbor])
            
            # Area-weighted normal vector
            area_nx = face_areas[f] * face_normals[1, f]
            area_ny = face_areas[f] * face_normals[2, f] 
            area_nz = face_areas[f] * face_normals[3, f]
            
            # Contribution to gradient using atomic operations to avoid race conditions
            CUDA.@atomic grad_φ[1, owner] += φ_face * area_nx / cell_volumes[owner]
            CUDA.@atomic grad_φ[2, owner] += φ_face * area_ny / cell_volumes[owner]
            CUDA.@atomic grad_φ[3, owner] += φ_face * area_nz / cell_volumes[owner]
            
            CUDA.@atomic grad_φ[1, neighbor] -= φ_face * area_nx / cell_volumes[neighbor]
            CUDA.@atomic grad_φ[2, neighbor] -= φ_face * area_ny / cell_volumes[neighbor]
            CUDA.@atomic grad_φ[3, neighbor] -= φ_face * area_nz / cell_volumes[neighbor]
        end
    end
end

"""
    gpu_gradient!(grad_φ, φ, mesh, backend)

Launch gradient calculation on GPU.
"""
function gpu_gradient!(grad_φ::AbstractGPUArray, φ::AbstractGPUArray,
                      mesh::GPUMesh, backend::AbstractGPUBackend)
    
    # Clear gradient array
    fill!(grad_φ, 0.0f0)
    
    kernel! = gpu_gradient_kernel!(get_gpu_backend(backend))
    kernel!(grad_φ, φ, mesh.face_owners, mesh.face_neighbors,
            mesh.face_areas, mesh.face_normals, mesh.cell_volumes,
            mesh.nfaces_internal, ndrange=mesh.nfaces_internal)
    synchronize_gpu(backend)
    
    return grad_φ
end

"""
    gpu_divergence_kernel!(div_U, U, face_owners, face_neighbors, face_areas,
                          face_normals, cell_volumes, nfaces_internal)

GPU kernel for divergence calculation.
"""
@kernel function gpu_divergence_kernel!(div_U, U, face_owners, face_neighbors,
                                      face_areas, face_normals, cell_volumes,
                                      nfaces_internal)
    f = @index(Global, Linear)
    
    if f <= nfaces_internal
        @inbounds begin
            owner = face_owners[f]
            neighbor = face_neighbors[f]
            
            # Face velocity interpolation
            U_face_x = 0.5f0 * (U[1, owner] + U[1, neighbor])
            U_face_y = 0.5f0 * (U[2, owner] + U[2, neighbor])
            U_face_z = 0.5f0 * (U[3, owner] + U[3, neighbor])
            
            # Face normal flux
            flux = (U_face_x * face_normals[1, f] + 
                   U_face_y * face_normals[2, f] + 
                   U_face_z * face_normals[3, f]) * face_areas[f]
            
            # Contribution to divergence
            CUDA.@atomic div_U[owner] += flux / cell_volumes[owner]
            CUDA.@atomic div_U[neighbor] -= flux / cell_volumes[neighbor]
        end
    end
end

"""
    gpu_sparse_matvec_kernel!(y, row_ptr, col_indices, values, x, α, β)

GPU kernel for sparse matrix-vector multiplication in CSR format.
"""
@kernel function gpu_sparse_matvec_kernel!(y, row_ptr, col_indices, values, x, α, β)
    row = @index(Global, Linear)
    
    if row <= length(y)
        @inbounds begin
            # Initialize result
            result = zero(eltype(y))
            
            # Process non-zeros in this row
            for idx in row_ptr[row]:(row_ptr[row + 1] - 1)
                col = col_indices[idx]
                result += values[idx] * x[col]
            end
            
            # Apply scaling: y = α*A*x + β*y
            y[row] = α * result + β * y[row]
        end
    end
end

"""
    gpu_sparse_matvec!(y, A_csr, x, backend, α=1.0f0, β=0.0f0)

Launch sparse matrix-vector multiplication on GPU.
"""
function gpu_sparse_matvec!(y::AbstractGPUArray, A_csr::NamedTuple,
                           x::AbstractGPUArray, backend::AbstractGPUBackend,
                           α::Float32 = 1.0f0, β::Float32 = 0.0f0)
    
    kernel! = gpu_sparse_matvec_kernel!(get_gpu_backend(backend))
    kernel!(y, A_csr.row_ptr, A_csr.col_indices, A_csr.values, x, α, β,
            ndrange=length(y))
    synchronize_gpu(backend)
    
    return y
end

# ============================================================================
# GPU ITERATIVE SOLVERS
# ============================================================================

"""
    gpu_dot_kernel!(result, x, y)

GPU kernel for dot product with reduction.
"""
@kernel function gpu_dot_kernel!(result, x, y)
    i = @index(Global, Linear)
    
    if i <= length(x)
        @inbounds CUDA.@atomic result[1] += x[i] * y[i]
    end
end

"""
    gpu_iterative_solve!(x, A_csr, b, backend; max_iter=1000, tol=1e-6f0)

GPU-accelerated BiCGStab solver for linear systems.
"""
function gpu_iterative_solve!(x::AbstractGPUArray{T}, A_csr::NamedTuple,
                             b::AbstractGPUArray{T}, backend::AbstractGPUBackend;
                             max_iter::Int = 1000, tol::Float32 = 1e-6f0) where T
    
    n = length(x)
    
    # Allocate working vectors on GPU
    r = similar(x)       # Residual
    r_hat = similar(x)   # Shadow residual
    v = similar(x)       # Search direction
    p = similar(x)       # Conjugate direction
    s = similar(x)       # Intermediate vector
    t = similar(x)       # Temporary vector
    
    # GPU-allocated scalars for reductions
    rho = CuArray([zero(T)])
    rho_old = CuArray([one(T)])
    alpha = CuArray([one(T)])
    omega = CuArray([one(T)])
    beta = CuArray([zero(T)])
    
    # Initial residual: r = b - A*x
    gpu_sparse_matvec!(r, A_csr, x, backend, -one(T), zero(T))
    r .+= b
    r_hat .= r
    
    # Initial norm for convergence check
    bnorm = sqrt(gpu_dot_product(b, b, backend))
    if bnorm == 0
        bnorm = one(T)
    end
    
    fill!(v, zero(T))
    fill!(p, zero(T))
    
    # BiCGStab iteration
    for iter in 1:max_iter
        # rho = r_hat^T * r
        rho[1] = gpu_dot_product(r_hat, r, backend)
        
        if abs(rho[1]) < eps(T)
            return (converged = false, iterations = iter, error = "rho breakdown")
        end
        
        if iter == 1
            p .= r
        else
            beta[1] = (rho[1] / rho_old[1]) * (alpha[1] / omega[1])
            # p = r + beta*(p - omega*v)
            @. p = r + beta[1] * (p - omega[1] * v)
        end
        
        # v = A*p
        gpu_sparse_matvec!(v, A_csr, p, backend)
        
        # alpha = rho / (r_hat^T * v)
        r_hat_dot_v = gpu_dot_product(r_hat, v, backend)
        if abs(r_hat_dot_v) < eps(T)
            return (converged = false, iterations = iter, error = "r_hat*v breakdown")
        end
        
        alpha[1] = rho[1] / r_hat_dot_v
        
        # s = r - alpha*v
        @. s = r - alpha[1] * v
        
        # Check convergence on s
        s_norm = sqrt(gpu_dot_product(s, s, backend))
        if s_norm / bnorm < tol
            @. x = x + alpha[1] * p
            return (converged = true, iterations = iter, residual = s_norm / bnorm)
        end
        
        # t = A*s
        gpu_sparse_matvec!(t, A_csr, s, backend)
        
        # omega = (t^T * s) / (t^T * t)
        t_dot_s = gpu_dot_product(t, s, backend)
        t_dot_t = gpu_dot_product(t, t, backend)
        
        if abs(t_dot_t) < eps(T)
            return (converged = false, iterations = iter, error = "t*t breakdown")
        end
        
        omega[1] = t_dot_s / t_dot_t
        
        # x = x + alpha*p + omega*s
        @. x = x + alpha[1] * p + omega[1] * s
        
        # r = s - omega*t
        @. r = s - omega[1] * t
        
        # Check convergence
        residual_norm = sqrt(gpu_dot_product(r, r, backend))
        if residual_norm / bnorm < tol
            return (converged = true, iterations = iter, residual = residual_norm / bnorm)
        end
        
        if abs(omega[1]) < eps(T)
            return (converged = false, iterations = iter, error = "omega breakdown")
        end
        
        rho_old[1] = rho[1]
    end
    
    residual_norm = sqrt(gpu_dot_product(r, r, backend))
    return (converged = false, iterations = max_iter, 
           residual = residual_norm / bnorm, error = "max iterations")
end

"""
    gpu_dot_product(x, y, backend)

GPU-accelerated dot product with efficient reduction.
"""
function gpu_dot_product(x::AbstractGPUArray{T}, y::AbstractGPUArray{T}, 
                        backend::AbstractGPUBackend) where T
    
    if backend isa CUDABackend
        return CUDA.dot(x, y)
    elseif backend isa ROCmBackend
        return sum(x .* y)  # ROCm might not have optimized dot
    else
        error("Unsupported GPU backend")
    end
end

# ============================================================================
# UTILITY FUNCTIONS
# ============================================================================

"""
    get_gpu_backend(backend)

Get the appropriate KernelAbstractions backend.
"""
function get_gpu_backend(backend::CUDABackend)
    return CUDADevice()
end

function get_gpu_backend(backend::ROCmBackend)
    return ROCDevice()
end

"""
    synchronize_gpu(backend)

Synchronize GPU operations.
"""
function synchronize_gpu(backend::CUDABackend)
    CUDA.synchronize(backend.stream)
end

function synchronize_gpu(backend::ROCmBackend)
    AMDGPU.synchronize()
end

"""
    optimize_gpu_memory(backend)

Optimize GPU memory usage and garbage collection.
"""
function optimize_gpu_memory(backend::CUDABackend)
    CUDA.reclaim()  # Reclaim unused memory
    if backend.memory_pool !== nothing
        CUDA.trim(backend.memory_pool)
    end
end

function optimize_gpu_memory(backend::ROCmBackend)
    AMDGPU.HIP.hipDeviceSynchronize()
    # ROCm-specific memory optimization would go here
end

"""
    benchmark_gpu_operations(backend, problem_sizes)

Benchmark GPU operations against CPU implementations.
"""
function benchmark_gpu_operations(backend::AbstractGPUBackend, 
                                 problem_sizes::Vector{Int} = [1000, 10000, 100000])
    
    println("Benchmarking GPU operations with $(typeof(backend))")
    println("=" * 60)
    
    for size in problem_sizes
        println("\nProblem size: $size")
        
        # Generate test data
        k_cpu = abs.(randn(Float32, size))
        ε_cpu = abs.(randn(Float32, size)) .+ 1f-6
        νt_cpu = zeros(Float32, size)
        
        # Transfer to GPU
        k_gpu = adapt_to_gpu(k_cpu, backend)
        ε_gpu = adapt_to_gpu(ε_cpu, backend)
        νt_gpu = adapt_to_gpu(νt_cpu, backend)
        
        # Benchmark CPU version
        print("  CPU Turbulent Viscosity: ")
        cpu_time = @belapsed begin
            for i in eachindex($νt_cpu)
                $νt_cpu[i] = 0.09f0 * $k_cpu[i]^2 / $ε_cpu[i]
            end
        end
        println("$(cpu_time * 1000) ms")
        
        # Benchmark GPU version
        print("  GPU Turbulent Viscosity: ")
        gpu_time = @belapsed begin
            gpu_turbulent_viscosity!($νt_gpu, $k_gpu, $ε_gpu, $backend)
            synchronize_gpu($backend)
        end
        println("$(gpu_time * 1000) ms")
        
        speedup = cpu_time / gpu_time
        println("  Speedup: $(round(speedup, digits=2))x")
        
        # Verify correctness
        νt_result = adapt_to_cpu(νt_gpu)
        max_error = maximum(abs.(νt_result .- νt_cpu))
        println("  Max Error: $(max_error)")
    end
    
    return nothing
end

end # module GPUAcceleration