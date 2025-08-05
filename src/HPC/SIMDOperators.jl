"""
SIMD Vectorization Module for CFD.jl

High-performance vectorized implementations of CFD operators using
AVX-512, cache optimization, and loop vectorization techniques.
"""

module SIMDOperators

# Conditional SIMD package loading
const LOOP_VECTORIZATION_AVAILABLE = try
    using LoopVectorization
    true
catch
    @warn "LoopVectorization not available, using standard loops"
    false
end

const SIMD_AVAILABLE = try
    using SIMD
    true
catch
    @warn "SIMD not available, using scalar operations"
    false
end

# Standard dependencies
using StaticArrays, LinearAlgebra, SparseArrays
using ..CFDCore: AbstractMesh, ScalarField, VectorField, Face, Cell

# Conditional timing support
const TIMER_AVAILABLE = try
    using TimerOutputs
    true
catch
    @warn "TimerOutputs not available, timing disabled"
    false
end

# Conditional benchmarking
const BENCHMARKING_AVAILABLE = try
    using BenchmarkTools
    true
catch
    @warn "BenchmarkTools not available, benchmarking disabled"
    false
end

# Define dummy @btime macro when BenchmarkTools is not available
if !BENCHMARKING_AVAILABLE
    macro btime(expr)
        # Remove any $ interpolation from the expression
        cleaned_expr = Meta.isexpr(expr, :$) ? expr.args[1] : expr
        return quote
            $(esc(cleaned_expr))
            println("Benchmarking disabled - install BenchmarkTools.jl")
        end
    end
end

export simd_gradient!, simd_divergence!, simd_laplacian!
export simd_turbulent_viscosity!, simd_strain_rate_magnitude!
export simd_sparse_matvec!, simd_axpy!, simd_dot, simd_norm
export VectorizedField, SIMDMesh
export @simd_kernel, optimize_memory_layout

# ============================================================================
# VECTORIZED DATA STRUCTURES
# ============================================================================

"""
    VectorizedField{T, N}

Memory-optimized field storage for SIMD operations.
Uses Structure-of-Arrays layout for better vectorization.
"""
struct VectorizedField{T, N} <: AbstractArray{T, N}
    data::Array{T, N}
    mesh_info::NamedTuple
    
    function VectorizedField{T, N}(data::Array{T, N}, mesh_info) where {T, N}
        # Ensure data is aligned for SIMD operations
        aligned_data = similar(data)
        aligned_data .= data
        new{T, N}(aligned_data, mesh_info)
    end
end

"""
    SIMDMesh

Optimized mesh data structure for vectorized operations.
Stores connectivity and geometry data in cache-friendly format.
"""
struct SIMDMesh
    # Geometry data (Structure of Arrays)
    cell_centers::Matrix{Float64}        # 3 × ncells
    cell_volumes::Vector{Float64}        # ncells (aligned)
    face_centers::Matrix{Float64}        # 3 × nfaces  
    face_areas::Vector{Float64}          # nfaces (aligned)
    face_normals::Matrix{Float64}        # 3 × nfaces
    
    # Connectivity (optimized for cache access)
    face_owners::Vector{Int32}           # nfaces (32-bit for cache efficiency)
    face_neighbors::Vector{Int32}        # nfaces
    cell_faces::Vector{Vector{Int32}}    # Variable length per cell
    
    # Boundary information
    boundary_faces::Dict{String, Vector{Int32}}
    
    # Size information
    ncells::Int
    nfaces::Int
    nfaces_internal::Int
    
    function SIMDMesh(mesh::AbstractMesh)
        # Convert standard mesh to SIMD-optimized format
        ncells = length(mesh.cells)
        nfaces = length(mesh.faces)
        
        # Allocate aligned arrays
        cell_centers = Matrix{Float64}(undef, 3, ncells)
        cell_volumes = Vector{Float64}(undef, ncells)
        face_centers = Matrix{Float64}(undef, 3, nfaces)
        face_areas = Vector{Float64}(undef, nfaces)
        face_normals = Matrix{Float64}(undef, 3, nfaces)
        face_owners = Vector{Int32}(undef, nfaces)
        face_neighbors = Vector{Int32}(undef, nfaces)
        
        # Copy geometry data in vectorized manner
        @inbounds @simd for i in 1:ncells
            cell = mesh.cells[i]
            cell_centers[1, i] = cell.center[1]
            cell_centers[2, i] = cell.center[2] 
            cell_centers[3, i] = cell.center[3]
            cell_volumes[i] = cell.volume
        end
        
        @inbounds @simd for i in 1:nfaces
            face = mesh.faces[i]
            face_centers[1, i] = face.center[1]
            face_centers[2, i] = face.center[2]
            face_centers[3, i] = face.center[3]
            face_areas[i] = face.area
            face_normals[1, i] = face.normal[1]
            face_normals[2, i] = face.normal[2]
            face_normals[3, i] = face.normal[3]
            face_owners[i] = Int32(face.owner)
            face_neighbors[i] = face.boundary ? Int32(-1) : Int32(face.neighbor)
        end
        
        # Build cell-face connectivity
        cell_faces = [Int32[] for _ in 1:ncells]
        for (face_idx, face) in enumerate(mesh.faces)
            push!(cell_faces[face.owner], Int32(face_idx))
            if !face.boundary
                push!(cell_faces[face.neighbor], Int32(face_idx))
            end
        end
        
        # Convert boundary information
        boundary_faces = Dict{String, Vector{Int32}}()
        for (patch_name, face_indices) in mesh.boundaries
            boundary_faces[patch_name] = Int32.(face_indices)
        end
        
        # Count internal faces
        nfaces_internal = count(f -> !f.boundary, mesh.faces)
        
        new(cell_centers, cell_volumes, face_centers, face_areas, face_normals,
            face_owners, face_neighbors, cell_faces, boundary_faces, 
            ncells, nfaces, nfaces_internal)
    end
end

# ============================================================================
# SIMD GRADIENT OPERATIONS
# ============================================================================

"""
    simd_gradient!(grad_φ, φ, mesh, scheme=:Gauss)

Vectorized gradient calculation using Green-Gauss theorem with SIMD optimization.
"""
function simd_gradient!(grad_φ::Matrix{Float64}, φ::Vector{Float64}, 
                       mesh::SIMDMesh, scheme::Symbol = :Gauss)
    
    # Clear gradient array
    fill!(grad_φ, 0.0)
    
    if scheme == :Gauss
        simd_gauss_gradient!(grad_φ, φ, mesh)
    elseif scheme == :LeastSquares  
        simd_least_squares_gradient!(grad_φ, φ, mesh)
    else
        error("Unknown gradient scheme: $scheme")
    end
    
    return grad_φ
end

"""
    simd_gauss_gradient!(grad_φ, φ, mesh)

Green-Gauss gradient with vectorized face loop.
"""
function simd_gauss_gradient!(grad_φ::Matrix{Float64}, φ::Vector{Float64}, mesh::SIMDMesh)
    
    # Vectorized loop over internal faces
    @turbo for f in 1:mesh.nfaces_internal
        owner = mesh.face_owners[f]
        neighbor = mesh.face_neighbors[f]
        
        # Face value interpolation
        φ_face = 0.5 * (φ[owner] + φ[neighbor])
        
        # Contribution to gradient: ∇φ += φ_face * S_face / V_cell
        inv_vol_owner = 1.0 / mesh.cell_volumes[owner]
        inv_vol_neighbor = 1.0 / mesh.cell_volumes[neighbor]
        
        area_nx = mesh.face_areas[f] * mesh.face_normals[1, f]
        area_ny = mesh.face_areas[f] * mesh.face_normals[2, f]
        area_nz = mesh.face_areas[f] * mesh.face_normals[3, f]
        
        # Owner cell contribution
        grad_φ[1, owner] += φ_face * area_nx * inv_vol_owner
        grad_φ[2, owner] += φ_face * area_ny * inv_vol_owner
        grad_φ[3, owner] += φ_face * area_nz * inv_vol_owner
        
        # Neighbor cell contribution (opposite sign)
        grad_φ[1, neighbor] -= φ_face * area_nx * inv_vol_neighbor
        grad_φ[2, neighbor] -= φ_face * area_ny * inv_vol_neighbor
        grad_φ[3, neighbor] -= φ_face * area_nz * inv_vol_neighbor
    end
    
    # Handle boundary faces
    simd_boundary_gradient_contribution!(grad_φ, φ, mesh)
    
    return grad_φ
end

"""
    simd_boundary_gradient_contribution!(grad_φ, φ, mesh)

Add boundary face contributions to gradient calculation.
"""
function simd_boundary_gradient_contribution!(grad_φ::Matrix{Float64}, φ::Vector{Float64}, 
                                            mesh::SIMDMesh)
    
    # Loop over boundary faces (starting after internal faces)
    @turbo for f in (mesh.nfaces_internal + 1):mesh.nfaces
        owner = mesh.face_owners[f]
        
        # For boundary faces, use owner value (zero gradient assumption)
        φ_face = φ[owner]
        
        # Contribution to owner cell gradient
        inv_vol = 1.0 / mesh.cell_volumes[owner]
        area_nx = mesh.face_areas[f] * mesh.face_normals[1, f]
        area_ny = mesh.face_areas[f] * mesh.face_normals[2, f]
        area_nz = mesh.face_areas[f] * mesh.face_normals[3, f]
        
        grad_φ[1, owner] += φ_face * area_nx * inv_vol
        grad_φ[2, owner] += φ_face * area_ny * inv_vol
        grad_φ[3, owner] += φ_face * area_nz * inv_vol
    end
end

# ============================================================================
# SIMD DIVERGENCE OPERATIONS
# ============================================================================

"""
    simd_divergence!(div_U, U, mesh)

Vectorized divergence calculation using Gauss theorem.
"""
function simd_divergence!(div_U::Vector{Float64}, U::Matrix{Float64}, mesh::SIMDMesh)
    
    # Clear divergence array
    fill!(div_U, 0.0)
    
    # Vectorized loop over internal faces
    @turbo for f in 1:mesh.nfaces_internal
        owner = mesh.face_owners[f]
        neighbor = mesh.face_neighbors[f]
        
        # Face velocity interpolation
        U_face_x = 0.5 * (U[1, owner] + U[1, neighbor])
        U_face_y = 0.5 * (U[2, owner] + U[2, neighbor])
        U_face_z = 0.5 * (U[3, owner] + U[3, neighbor])
        
        # Face normal flux: U_face · n * area
        flux = (U_face_x * mesh.face_normals[1, f] + 
                U_face_y * mesh.face_normals[2, f] + 
                U_face_z * mesh.face_normals[3, f]) * mesh.face_areas[f]
        
        # Contribution to divergence: ∇·U += flux / V_cell
        div_U[owner] += flux / mesh.cell_volumes[owner]
        div_U[neighbor] -= flux / mesh.cell_volumes[neighbor]
    end
    
    # Handle boundary faces
    @turbo for f in (mesh.nfaces_internal + 1):mesh.nfaces
        owner = mesh.face_owners[f]
        
        # Use owner velocity for boundary faces
        flux = (U[1, owner] * mesh.face_normals[1, f] + 
                U[2, owner] * mesh.face_normals[2, f] + 
                U[3, owner] * mesh.face_normals[3, f]) * mesh.face_areas[f]
        
        div_U[owner] += flux / mesh.cell_volumes[owner]
    end
    
    return div_U
end

# ============================================================================
# SIMD LAPLACIAN OPERATIONS
# ============================================================================

"""
    simd_laplacian!(lapl_φ, φ, mesh, γ=1.0)

Vectorized Laplacian calculation: ∇·(γ∇φ).
"""
function simd_laplacian!(lapl_φ::Vector{Float64}, φ::Vector{Float64}, 
                        mesh::SIMDMesh, γ::Float64 = 1.0)
    
    # Clear Laplacian array
    fill!(lapl_φ, 0.0)
    
    # Vectorized loop over internal faces
    @turbo for f in 1:mesh.nfaces_internal
        owner = mesh.face_owners[f]
        neighbor = mesh.face_neighbors[f]
        
        # Distance between cell centers
        dx = mesh.cell_centers[1, neighbor] - mesh.cell_centers[1, owner]
        dy = mesh.cell_centers[2, neighbor] - mesh.cell_centers[2, owner]
        dz = mesh.cell_centers[3, neighbor] - mesh.cell_centers[3, owner]
        
        # Distance magnitude
        d_mag = sqrt(dx*dx + dy*dy + dz*dz)
        
        # Diffusive flux: γ * (φ_neighbor - φ_owner) / distance * area
        φ_grad = (φ[neighbor] - φ[owner]) / d_mag
        flux = γ * φ_grad * mesh.face_areas[f]
        
        # Contribution to Laplacian
        lapl_φ[owner] += flux / mesh.cell_volumes[owner]
        lapl_φ[neighbor] -= flux / mesh.cell_volumes[neighbor]
    end
    
    # Handle boundary faces (zero gradient assumption)
    @turbo for f in (mesh.nfaces_internal + 1):mesh.nfaces
        owner = mesh.face_owners[f]
        
        # For zero gradient: flux = 0
        # No contribution to Laplacian
    end
    
    return lapl_φ
end

# ============================================================================
# SIMD TURBULENCE OPERATIONS
# ============================================================================

"""
    simd_turbulent_viscosity!(νt, k, ε, Cμ=0.09)

Vectorized turbulent viscosity calculation: νt = Cμ * k² / ε.
"""
function simd_turbulent_viscosity!(νt::Vector{Float64}, k::Vector{Float64}, 
                                  ε::Vector{Float64}, Cμ::Float64 = 0.09)
    
    @turbo for i in eachindex(νt)
        # Ensure positive values and avoid division by zero
        k_pos = max(k[i], 1e-15)
        ε_pos = max(ε[i], 1e-15)
        
        νt[i] = Cμ * k_pos * k_pos / ε_pos
    end
    
    return νt
end

"""
    simd_strain_rate_magnitude!(strain_mag, U, mesh)

Vectorized strain rate magnitude calculation: |S| = √(2 Sᵢⱼ Sᵢⱼ).
"""
function simd_strain_rate_magnitude!(strain_mag::Vector{Float64}, U::Matrix{Float64}, 
                                    mesh::SIMDMesh)
    
    # First compute velocity gradients
    grad_U = zeros(Float64, 9, mesh.ncells)  # 9 components of grad(U)
    
    # Compute all gradient components
    for comp in 1:3
        U_comp = view(U, comp, :)
        grad_comp = view(grad_U, (3*(comp-1)+1):(3*comp), :)
        simd_gradient!(grad_comp, U_comp, mesh)
    end
    
    # Compute strain rate magnitude
    @turbo for i in 1:mesh.ncells
        # Extract velocity gradient components
        dudx = grad_U[1, i]; dudy = grad_U[2, i]; dudz = grad_U[3, i]
        dvdx = grad_U[4, i]; dvdy = grad_U[5, i]; dvdz = grad_U[6, i]
        dwdx = grad_U[7, i]; dwdy = grad_U[8, i]; dwdz = grad_U[9, i]
        
        # Strain rate tensor components: Sᵢⱼ = 0.5 * (∂uᵢ/∂xⱼ + ∂uⱼ/∂xᵢ)
        S11 = dudx
        S22 = dvdy
        S33 = dwdz
        S12 = 0.5 * (dudy + dvdx)
        S13 = 0.5 * (dudz + dwdx)
        S23 = 0.5 * (dvdz + dwdy)
        
        # Magnitude: |S| = √(2 Sᵢⱼ Sᵢⱼ)
        S_mag_sq = 2.0 * (S11*S11 + S22*S22 + S33*S33 + 2.0*(S12*S12 + S13*S13 + S23*S23))
        strain_mag[i] = sqrt(S_mag_sq)
    end
    
    return strain_mag
end

# ============================================================================
# SIMD LINEAR ALGEBRA OPERATIONS
# ============================================================================

"""
    simd_sparse_matvec!(y, A, x, α=1.0, β=0.0)

Vectorized sparse matrix-vector multiplication with cache optimization.
"""
function simd_sparse_matvec!(y::Vector{T}, A::SparseMatrixCSC{T}, x::Vector{T}, 
                            α::T = one(T), β::T = zero(T)) where T
    
    rows = rowvals(A)
    vals = nonzeros(A)
    m, n = size(A)
    
    # Initialize output vector
    if β == zero(T)
        @turbo for i in 1:m
            y[i] = zero(T)
        end
    elseif β != one(T)
        @turbo for i in 1:m
            y[i] = β * y[i]
        end
    end
    
    # Main SpMV loop with vectorization
    @inbounds for col in 1:n
        x_col = α * x[col]
        
        # Vectorize the inner loop over non-zeros in this column
        @turbo for k in nzrange(A, col)
            row = rows[k]
            y[row] += vals[k] * x_col
        end
    end
    
    return y
end

"""
    simd_axpy!(y, α, x)

Vectorized AXPY operation: y = α*x + y.
"""
function simd_axpy!(y::Vector{T}, α::T, x::Vector{T}) where T
    @turbo for i in eachindex(y)
        y[i] = α * x[i] + y[i]
    end
    return y
end

"""
    simd_dot(x, y)

Vectorized dot product with SIMD optimization.
"""
function simd_dot(x::Vector{T}, y::Vector{T}) where T
    result = zero(T)
    @turbo for i in eachindex(x)
        result += x[i] * y[i]
    end
    return result
end

"""
    simd_norm(x, p=2)

Vectorized vector norm calculation.
"""
function simd_norm(x::Vector{T}, p::Real = 2) where T
    if p == 2
        norm_sq = zero(T)
        @turbo for i in eachindex(x)
            norm_sq += x[i] * x[i]
        end
        return sqrt(norm_sq)
    elseif p == 1
        norm_val = zero(T)
        @turbo for i in eachindex(x)
            norm_val += abs(x[i])
        end
        return norm_val
    elseif isinf(p)
        max_val = zero(T)
        @turbo for i in eachindex(x)
            max_val = max(max_val, abs(x[i]))
        end
        return max_val
    else
        error("Unsupported norm: p = $p")
    end
end

# ============================================================================
# MEMORY OPTIMIZATION UTILITIES
# ============================================================================

"""
    optimize_memory_layout(field_data)

Optimize memory layout for cache efficiency and SIMD operations.
"""
function optimize_memory_layout(field_data::Matrix{T}) where T
    # Ensure proper alignment for SIMD operations
    m, n = size(field_data)
    
    # Align to 64-byte boundaries for AVX-512
    alignment = 64 ÷ sizeof(T)
    aligned_n = ceil(Int, n / alignment) * alignment
    
    if aligned_n != n
        # Create aligned copy
        aligned_data = zeros(T, m, aligned_n)
        aligned_data[:, 1:n] .= field_data
        return aligned_data
    else
        return field_data
    end
end

"""
    @simd_kernel

Macro for generating SIMD-optimized kernels with proper loop annotations.
"""
macro simd_kernel(expr)
    return quote
        @turbo $(esc(expr))
    end
end

# ============================================================================
# PERFORMANCE BENCHMARKING
# ============================================================================

"""
    benchmark_simd_operations(mesh_size)

Benchmark SIMD operations against standard implementations.
"""
function benchmark_simd_operations(mesh_size::Int)
    # Create test data
    φ = randn(mesh_size)
    U = randn(3, mesh_size)
    grad_φ = zeros(3, mesh_size)
    div_U = zeros(mesh_size)
    
    # Create simple mesh-like structure for testing
    mesh = create_benchmark_mesh(mesh_size)
    
    println("Benchmarking SIMD operations for mesh size: $mesh_size")
    
    # Benchmark gradient calculation
    print("  SIMD Gradient: ")
    @btime simd_gradient!(grad_φ, φ, mesh)
    
    # Benchmark divergence calculation  
    print("  SIMD Divergence: ")
    @btime simd_divergence!(div_U, U, mesh)
    
    # Benchmark turbulent viscosity
    k = abs.(randn(mesh_size))
    ε = abs.(randn(mesh_size)) .+ 1e-6
    νt = zeros(mesh_size)
    
    print("  SIMD Turbulent Viscosity: ")
    @btime simd_turbulent_viscosity!(νt, k, ε)
    
    # Benchmark linear algebra operations
    A = sprandn(mesh_size, mesh_size, 0.01)
    x = randn(mesh_size)
    y = zeros(mesh_size)
    
    print("  SIMD SpMV: ")
    @btime simd_sparse_matvec!(y, A, x)
    
    print("  SIMD Dot Product: ")
    @btime simd_dot(x, y)
    
    return nothing
end

function create_benchmark_mesh(size::Int)
    # Create a simple structured mesh for benchmarking
    # This is a simplified version - production code would use actual mesh
    return SIMDMesh(
        randn(3, size),     # cell_centers
        ones(size),         # cell_volumes
        randn(3, size),     # face_centers
        ones(size),         # face_areas
        randn(3, size),     # face_normals
        collect(Int32, 1:size),     # face_owners
        collect(Int32, 1:size),     # face_neighbors
        [Int32[] for _ in 1:size],  # cell_faces
        Dict{String, Vector{Int32}}(),  # boundary_faces
        size,               # ncells
        size,               # nfaces
        size÷2              # nfaces_internal
    )
end

end # module SIMDOperators