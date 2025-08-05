"""
GPU Kernels for CFD Operations

High-performance GPU kernels for common CFD operations including:
- Field operations (add, multiply, scalar operations)
- Gradient computation kernels
- Divergence computation kernels
- Laplacian computation kernels
- Matrix-free operators for iterative solvers
"""

module GPUKernels

# Conditional dependencies
const CUDA_AVAILABLE = try
    using CUDA
    true
catch
    false
end

const KERNEL_ABSTRACTIONS_AVAILABLE = try
    using KernelAbstractions
    true
catch
    false
end

using LinearAlgebra
using StaticArrays

export gpu_field_add!, gpu_field_multiply!, gpu_field_scalar_multiply!
export gpu_gradient_kernel!, gpu_divergence_kernel!, gpu_laplacian_kernel!
export gpu_boundary_condition_kernel!, gpu_flux_kernel!
export gpu_matrix_free_laplacian!, gpu_matrix_free_momentum!

# ============================================================================
# FIELD OPERATION KERNELS
# ============================================================================

if KERNEL_ABSTRACTIONS_AVAILABLE
    using KernelAbstractions
else
    # Define a dummy @kernel macro when KernelAbstractions is not available
    macro kernel(expr)
        return quote
            $(esc(expr))
        end
    end
    
    # Define dummy macros for kernel abstractions
    macro index(sym)
        return 1
    end
    
    macro Const(x)
        return esc(x)
    end
end

# Define AbstractGPUArray when CUDA is not available
if !CUDA_AVAILABLE
    abstract type AbstractGPUArray{T,N} <: AbstractArray{T,N} end
end

if KERNEL_ABSTRACTIONS_AVAILABLE
    """
    GPU kernel for field addition: w = α*u + β*v
    """
    @kernel function field_add_kernel!(w, @Const(u), @Const(v), α, β)
        i = @index(Global)
        @inbounds w[i] = α * u[i] + β * v[i]
    end
    
    """
    GPU kernel for field multiplication: w = u .* v
    """
    @kernel function field_multiply_kernel!(w, @Const(u), @Const(v))
        i = @index(Global)
        @inbounds w[i] = u[i] * v[i]
    end
    
    """
    GPU kernel for scalar multiplication: u = α * u
    """
    @kernel function field_scalar_multiply_kernel!(u, α)
        i = @index(Global)
        @inbounds u[i] = α * u[i]
    end
end

"""
    gpu_field_add!(w, u, v, α, β, backend)

Compute w = α*u + β*v on GPU.
"""
function gpu_field_add!(w::AbstractGPUArray, u::AbstractGPUArray, v::AbstractGPUArray,
                       α::Number, β::Number, backend)
    if KERNEL_ABSTRACTIONS_AVAILABLE
        kernel! = field_add_kernel!(get_backend(backend))
        kernel!(w, u, v, α, β; ndrange=length(w))
    else
        # Fallback broadcast implementation
        @. w = α * u + β * v
    end
end

# ============================================================================
# GRADIENT COMPUTATION KERNELS
# ============================================================================

if KERNEL_ABSTRACTIONS_AVAILABLE
    """
    GPU kernel for Green-Gauss gradient computation
    """
    @kernel function green_gauss_gradient_kernel!(
        grad_x, grad_y, grad_z,           # Output gradient components
        @Const(φ),                        # Scalar field values
        @Const(face_owners),              # Face owner cells
        @Const(face_neighbors),           # Face neighbor cells (-1 for boundary)
        @Const(face_areas),               # Face areas
        @Const(face_normals_x),          # Face normal x-components
        @Const(face_normals_y),          # Face normal y-components
        @Const(face_normals_z),          # Face normal z-components
        @Const(cell_volumes),             # Cell volumes
        @Const(weights)                   # Interpolation weights
    )
        face_id = @index(Global)
        
        owner = face_owners[face_id]
        neighbor = face_neighbors[face_id]
        
        # Interpolate to face
        if neighbor > 0
            # Internal face
            w = weights[face_id]
            φ_f = w * φ[owner] + (1 - w) * φ[neighbor]
        else
            # Boundary face - use owner value (zero gradient BC)
            φ_f = φ[owner]
        end
        
        # Face area vector components
        S_x = face_areas[face_id] * face_normals_x[face_id]
        S_y = face_areas[face_id] * face_normals_y[face_id]
        S_z = face_areas[face_id] * face_normals_z[face_id]
        
        # Contribute to gradients (atomic operations for thread safety)
        @atomic grad_x[owner] += φ_f * S_x / cell_volumes[owner]
        @atomic grad_y[owner] += φ_f * S_y / cell_volumes[owner]
        @atomic grad_z[owner] += φ_f * S_z / cell_volumes[owner]
        
        if neighbor > 0
            @atomic grad_x[neighbor] -= φ_f * S_x / cell_volumes[neighbor]
            @atomic grad_y[neighbor] -= φ_f * S_y / cell_volumes[neighbor]
            @atomic grad_z[neighbor] -= φ_f * S_z / cell_volumes[neighbor]
        end
    end
    
    """
    GPU kernel for least squares gradient computation
    """
    @kernel function least_squares_gradient_kernel!(
        grad_x, grad_y, grad_z,           # Output gradient components
        @Const(φ),                        # Scalar field values
        @Const(cell_neighbors),           # Ragged array of cell neighbors
        @Const(neighbor_offsets),         # Offsets into cell_neighbors array
        @Const(dx_vectors),               # Precomputed dx vectors
        @Const(dy_vectors),               # Precomputed dy vectors
        @Const(dz_vectors),               # Precomputed dz vectors
        @Const(weights)                   # Precomputed weights
    )
        cell_id = @index(Global)
        
        # Get neighbor range for this cell
        start_idx = neighbor_offsets[cell_id]
        end_idx = cell_id < length(neighbor_offsets) ? 
                  neighbor_offsets[cell_id + 1] - 1 : 
                  length(cell_neighbors)
        
        # Initialize gradient components
        gx = 0.0f0
        gy = 0.0f0
        gz = 0.0f0
        
        # Loop over neighbors
        for idx in start_idx:end_idx
            neighbor_id = cell_neighbors[idx]
            
            # Get precomputed geometric factors
            dx = dx_vectors[idx]
            dy = dy_vectors[idx]
            dz = dz_vectors[idx]
            w = weights[idx]
            
            # Compute weighted contribution
            Δφ = φ[neighbor_id] - φ[cell_id]
            gx += w * dx * Δφ
            gy += w * dy * Δφ
            gz += w * dz * Δφ
        end
        
        # Store gradient
        grad_x[cell_id] = gx
        grad_y[cell_id] = gy
        grad_z[cell_id] = gz
    end
end

# ============================================================================
# DIVERGENCE COMPUTATION KERNELS
# ============================================================================

if KERNEL_ABSTRACTIONS_AVAILABLE
    """
    GPU kernel for divergence computation
    """
    @kernel function divergence_kernel!(
        div,                              # Output divergence
        @Const(u_x), @Const(u_y), @Const(u_z),  # Velocity components
        @Const(face_owners),              # Face owner cells
        @Const(face_neighbors),           # Face neighbor cells
        @Const(face_areas),               # Face areas
        @Const(face_normals_x),          # Face normal components
        @Const(face_normals_y),
        @Const(face_normals_z),
        @Const(cell_volumes),             # Cell volumes
        @Const(weights)                   # Interpolation weights
    )
        face_id = @index(Global)
        
        owner = face_owners[face_id]
        neighbor = face_neighbors[face_id]
        
        # Interpolate velocity to face
        if neighbor > 0
            w = weights[face_id]
            u_f_x = w * u_x[owner] + (1 - w) * u_x[neighbor]
            u_f_y = w * u_y[owner] + (1 - w) * u_y[neighbor]
            u_f_z = w * u_z[owner] + (1 - w) * u_z[neighbor]
        else
            # Boundary face
            u_f_x = u_x[owner]
            u_f_y = u_y[owner]
            u_f_z = u_z[owner]
        end
        
        # Compute flux: U·n * A
        flux = face_areas[face_id] * (
            u_f_x * face_normals_x[face_id] +
            u_f_y * face_normals_y[face_id] +
            u_f_z * face_normals_z[face_id]
        )
        
        # Contribute to divergence
        @atomic div[owner] += flux / cell_volumes[owner]
        if neighbor > 0
            @atomic div[neighbor] -= flux / cell_volumes[neighbor]
        end
    end
end

# ============================================================================
# LAPLACIAN COMPUTATION KERNELS
# ============================================================================

if KERNEL_ABSTRACTIONS_AVAILABLE
    """
    GPU kernel for Laplacian computation with non-orthogonal correction
    """
    @kernel function laplacian_kernel!(
        laplacian,                        # Output Laplacian
        @Const(φ),                        # Scalar field
        @Const(face_owners),              # Face connectivity
        @Const(face_neighbors),
        @Const(face_areas),               # Geometric data
        @Const(face_distances),           # Distance between cell centers
        @Const(non_ortho_corrections),   # Non-orthogonality corrections
        @Const(cell_volumes),             # Cell volumes
        γ                                 # Diffusion coefficient
    )
        face_id = @index(Global)
        
        owner = face_owners[face_id]
        neighbor = face_neighbors[face_id]
        
        if neighbor > 0
            # Internal face
            # Orthogonal contribution
            ortho_flux = γ * face_areas[face_id] * (φ[neighbor] - φ[owner]) / face_distances[face_id]
            
            # Non-orthogonal correction (if needed)
            non_ortho_flux = non_ortho_corrections[face_id] * γ
            
            total_flux = ortho_flux + non_ortho_flux
            
            # Contribute to Laplacian
            @atomic laplacian[owner] += total_flux / cell_volumes[owner]
            @atomic laplacian[neighbor] -= total_flux / cell_volumes[neighbor]
        else
            # Boundary face - implement boundary conditions
            # For now, assume zero gradient
            # More sophisticated BC handling would go here
        end
    end
end

# ============================================================================
# MATRIX-FREE OPERATORS
# ============================================================================

if KERNEL_ABSTRACTIONS_AVAILABLE
    """
    Matrix-free Laplacian operator for iterative solvers
    """
    @kernel function matrix_free_laplacian_kernel!(
        Ax,                               # Output: A*x
        @Const(x),                        # Input vector
        @Const(face_owners),              # Face connectivity
        @Const(face_neighbors),
        @Const(face_areas),               # Geometric data
        @Const(face_distances),
        @Const(cell_volumes),             # Cell volumes
        @Const(boundary_coeffs),          # Boundary condition coefficients
        γ                                 # Diffusion coefficient
    )
        face_id = @index(Global)
        
        owner = face_owners[face_id]
        neighbor = face_neighbors[face_id]
        
        if neighbor > 0
            # Internal face contribution
            coeff = γ * face_areas[face_id] / face_distances[face_id]
            
            # A[owner,owner] contribution
            @atomic Ax[owner] += coeff * x[owner] / cell_volumes[owner]
            # A[owner,neighbor] contribution
            @atomic Ax[owner] -= coeff * x[neighbor] / cell_volumes[owner]
            
            # A[neighbor,neighbor] contribution
            @atomic Ax[neighbor] += coeff * x[neighbor] / cell_volumes[neighbor]
            # A[neighbor,owner] contribution
            @atomic Ax[neighbor] -= coeff * x[owner] / cell_volumes[neighbor]
        else
            # Boundary face contribution
            bc_coeff = boundary_coeffs[face_id]
            @atomic Ax[owner] += bc_coeff * x[owner] / cell_volumes[owner]
        end
    end
    
    """
    Matrix-free momentum operator for Navier-Stokes
    """
    @kernel function matrix_free_momentum_kernel!(
        Au,                               # Output: A*u (momentum equation)
        @Const(u),                        # Input velocity
        @Const(face_owners),              # Connectivity
        @Const(face_neighbors),
        @Const(face_areas),               # Geometry
        @Const(face_distances),
        @Const(face_mass_fluxes),         # Convective fluxes
        @Const(cell_volumes),
        ν,                                # Viscosity
        dt                                # Time step (for transient)
    )
        face_id = @index(Global)
        
        owner = face_owners[face_id]
        neighbor = face_neighbors[face_id]
        
        if neighbor > 0
            # Diffusion contribution
            diff_coeff = ν * face_areas[face_id] / face_distances[face_id]
            
            # Convection contribution (upwind)
            mass_flux = face_mass_fluxes[face_id]
            conv_coeff = max(mass_flux, 0.0f0)  # Upwind
            
            # Combined contribution to matrix-vector product
            total_coeff = diff_coeff + conv_coeff
            
            @atomic Au[owner] += (total_coeff * u[owner] - diff_coeff * u[neighbor]) / cell_volumes[owner]
            @atomic Au[neighbor] += (total_coeff * u[neighbor] - diff_coeff * u[owner]) / cell_volumes[neighbor]
        end
        
        # Add transient term contribution (if dt > 0)
        if dt > 0 && face_id == 1  # Only do once per cell
            for cell in 1:length(Au)
                @atomic Au[cell] += u[cell] / dt
            end
        end
    end
end

# ============================================================================
# BOUNDARY CONDITION KERNELS
# ============================================================================

if KERNEL_ABSTRACTIONS_AVAILABLE
    """
    GPU kernel for applying boundary conditions
    """
    @kernel function boundary_condition_kernel!(
        field_values,                     # Field to modify
        @Const(boundary_faces),           # List of boundary face indices
        @Const(boundary_types),           # BC type for each boundary face
        @Const(boundary_values),          # BC values
        @Const(face_owners),              # Face owner cells
        @Const(face_distances)            # Distance to boundary
    )
        idx = @index(Global)
        
        face_id = boundary_faces[idx]
        bc_type = boundary_types[idx]
        bc_value = boundary_values[idx]
        owner = face_owners[face_id]
        
        if bc_type == 1  # Dirichlet
            # Set ghost cell value
            field_values[owner] = bc_value
        elseif bc_type == 2  # Neumann
            # Apply gradient condition
            d = face_distances[face_id]
            field_values[owner] = field_values[owner] + bc_value * d
        end
        # Add more BC types as needed
    end
end

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

"""
Get KernelAbstractions backend from GPU backend type
"""
function get_backend(backend)
    if KERNEL_ABSTRACTIONS_AVAILABLE
        if backend isa CUDABackend
            return CUDADevice()
        elseif backend isa ROCmBackend
            return ROCDevice()
        else
            return CPU()
        end
    else
        error("KernelAbstractions not available")
    end
end

"""
    gpu_gradient_kernel!(grad, φ, mesh_data, backend; method=:green_gauss)

Compute gradient of scalar field on GPU.
"""
function gpu_gradient_kernel!(grad, φ, mesh_data, backend; method=:green_gauss)
    if !KERNEL_ABSTRACTIONS_AVAILABLE
        error("KernelAbstractions required for GPU gradient computation")
    end
    
    # Extract components
    grad_x = @view grad[1, :]
    grad_y = @view grad[2, :]
    grad_z = @view grad[3, :]
    
    # Clear gradients
    fill!(grad_x, 0)
    fill!(grad_y, 0)
    fill!(grad_z, 0)
    
    if method == :green_gauss
        kernel! = green_gauss_gradient_kernel!(get_backend(backend))
        kernel!(
            grad_x, grad_y, grad_z, φ,
            mesh_data.face_owners, mesh_data.face_neighbors,
            mesh_data.face_areas, 
            mesh_data.face_normals_x, mesh_data.face_normals_y, mesh_data.face_normals_z,
            mesh_data.cell_volumes, mesh_data.weights;
            ndrange=length(mesh_data.face_owners)
        )
    elseif method == :least_squares
        kernel! = least_squares_gradient_kernel!(get_backend(backend))
        kernel!(
            grad_x, grad_y, grad_z, φ,
            mesh_data.cell_neighbors, mesh_data.neighbor_offsets,
            mesh_data.dx_vectors, mesh_data.dy_vectors, mesh_data.dz_vectors,
            mesh_data.weights;
            ndrange=length(mesh_data.cell_volumes)
        )
    else
        error("Unknown gradient method: $method")
    end
end

"""
    gpu_divergence_kernel!(div, u, mesh_data, backend)

Compute divergence of vector field on GPU.
"""
function gpu_divergence_kernel!(div, u, mesh_data, backend)
    if !KERNEL_ABSTRACTIONS_AVAILABLE
        error("KernelAbstractions required for GPU divergence computation")
    end
    
    # Extract velocity components
    u_x = @view u[1, :]
    u_y = @view u[2, :]
    u_z = @view u[3, :]
    
    # Clear divergence
    fill!(div, 0)
    
    kernel! = divergence_kernel!(get_backend(backend))
    kernel!(
        div, u_x, u_y, u_z,
        mesh_data.face_owners, mesh_data.face_neighbors,
        mesh_data.face_areas,
        mesh_data.face_normals_x, mesh_data.face_normals_y, mesh_data.face_normals_z,
        mesh_data.cell_volumes, mesh_data.weights;
        ndrange=length(mesh_data.face_owners)
    )
end

"""
    gpu_laplacian_kernel!(laplacian, φ, mesh_data, backend; γ=1.0)

Compute Laplacian of scalar field on GPU.
"""
function gpu_laplacian_kernel!(laplacian, φ, mesh_data, backend; γ=1.0f0)
    if !KERNEL_ABSTRACTIONS_AVAILABLE
        error("KernelAbstractions required for GPU Laplacian computation")
    end
    
    # Clear Laplacian
    fill!(laplacian, 0)
    
    kernel! = laplacian_kernel!(get_backend(backend))
    kernel!(
        laplacian, φ,
        mesh_data.face_owners, mesh_data.face_neighbors,
        mesh_data.face_areas, mesh_data.face_distances,
        mesh_data.non_ortho_corrections, mesh_data.cell_volumes,
        γ;
        ndrange=length(mesh_data.face_owners)
    )
end

"""
    gpu_matrix_free_laplacian!(Ax, x, mesh_data, backend; γ=1.0)

Matrix-free Laplacian operator application on GPU.
"""
function gpu_matrix_free_laplacian!(Ax, x, mesh_data, backend; γ=1.0f0)
    if !KERNEL_ABSTRACTIONS_AVAILABLE
        error("KernelAbstractions required for matrix-free operators")
    end
    
    # Clear output
    fill!(Ax, 0)
    
    kernel! = matrix_free_laplacian_kernel!(get_backend(backend))
    kernel!(
        Ax, x,
        mesh_data.face_owners, mesh_data.face_neighbors,
        mesh_data.face_areas, mesh_data.face_distances,
        mesh_data.cell_volumes, mesh_data.boundary_coeffs,
        γ;
        ndrange=length(mesh_data.face_owners)
    )
end

end # module GPUKernels