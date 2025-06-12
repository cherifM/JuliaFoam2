# Simple primitive FVM implementation for debugging
module simple_fvm

using LinearAlgebra
using StaticArrays
using SparseArrays

# Import simple mesh from simple_fvc
include("simple_fvc.jl")
using .simple_fvc: SimpleMesh, SimpleFace, create_simple_mesh

"""
Simple FVM matrix structure
"""
struct SimpleFvMatrix
    A::SparseMatrixCSC{Float64,Int}
    b::Vector{Float64}
end

"""
Simple Laplacian matrix assembly: ∇·(γ∇φ)
Following standard FVM approach with proper signs
"""
function simple_laplacian(mesh::SimpleMesh, gamma::Float64=1.0; 
                         dirichlet_value::Union{Float64,Nothing}=nothing)
    n_cells = length(mesh.cell_centers)
    
    # Initialize matrix in COO format
    I = Int[]
    J = Int[]
    V = Float64[]
    b = zeros(Float64, n_cells)
    
    println("=== Simple FVM Laplacian Assembly ===")
    println("Gamma: $gamma")
    
    # Process all faces
    for (f_idx, face) in enumerate(mesh.faces)
        if !face.is_boundary
            # Internal face
            owner = face.owner
            neighbor = face.neighbor
            
            # Distance between cell centers
            d_vec = mesh.cell_centers[neighbor] - mesh.cell_centers[owner]
            delta = norm(d_vec)
            
            # Face area
            area = face.area
            
            # Diffusion coefficient
            ap = gamma * area / delta
            
            if f_idx <= 5
                println("\nInternal face $f_idx:")
                println("  Owner: $owner, Neighbor: $neighbor")
                println("  Distance: $delta")
                println("  Area: $area")
                println("  Coefficient ap: $ap")
            end
            
            # Add to matrix (symmetric assembly)
            push!(I, owner); push!(J, owner); push!(V, ap)
            push!(I, owner); push!(J, neighbor); push!(V, -ap)
            push!(I, neighbor); push!(J, neighbor); push!(V, ap)
            push!(I, neighbor); push!(J, owner); push!(V, -ap)
            
        else
            # Boundary face
            owner = face.owner
            
            # Distance from cell center to face center
            d_vec = face.center - mesh.cell_centers[owner]
            delta = norm(d_vec)
            
            # Face area
            area = face.area
            
            # Diffusion coefficient
            ap = gamma * area / delta
            
            if f_idx <= 5
                println("\nBoundary face $f_idx:")
                println("  Owner: $owner")
                println("  Face center: $(face.center)")
                println("  Distance to face: $delta")
                println("  Coefficient ap: $ap")
            end
            
            if dirichlet_value !== nothing
                # Dirichlet BC
                push!(I, owner); push!(J, owner); push!(V, ap)
                b[owner] += ap * dirichlet_value
            else
                # Neumann BC (zero gradient) - no contribution
            end
        end
    end
    
    # Assemble sparse matrix
    A = sparse(I, J, V, n_cells, n_cells)
    
    println("\nMatrix properties:")
    println("  Size: $(size(A))")
    println("  Non-zeros: $(nnz(A))")
    println("  Diagonal sum: $(sum(diag(A)))")
    
    return SimpleFvMatrix(A, b)
end

"""
Simple divergence matrix assembly: ∇·(φU) for convection
"""
function simple_div(mesh::SimpleMesh, U_field::Vector{SVector{3,Float64}}; 
                   scheme::Symbol=:upwind, dirichlet_value::Union{Float64,Nothing}=nothing)
    n_cells = length(mesh.cell_centers)
    
    # Initialize matrix in COO format
    I = Int[]
    J = Int[]
    V = Float64[]
    b = zeros(Float64, n_cells)
    
    println("\n=== Simple FVM Divergence Assembly ===")
    println("Scheme: $scheme")
    
    # Process all faces
    for (f_idx, face) in enumerate(mesh.faces)
        # Compute face flux
        if !face.is_boundary
            # Internal face - interpolate velocity
            U_face = 0.5 * (U_field[face.owner] + U_field[face.neighbor])
        else
            # Boundary face - use owner value
            U_face = U_field[face.owner]
        end
        
        # Flux through face: F = U·n * A
        flux = dot(U_face, face.normal) * face.area
        
        if f_idx <= 5
            println("\nFace $f_idx:")
            println("  U_face: $U_face")
            println("  Normal: $(face.normal)")
            println("  Flux: $flux")
        end
        
        if !face.is_boundary
            # Internal face
            owner = face.owner
            neighbor = face.neighbor
            
            if scheme == :upwind
                if flux > 0  # Flow from owner to neighbor
                    # φ_f = φ_owner
                    push!(I, owner); push!(J, owner); push!(V, flux)
                    push!(I, neighbor); push!(J, owner); push!(V, -flux)
                else  # Flow from neighbor to owner
                    # φ_f = φ_neighbor
                    push!(I, owner); push!(J, neighbor); push!(V, flux)
                    push!(I, neighbor); push!(J, neighbor); push!(V, -flux)
                end
            elseif scheme == :central
                # φ_f = 0.5*(φ_owner + φ_neighbor)
                coeff = 0.5 * flux
                push!(I, owner); push!(J, owner); push!(V, coeff)
                push!(I, owner); push!(J, neighbor); push!(V, coeff)
                push!(I, neighbor); push!(J, owner); push!(V, -coeff)
                push!(I, neighbor); push!(J, neighbor); push!(V, -coeff)
            end
        else
            # Boundary face
            owner = face.owner
            
            if dirichlet_value !== nothing
                # Apply Dirichlet BC
                b[owner] += flux * dirichlet_value
            else
                # Zero gradient - use owner value
                push!(I, owner); push!(J, owner); push!(V, flux)
            end
        end
    end
    
    # Assemble sparse matrix
    A = sparse(I, J, V, n_cells, n_cells)
    
    println("\nMatrix properties:")
    println("  Row sums: $(A * ones(n_cells))")  # Should be ~0 for conservation
    
    return SimpleFvMatrix(A, b)
end

"""
Analyze matrix properties
"""
function analyze_matrix(fvm_matrix::SimpleFvMatrix, name::String="Matrix")
    A = fvm_matrix.A
    n = size(A, 1)
    
    println("\n=== $name Analysis ===")
    
    # Basic properties
    println("Size: $(size(A))")
    println("Non-zeros: $(nnz(A))")
    
    # Diagonal dominance
    diagonal = diag(A)
    is_diag_dominant = true
    for i in 1:n
        row_sum = sum(abs.(A[i, :]))
        off_diag_sum = row_sum - abs(diagonal[i])
        if abs(diagonal[i]) < off_diag_sum
            is_diag_dominant = false
            break
        end
    end
    println("Diagonally dominant: $is_diag_dominant")
    
    # Symmetry
    is_symmetric = norm(A - A') < 1e-10
    println("Symmetric: $is_symmetric")
    
    # Positive definiteness (check diagonal)
    all_pos_diag = all(diagonal .> 0)
    println("Positive diagonal: $all_pos_diag")
    
    # Conservation (row sums)
    row_sums = A * ones(n)
    max_row_sum = maximum(abs.(row_sums))
    println("Max row sum: $max_row_sum (should be ~0 for conservation)")
    
    # Sample matrix entries
    if n <= 8
        println("\nDiagonal: $(diagonal)")
        if n <= 4
            println("\nFull matrix:")
            display(Matrix(A))
        end
    else
        println("\nFirst 5 diagonal entries: $(diagonal[1:5])")
    end
    
    return Dict(
        "diagonal_dominant" => is_diag_dominant,
        "symmetric" => is_symmetric,
        "positive_diagonal" => all_pos_diag,
        "conservative" => max_row_sum < 1e-10
    )
end

"""
Test Laplacian with known solution
"""
function test_laplacian_solution(mesh::SimpleMesh, fvm_matrix::SimpleFvMatrix)
    # For φ = x², Laplacian should be 2
    n_cells = length(mesh.cell_centers)
    phi = [c[1]^2 for c in mesh.cell_centers]
    
    # Compute A*φ - b (should give Laplacian values)
    laplacian_values = fvm_matrix.A * phi - fvm_matrix.b
    
    println("\nLaplacian test (φ = x²):")
    println("  Expected: 2.0 everywhere")
    println("  Computed: $(laplacian_values[1:min(5, length(laplacian_values))])")
    println("  Max error: $(maximum(abs.(laplacian_values .- 2.0)))")
    
    return laplacian_values
end

end # module simple_fvm

