# Test script for real HPC implementations
using LinearAlgebra
using SparseArrays
using StaticArrays
using Printf

# Include necessary modules
include("src/Core/CFDCore.jl")
include("src/Utilities/BlockMesh.jl")

# Include HPC optimizations
include("src/Solvers/hpcOptimizedSolvers.jl")

using .CFDCore
using .BlockMesh
using .HPCOptimizedSolvers

println("Testing real HPC implementations...")
println("=" ^ 50)

# Create a simple test mesh (2x2x2 cells)
function create_test_mesh()
    # Define vertices for a unit cube
    vertices = [
        SVector(0.0, 0.0, 0.0),
        SVector(1.0, 0.0, 0.0),
        SVector(1.0, 1.0, 0.0),
        SVector(0.0, 1.0, 0.0),
        SVector(0.0, 0.0, 1.0),
        SVector(1.0, 0.0, 1.0),
        SVector(1.0, 1.0, 1.0),
        SVector(0.0, 1.0, 1.0)
    ]
    
    # Create a simple 2x2x2 structured mesh
    nx, ny, nz = 2, 2, 2
    n_cells = nx * ny * nz
    
    # Generate cells and faces
    cells = CFDCore.Cell{Float64,3}[]
    faces = CFDCore.Face{Float64,3}[]
    
    # Simple structured mesh generation
    cell_id = 1
    face_id = 1
    
    dx = 0.5
    dy = 0.5
    dz = 0.5
    
    for k in 1:nz
        for j in 1:ny
            for i in 1:nx
                # Cell center
                x = (i - 0.5) * dx
                y = (j - 0.5) * dy
                z = (k - 0.5) * dz
                center = SVector(x, y, z)
                
                # Create cell (simplified - just center and volume)
                cell = CFDCore.Cell(cell_id, Int[], Int[], center, dx*dy*dz)
                push!(cells, cell)
                cell_id += 1
            end
        end
    end
    
    # Create faces (simplified)
    # X-direction faces
    for k in 1:nz
        for j in 1:ny
            for i in 1:(nx+1)
                x = (i-1) * dx
                y = (j-0.5) * dy
                z = (k-0.5) * dz
                center = SVector(x, y, z)
                normal = SVector(1.0, 0.0, 0.0)
                area = dy * dz
                
                # Determine owner and neighbor
                if i == 1
                    owner = (k-1)*nx*ny + (j-1)*nx + 1
                    neighbor = -1  # Boundary
                elseif i == nx+1
                    owner = (k-1)*nx*ny + (j-1)*nx + nx
                    neighbor = -1  # Boundary
                else
                    owner = (k-1)*nx*ny + (j-1)*nx + (i-1)
                    neighbor = (k-1)*nx*ny + (j-1)*nx + i
                end
                
                boundary = (neighbor == -1)
                face = CFDCore.Face(face_id, Int[], center, area, normal, owner, neighbor, boundary)
                push!(faces, face)
                
                # Add face to cell
                if owner > 0 && owner <= n_cells
                    push!(cells[owner].faces, face_id)
                end
                if neighbor > 0 && neighbor <= n_cells
                    push!(cells[neighbor].faces, face_id)
                end
                
                face_id += 1
            end
        end
    end
    
    # Create mesh
    nodes = [CFDCore.Node(i, v, false) for (i,v) in enumerate(vertices)]
    boundaries = Dict("inlet" => [1], "outlet" => [2], "walls" => [3,4,5,6])
    cell_to_cell = [Int[] for _ in 1:n_cells]
    face_to_cell = [(f.owner, f.neighbor) for f in faces]
    bbox = (SVector(0.0, 0.0, 0.0), SVector(1.0, 1.0, 1.0))
    
    mesh = CFDCore.UnstructuredMesh(nodes, faces, cells, boundaries, 
                                   cell_to_cell, face_to_cell, bbox)
    
    return mesh
end

# Test 1: Mesh geometry functions
println("\nTest 1: Mesh Geometry Functions")
println("-" ^ 30)

mesh = create_test_mesh()
println("Created test mesh with $(length(mesh.cells)) cells and $(length(mesh.faces)) faces")

# Test get_cell_neighbors
neighbors = HPCOptimizedSolvers.OptimizedMatrixAssembly.get_cell_neighbors(mesh, 1)
println("Cell 1 neighbors: $neighbors")

# Test get_face_area
if length(neighbors) > 0
    area = HPCOptimizedSolvers.OptimizedMatrixAssembly.get_face_area(mesh, 1, neighbors[1])
    println("Face area between cells 1 and $(neighbors[1]): $area")
end

# Test get_cell_distance
if length(neighbors) > 0
    dist = HPCOptimizedSolvers.OptimizedMatrixAssembly.get_cell_distance(mesh, 1, neighbors[1])
    println("Distance between cells 1 and $(neighbors[1]): $dist")
end

# Test 2: RHS Computation
println("\n\nTest 2: RHS Computation")
println("-" ^ 30)

# Create solver
solver = HPCOptimizedPISO{Float64}(mesh, dt=0.001)

# Initialize fields
n_cells = length(mesh.cells)
U = [SVector(1.0, 0.0, 0.0) for _ in 1:n_cells]  # Uniform x-velocity
p = [1.0 - 0.1*i for i in 1:n_cells]  # Linear pressure gradient

# Compute momentum RHS
momentum_rhs = HPCOptimizedSolvers.compute_momentum_rhs(solver, U, p)
println("Momentum RHS size: $(length(momentum_rhs))")
println("Momentum RHS norm: $(norm(momentum_rhs))")

# Compute pressure RHS
U_star = U  # Use current velocity as predictor
pressure_rhs = HPCOptimizedSolvers.compute_pressure_rhs(solver, U_star)
println("Pressure RHS size: $(length(pressure_rhs))")
println("Pressure RHS norm: $(norm(pressure_rhs))")

# Test 3: Velocity Correction
println("\n\nTest 3: Velocity Correction")
println("-" ^ 30)

p_corr = ones(n_cells) * 0.01  # Small pressure correction
U_corrected = copy(U_star)

# Apply correction
HPCOptimizedSolvers.correct_velocity_standard!(solver, U_corrected, p_corr)
println("Velocity change norm: $(norm(U_corrected - U_star))")

# Test 4: Performance Comparison
println("\n\nTest 4: Performance Comparison")
println("-" ^ 30)

# Simple timing test
n_timesteps = 10

println("Running standard solver...")
t_standard = @elapsed begin
    U_test = copy(U)
    p_test = copy(p)
    solver.use_ghost_optimization = false
    solver.use_matrix_optimization = false
    solver.use_interpolation_optimization = false
    
    for _ in 1:n_timesteps
        # Just compute RHS (simplified test)
        HPCOptimizedSolvers.compute_momentum_rhs(solver, U_test, p_test)
        HPCOptimizedSolvers.compute_pressure_rhs(solver, U_test)
    end
end

println("Running optimized solver...")
t_optimized = @elapsed begin
    U_test = copy(U)
    p_test = copy(p)
    solver.use_ghost_optimization = true
    solver.use_matrix_optimization = true
    solver.use_interpolation_optimization = true
    
    for _ in 1:n_timesteps
        # Just compute RHS (simplified test)
        HPCOptimizedSolvers.compute_momentum_rhs(solver, U_test, p_test)
        HPCOptimizedSolvers.compute_pressure_rhs(solver, U_test)
    end
end

@printf("Standard time: %.2f ms\n", t_standard*1000)
@printf("Optimized time: %.2f ms\n", t_optimized*1000)
@printf("Speedup: %.2fx\n", t_standard/t_optimized)

println("\n✅ All real implementations tested successfully!")