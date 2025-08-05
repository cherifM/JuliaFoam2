#!/usr/bin/env julia

"""
Debug Least Squares Gradient Implementation

Investigate why gradients are coming out as [0,0].
"""

println("🔍 Debugging Least Squares Implementation")
println("=" ^ 44)

# Load modules
include("src/Core/CFDCore.jl")
using .CFDCore

include("src/Utilities/UnstructuredMeshIO.jl")
using .UnstructuredMeshIO

include("src/Utilities/UnstructuredNumerics.jl")
using .UnstructuredNumerics

using LinearAlgebra

# Create the same test mesh
test_msh_content = """
\$MeshFormat
2.2 0 8
\$EndMeshFormat
\$Nodes
6
1 0.0 0.0 0.0
2 1.0 0.0 0.0
3 1.0 1.0 0.0
4 0.0 1.0 0.0
5 0.5 0.0 0.0
6 0.5 0.5 0.0
\$EndNodes
\$Elements
8
1 1 2 1 1 1 5
2 1 2 1 1 5 2
3 1 2 1 1 2 3
4 1 2 1 1 3 4
5 1 2 1 1 4 1
6 2 2 0 1 1 5 6
7 2 2 0 1 5 2 6
8 2 2 0 1 2 3 6
\$EndElements
"""

test_file = "debug_ls.msh"
open(test_file, "w") do f
    write(f, test_msh_content)
end

mesh = read_gmsh(test_file)
rm(test_file)

println("   ✅ Mesh loaded: $(length(mesh.cells)) cells")

# Debug the least squares operator construction
println("\n🔍 Debugging Least Squares Operator Construction:")

ls_grad = LeastSquaresGradient(mesh)

for (cell_idx, cell) in enumerate(mesh.cells)
    println("\n   Cell $cell_idx:")
    println("      Center: $(cell.center)")
    println("      Faces: $(cell.faces)")
    
    # Check neighbors
    neighbors = ls_grad.neighbors[cell_idx]
    println("      Neighbors: $neighbors")
    
    # Check distance vectors
    distances = ls_grad.distance_vectors[cell_idx]
    println("      Distance vectors: $distances")
    
    # Check weights
    weights = ls_grad.weights[cell_idx]
    println("      Weights: $weights")
    
    # Check least squares matrix
    ls_matrix = ls_grad.ls_matrices[cell_idx]
    println("      LS matrix size: $(size(ls_matrix))")
    println("      LS matrix: $ls_matrix")
    
    if length(neighbors) == 0
        println("      ⚠️  NO NEIGHBORS FOUND!")
    elseif length(neighbors) < 2
        println("      ⚠️  Insufficient neighbors for 2D gradient (need ≥2, have $(length(neighbors)))")
    end
end

# Test gradient calculation step by step
println("\n🔍 Testing Gradient Calculation Step by Step:")

# Create a simple linear field
field = ScalarField("test", mesh; init_value=0.0)
for (i, cell) in enumerate(mesh.cells)
    field.data[i] = cell.center[1] + cell.center[2]  # f = x + y, so ∇f should be [1, 1]
    println("   Cell $i: center = $(cell.center), field = $(field.data[i])")
end

println("\n🧮 Expected gradient: [1.0, 1.0] everywhere")

# Manual gradient calculation
println("\n📊 Manual Gradient Calculation:")
for cell_idx in 1:length(mesh.cells)
    println("\n   Cell $cell_idx:")
    
    cell_neighbors = ls_grad.neighbors[cell_idx]
    cell_weights = ls_grad.weights[cell_idx]
    ls_matrix = ls_grad.ls_matrices[cell_idx]
    
    println("      Neighbors: $cell_neighbors")
    println("      LS matrix: $ls_matrix")
    
    # Build right-hand side vector
    num_neighbors = length(cell_neighbors)
    b = zeros(Float64, num_neighbors)
    cell_value = field.data[cell_idx]
    
    println("      Cell value: $cell_value")
    
    for (i, neighbor_idx) in enumerate(cell_neighbors)
        if neighbor_idx > 0
            neighbor_value = field.data[neighbor_idx]
            b[i] = sqrt(cell_weights[i]) * (neighbor_value - cell_value)
            println("      Neighbor $neighbor_idx: value = $neighbor_value, diff = $(neighbor_value - cell_value), weighted = $(b[i])")
        else
            b[i] = 0.0
            println("      Boundary neighbor: using 0.0")
        end
    end
    
    println("      Right-hand side vector b: $b")
    
    # Solve for gradient
    if size(ls_matrix, 2) == num_neighbors && size(ls_matrix, 1) >= 2
        grad_vec = ls_matrix * b
        println("      Gradient result: $grad_vec")
        println("      Expected: [1.0, 1.0]")
        println("      Error: $(norm(grad_vec - [1.0, 1.0]))")
    else
        println("      ⚠️  Matrix dimensions incorrect: $(size(ls_matrix)) vs neighbors: $num_neighbors")
    end
end

println("\n🎯 Debug Complete!")