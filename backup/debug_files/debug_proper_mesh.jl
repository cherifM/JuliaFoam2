#!/usr/bin/env julia

"""
Debug with Proper Mesh Having Internal Connectivity

Create a mesh where cells have proper internal neighbors for gradient calculation.
"""

println("🔍 Debugging with Proper Internal Connectivity")
println("=" ^ 47)

# Load modules
include("src/Core/CFDCore.jl")
using .CFDCore

include("src/Utilities/UnstructuredMeshIO.jl")
using .UnstructuredMeshIO

include("src/Utilities/UnstructuredNumerics.jl")
using .UnstructuredNumerics

using LinearAlgebra

# Create a 2x2 square mesh with 4 triangular cells that share internal faces
test_msh_content = """
\$MeshFormat
2.2 0 8
\$EndMeshFormat
\$Nodes
9
1 0.0 0.0 0.0
2 0.5 0.0 0.0
3 1.0 0.0 0.0
4 0.0 0.5 0.0
5 0.5 0.5 0.0
6 1.0 0.5 0.0
7 0.0 1.0 0.0
8 0.5 1.0 0.0
9 1.0 1.0 0.0
\$EndNodes
\$Elements
12
1 1 2 1 1 1 2
2 1 2 1 1 2 3
3 1 2 1 1 3 6
4 1 2 1 1 6 9
5 1 2 1 1 9 8
6 1 2 1 1 8 7
7 1 2 1 1 7 4
8 1 2 1 1 4 1
9 2 2 0 1 1 2 5
10 2 2 0 1 2 3 5
11 2 2 0 1 3 6 5
12 2 2 0 1 1 5 4
\$EndElements
"""

test_file = "proper_mesh.msh"
open(test_file, "w") do f
    write(f, test_msh_content)
end

mesh = read_gmsh(test_file)
rm(test_file)

println("   ✅ Mesh loaded: $(length(mesh.cells)) cells")

# Display mesh structure
println("\n📐 Mesh Structure:")
for (i, cell) in enumerate(mesh.cells)
    println("   Cell $i: center = $(cell.center), faces = $(cell.faces)")
end

println("\n🔗 Face Structure:")
for (i, face) in enumerate(mesh.faces)
    owner_neighbor = face.neighbor == -1 ? "boundary" : "cell $(face.neighbor)"
    println("   Face $i: owner = cell $(face.owner), neighbor = $owner_neighbor")
end

# Test the least squares operator construction
println("\n🔍 Testing Least Squares Operator:")

ls_grad = LeastSquaresGradient(mesh)

for (cell_idx, cell) in enumerate(mesh.cells)
    println("\n   Cell $cell_idx:")
    println("      Center: $(cell.center)")
    
    # Check neighbors
    neighbors = ls_grad.neighbors[cell_idx]
    println("      Neighbors: $neighbors")
    
    # Check distance vectors
    distances = ls_grad.distance_vectors[cell_idx]
    println("      Distance vectors: $distances")
    
    # Check least squares matrix
    ls_matrix = ls_grad.ls_matrices[cell_idx]
    println("      LS matrix size: $(size(ls_matrix))")
    
    if length(neighbors) >= 2
        println("      ✅ Sufficient neighbors for 2D gradient")
    else
        println("      ⚠️  Insufficient neighbors: $(length(neighbors))")
    end
end

# Test gradient calculation with linear field
println("\n🧪 Testing Linear Field Gradient:")

# Create field f = x + y (gradient should be [1, 1])
field = ScalarField("linear", mesh; init_value=0.0)
for (i, cell) in enumerate(mesh.cells)
    field.data[i] = cell.center[1] + cell.center[2]
    println("   Cell $i: center = $(cell.center), field = $(field.data[i])")
end

# Calculate gradients
try
    grad_field = calculate_gradient(ls_grad, field)
    
    println("\n📊 Gradient Results:")
    total_error = 0.0
    for (i, grad) in enumerate(grad_field.data)
        expected = [1.0, 1.0]
        error = norm(grad - expected)
        total_error += error
        println("   Cell $i: computed = $grad, expected = $expected, error = $(round(error, digits=8))")
    end
    
    avg_error = total_error / length(grad_field.data)
    println("\n🎯 Average error: $(round(avg_error, digits=8))")
    
    if avg_error < 1e-10
        println("   ✅ EXCELLENT: Machine precision accuracy!")
    elseif avg_error < 1e-6
        println("   ✅ GOOD: High accuracy achieved")
    else
        println("   ⚠️  Needs improvement")
    end
    
catch e
    println("\n❌ Gradient calculation failed: $e")
    println("Backtrace:")
    for line in split(sprint(showerror, e, catch_backtrace()), '\n')
        println("   $line")
    end
end

println("\n🎯 Proper Mesh Debug Complete!")