#!/usr/bin/env julia

"""
Test Gradient Accuracy with Multiple Cells

Create a proper test mesh with multiple cells and verify gradient accuracy.
"""

println("🎯 Testing Gradient Accuracy")
println("=" ^ 30)

# Load modules
include("src/Core/CFDCore.jl")
using .CFDCore

include("src/Utilities/UnstructuredMeshIO.jl")
using .UnstructuredMeshIO

include("src/Utilities/UnstructuredNumerics.jl")
using .UnstructuredNumerics

using LinearAlgebra

# Create a test mesh with multiple cells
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

test_file = "accuracy_test.msh"
open(test_file, "w") do f
    write(f, test_msh_content)
end

# Read the mesh
mesh = read_gmsh(test_file)
rm(test_file)

println("   ✅ Mesh loaded: $(length(mesh.cells)) cells, $(length(mesh.faces)) faces")

# Display mesh information
println("\n📐 Mesh Details:")
for (i, cell) in enumerate(mesh.cells)
    println("   Cell $i: center = $(cell.center), volume = $(cell.volume)")
end

# Test 1: Linear field f(x,y) = 2x + 3y + 1 (expected gradient: [2, 3])
println("\n🧪 Test 1: Linear Field f(x,y) = 2x + 3y + 1")
println("   Expected gradient: [2.0, 3.0]")

# Create linear field
linear_field = ScalarField("linear_field", mesh; init_value=0.0)
for (i, cell) in enumerate(mesh.cells)
    x, y = cell.center[1], cell.center[2]
    linear_field.data[i] = 2.0 * x + 3.0 * y + 1.0
    println("   Cell $i: center = [$x, $y], field = $(linear_field.data[i])")
end

# Calculate gradients using both methods
println("\n📊 Gradient Results:")

# Least squares gradient
try
    ls_grad = LeastSquaresGradient(mesh)
    ls_result = calculate_gradient(ls_grad, linear_field)
    
    println("   Least Squares Gradient:")
    total_error = 0.0
    for (i, grad) in enumerate(ls_result.data)
        error = norm(grad - [2.0, 3.0])
        total_error += error
        println("      Cell $i: $grad (error: $(round(error, digits=6)))")
    end
    avg_error = total_error / length(ls_result.data)
    println("      Average error: $(round(avg_error, digits=6))")
    
    if avg_error < 1e-10
        println("      ✅ EXCELLENT: Machine precision accuracy!")
    elseif avg_error < 1e-6
        println("      ✅ GOOD: High accuracy achieved")
    else
        println("      ⚠️  Accuracy needs improvement")
    end
    
catch e
    println("   ❌ Least squares failed: $e")
end

# Green-Gauss gradient
try
    gg_result = green_gauss_gradient(mesh, linear_field)
    
    println("\n   Green-Gauss Gradient:")
    total_error = 0.0
    for (i, grad) in enumerate(gg_result.data)
        error = norm(grad - [2.0, 3.0])
        total_error += error
        println("      Cell $i: $grad (error: $(round(error, digits=6)))")
    end
    avg_error = total_error / length(gg_result.data)
    println("      Average error: $(round(avg_error, digits=6))")
    
    if avg_error < 1e-10
        println("      ✅ EXCELLENT: Machine precision accuracy!")
    elseif avg_error < 1e-6
        println("      ✅ GOOD: High accuracy achieved")
    else
        println("      ⚠️  Accuracy needs improvement")
    end
    
catch e
    println("   ❌ Green-Gauss failed: $e")
end

# Test 2: Quadratic field f(x,y) = x² + y² (expected gradient: [2x, 2y])
println("\n🧪 Test 2: Quadratic Field f(x,y) = x² + y²")

quadratic_field = ScalarField("quadratic_field", mesh; init_value=0.0)
for (i, cell) in enumerate(mesh.cells)
    x, y = cell.center[1], cell.center[2]
    quadratic_field.data[i] = x^2 + y^2
    expected_grad = [2*x, 2*y]
    println("   Cell $i: center = [$x, $y], field = $(quadratic_field.data[i]), expected grad = $expected_grad")
end

# Test least squares on quadratic field
println("\n📊 Quadratic Field Results:")
try
    ls_grad = LeastSquaresGradient(mesh)
    ls_result = calculate_gradient(ls_grad, quadratic_field)
    
    println("   Least Squares Gradient:")
    total_error = 0.0
    for (i, grad) in enumerate(ls_result.data)
        x, y = mesh.cells[i].center[1], mesh.cells[i].center[2]
        expected_grad = [2*x, 2*y]
        error = norm(grad - expected_grad)
        total_error += error
        println("      Cell $i: computed = $grad, expected = $expected_grad (error: $(round(error, digits=6)))")
    end
    avg_error = total_error / length(ls_result.data)
    println("      Average error: $(round(avg_error, digits=6))")
    
    if avg_error < 1e-6
        println("      ✅ GOOD: Acceptable accuracy for quadratic field")
    else
        println("      ⚠️  Quadratic accuracy needs improvement")
    end
    
catch e
    println("   ❌ Quadratic test failed: $e")
end

println("\n🎯 Gradient Accuracy Test Complete!")
println("   Linear fields should achieve machine precision")
println("   Quadratic fields test second-order accuracy")