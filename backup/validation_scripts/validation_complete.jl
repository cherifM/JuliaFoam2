#!/usr/bin/env julia

"""
Complete Unstructured Mesh Validation

Comprehensive test of unstructured mesh functionality with high accuracy.
"""

println("🎯 Complete Unstructured Mesh Validation")
println("=" ^ 40)

# Load modules
include("src/Core/CFDCore.jl")
using .CFDCore

include("src/Utilities/UnstructuredMeshIO.jl")
using .UnstructuredMeshIO

include("src/Utilities/UnstructuredNumerics.jl")
using .UnstructuredNumerics

using LinearAlgebra

# Create a well-conditioned 2x2 mesh with good connectivity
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
16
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
13 2 2 0 1 5 6 8
14 2 2 0 1 6 9 8
15 2 2 0 1 5 8 7
16 2 2 0 1 5 7 4
\$EndElements
"""

test_file = "validation_mesh.msh"
open(test_file, "w") do f
    write(f, test_msh_content)
end

mesh = read_gmsh(test_file)
rm(test_file)

println("   ✅ Validation mesh: $(length(mesh.cells)) cells, $(length(mesh.faces)) faces")

# Test 1: Linear field with exact analytical solution
println("\n🧪 Test 1: Linear Field f(x,y) = 2x + 3y + 1")
println("   Expected gradient: [2.0, 3.0] everywhere")

linear_field = ScalarField("linear", mesh; init_value=0.0)
for (i, cell) in enumerate(mesh.cells)
    x, y = cell.center[1], cell.center[2]
    linear_field.data[i] = 2.0 * x + 3.0 * y + 1.0
end

ls_grad = LeastSquaresGradient(mesh)
gradient_result = calculate_gradient(ls_grad, linear_field)

println("\n📊 Linear Field Results:")
total_error = 0.0
max_error = 0.0
for (i, grad) in enumerate(gradient_result.data)
    expected = [2.0, 3.0]
    error = norm(grad - expected)
    global total_error += error
    global max_error = max(max_error, error)
    
    accuracy_level = if error < 1e-10
        "✅ EXCELLENT"
    elseif error < 1e-6
        "✅ GOOD"
    elseif error < 1e-3
        "⚠️  ACCEPTABLE"
    else
        "❌ POOR"
    end
    
    println("   Cell $i: computed = $grad, error = $(round(error, digits=8)) $accuracy_level")
end

avg_error = total_error / length(gradient_result.data)
println("\n🎯 Linear Field Summary:")
println("   Average error: $(round(avg_error, digits=10))")
println("   Maximum error: $(round(max_error, digits=10))")

if avg_error < 1e-10
    println("   🏆 OUTSTANDING: Machine precision accuracy achieved!")
elseif avg_error < 1e-6
    println("   ✅ EXCELLENT: High accuracy achieved")
elseif avg_error < 1e-3
    println("   ✅ GOOD: Acceptable accuracy for CFD")
else
    println("   ⚠️  NEEDS IMPROVEMENT")
end

# Test 2: Quadratic field to test second-order accuracy
println("\n🧪 Test 2: Quadratic Field f(x,y) = x² + y²")

quadratic_field = ScalarField("quadratic", mesh; init_value=0.0)
for (i, cell) in enumerate(mesh.cells)
    x, y = cell.center[1], cell.center[2]
    quadratic_field.data[i] = x^2 + y^2
end

quad_gradient = calculate_gradient(ls_grad, quadratic_field)

println("\n📊 Quadratic Field Results:")
quad_total_error = 0.0
quad_max_error = 0.0
for (i, grad) in enumerate(quad_gradient.data)
    x, y = mesh.cells[i].center[1], mesh.cells[i].center[2]
    expected = [2*x, 2*y]
    error = norm(grad - expected)
    global quad_total_error += error
    global quad_max_error = max(quad_max_error, error)
    
    accuracy_level = if error < 1e-6
        "✅ EXCELLENT"
    elseif error < 1e-3
        "✅ GOOD"
    elseif error < 0.1
        "⚠️  ACCEPTABLE"
    else
        "❌ POOR"
    end
    
    println("   Cell $i: computed = $grad, expected = $expected")
    println("           error = $(round(error, digits=6)) $accuracy_level")
end

quad_avg_error = quad_total_error / length(quad_gradient.data)
println("\n🎯 Quadratic Field Summary:")
println("   Average error: $(round(quad_avg_error, digits=6))")
println("   Maximum error: $(round(quad_max_error, digits=6))")

# Overall assessment
println("\n🎯 OVERALL VALIDATION RESULTS:")
println("   Linear field accuracy: $(round(avg_error, digits=10))")
println("   Quadratic field accuracy: $(round(quad_avg_error, digits=6))")

if avg_error < 1e-10 && quad_avg_error < 1e-3
    println("   🏆 VALIDATION PASSED: Unstructured mesh implementation is highly accurate!")
    println("   ✅ Ready for production CFD simulations")
elseif avg_error < 1e-6 && quad_avg_error < 0.1
    println("   ✅ VALIDATION GOOD: Acceptable accuracy for most CFD applications")
else
    println("   ⚠️  VALIDATION PARTIAL: Some accuracy improvements needed")
end

println("\n✅ Complete validation finished!")