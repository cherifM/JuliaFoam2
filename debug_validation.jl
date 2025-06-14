#!/usr/bin/env julia

"""
Debug Validation Issues

Identify and fix the specific issues causing the integration test failures.
"""

println("🔍 Debugging Validation Issues")
println("=" ^ 32)

# Load modules
include("src/Core/CFDCore.jl")
using .CFDCore

include("src/Utilities/UnstructuredMeshIO.jl")
using .UnstructuredMeshIO

include("src/Utilities/UnstructuredNumerics.jl") 
using .UnstructuredNumerics

# Create a simple test mesh
test_msh_content = """
\$MeshFormat
2.2 0 8
\$EndMeshFormat
\$Nodes
4
1 0.0 0.0 0.0
2 1.0 0.0 0.0
3 1.0 1.0 0.0
4 0.0 1.0 0.0
\$EndNodes
\$Elements
5
1 1 2 1 1 1 2
2 1 2 1 1 2 3
3 1 2 1 1 3 4
4 1 2 1 1 4 1
5 2 2 0 1 1 2 3
\$EndElements
"""

test_file = "debug_mesh.msh"
open(test_file, "w") do f
    write(f, test_msh_content)
end

# Read the mesh
println("\n📄 Reading test mesh...")
mesh = read_gmsh(test_file)
rm(test_file)

println("   ✅ Mesh loaded: $(length(mesh.cells)) cells, $(length(mesh.faces)) faces")

# Debug 1: Check cell centers and their types
println("\n🔍 Debug 1: Cell Centers")
for (i, cell) in enumerate(mesh.cells)
    println("   Cell $i center: $(cell.center) (type: $(typeof(cell.center)))")
    println("   Cell $i center length: $(length(cell.center))")
    try
        println("   Cell $i center[1]: $(cell.center[1])")
        println("   Cell $i center[2]: $(cell.center[2])")
        # This should fail for 2D
        if length(cell.center) >= 3
            println("   Cell $i center[3]: $(cell.center[3])")
        else
            println("   Cell $i has no z-coordinate (2D)")
        end
    catch e
        println("   ❌ Error accessing cell center: $e")
    end
end

# Debug 2: Test analytical function evaluation
println("\n🔍 Debug 2: Analytical Function Evaluation")
test_linear_func(coords) = 2.0 * coords[1] + 3.0 * coords[2] + 1.0

for (i, cell) in enumerate(mesh.cells)
    try
        center = cell.center
        println("   Cell $i center: $center")
        
        value = test_linear_func(center)
        println("   Cell $i analytical value: $value")
        
    catch e
        println("   ❌ Error evaluating analytical function: $e")
    end
end

# Debug 3: Test gradient calculation directly
println("\n🔍 Debug 3: Gradient Calculation")
try
    # Create a simple field
    field = ScalarField("test", mesh; init_value=1.0)
    
    # Set linear values: f = x + y
    for (i, cell) in enumerate(mesh.cells)
        field.data[i] = cell.center[1] + cell.center[2]
        println("   Cell $i: center=$(cell.center), field=$(field.data[i])")
    end
    
    # Test least squares gradient
    println("\n   Testing least squares gradient...")
    ls_grad = LeastSquaresGradient(mesh)
    gradient_result = calculate_gradient(ls_grad, field)
    
    println("   ✅ Gradient calculated successfully")
    for (i, grad) in enumerate(gradient_result.data)
        println("   Cell $i gradient: $grad (expected: [1.0, 1.0])")
    end
    
catch e
    println("   ❌ Gradient calculation failed: $e")
    println("   Backtrace:")
    for line in split(sprint(showerror, e, catch_backtrace()), '\n')
        println("      $line")
    end
end

println("\n🎯 Debug Complete!")