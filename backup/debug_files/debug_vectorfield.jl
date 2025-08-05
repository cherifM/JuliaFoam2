#!/usr/bin/env julia

"""
Debug VectorField Constructor

Test the VectorField constructor specifically to understand the issue.
"""

println("🔍 Debugging VectorField Constructor")
println("=" ^ 38)

# Load modules fresh
include("src/Core/CFDCore.jl")
using .CFDCore

include("src/Utilities/UnstructuredMeshIO.jl")
using .UnstructuredMeshIO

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

test_file = "debug_vf_mesh.msh"
open(test_file, "w") do f
    write(f, test_msh_content)
end

# Read the mesh
mesh = read_gmsh(test_file)
rm(test_file)

println("   ✅ Mesh loaded: $(length(mesh.cells)) cells")

# Test 1: Try creating a VectorField using the constructor
println("\n🔍 Test 1: VectorField Constructor")
try
    vf = VectorField("test_vector", mesh; init_value=0.0)
    println("   ✅ VectorField created successfully")
    println("   Field name: $(vf.name)")
    println("   Data type: $(typeof(vf.data))")
    println("   Data length: $(length(vf.data))")
    println("   First element: $(vf.data[1])")
    
catch e
    println("   ❌ VectorField creation failed: $e")
    println("   Backtrace:")
    for line in split(sprint(showerror, e, catch_backtrace()), '\n')
        println("      $line")
    end
end

# Test 2: Try creating a ScalarField (for comparison)
println("\n🔍 Test 2: ScalarField Constructor")
try
    sf = ScalarField("test_scalar", mesh; init_value=1.0)
    println("   ✅ ScalarField created successfully")
    println("   Field name: $(sf.name)")
    println("   Data type: $(typeof(sf.data))")
    println("   Data length: $(length(sf.data))")
    println("   First element: $(sf.data[1])")
    
catch e
    println("   ❌ ScalarField creation failed: $e")
end

# Test 3: Manual vector field creation
println("\n🔍 Test 3: Manual Vector Field Creation")
try
    using StaticArrays
    N = 2
    n_cells = length(mesh.cells)
    data = [SVector{N,Float64}(0.0, 0.0) for _ in 1:n_cells]
    
    println("   Data created: $(typeof(data))")
    println("   Data length: $(length(data))")
    println("   First element: $(data[1])")
    
    # Try the direct Field constructor
    vf_manual = Field(:manual_vector, mesh, data, Dict{String,AbstractBoundaryCondition}())
    println("   ✅ Manual vector field created successfully")
    println("   Field type: $(typeof(vf_manual))")
    
catch e
    println("   ❌ Manual vector field creation failed: $e")
    println("   Backtrace:")
    for line in split(sprint(showerror, e, catch_backtrace()), '\n')
        println("      $line")
    end
end

println("\n🎯 VectorField Debug Complete!")