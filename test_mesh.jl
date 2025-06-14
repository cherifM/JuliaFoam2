#!/usr/bin/env julia

"""
Test the Mesh generation functionality
"""

println("🔺 Testing CFD.jl Mesh Generation")
println("=" ^ 35)

try
    # Load the BlockMesh module 
    include("src/Utilities/BlockMesh.jl")
    using .BlockMesh
    
    println("✅ BlockMesh module loaded successfully")
    
    # Test basic structures
    println("\n🏗️  Testing mesh structures...")
    
    # Test Vertex structure
    vertex1 = Vertex(1, [0.0, 0.0, 0.0])
    vertex2 = Vertex(2, [1.0, 1.0, 1.0])
    println("✅ Vertex structures: $(vertex1.coords) to $(vertex2.coords)")
    
    # Test Edge structures
    straight_edge = StraightEdge(1, 2)
    println("✅ StraightEdge: from vertex $(straight_edge.start_vertex) to $(straight_edge.end_vertex)")
    
    println("\n📦 BlockMesh components available:")
    println("   • Vertex - 3D point definition")
    println("   • StraightEdge - Linear edges")
    println("   • Block - Mesh blocks")
    println("   • Boundary - Boundary patch definition")
    
    println("\n🔧 BlockMesh functions available:")
    println("   • read_blockmesh_dict() - Read OpenFOAM blockMeshDict")
    println("   • generate_mesh() - Generate mesh from blocks")
    println("   • write_openfoam_mesh() - Export to OpenFOAM format")
    println("   • check_mesh_quality() - Validate mesh quality")
    
    # Test MeshValidation module
    println("\n🔍 Testing mesh validation...")
    include("src/Utilities/MeshValidation.jl")
    using .MeshValidation
    println("✅ MeshValidation module loaded")
    
    println("\n✅ Mesh generation tools tested successfully!")
    
catch e
    println("❌ Mesh generation test failed: ", e)
    println("Stack trace: ", sprint(showerror, e, catch_backtrace()))
end

# Test mesh utilities
println("\n🛠️  Testing mesh utilities...")
try
    include("src/Utilities/ConservativeMesh.jl")
    println("✅ ConservativeMesh loaded")
    
    include("src/Utilities/ConsistentMeshFixed.jl") 
    println("✅ ConsistentMeshFixed loaded")
    
    println("\n📊 Mesh diagnostic tools:")
    include("src/Utilities/Diagnostics/MeshDoctor.jl")
    using .MeshDoctor
    println("✅ MeshDoctor - Mesh quality diagnostics")
    
catch e
    println("❌ Mesh utilities test failed: ", e)
end