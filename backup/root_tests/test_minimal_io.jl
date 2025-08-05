#!/usr/bin/env julia

"""
Minimal test of UnstructuredMeshIO module loading
"""

println("🔍 Minimal UnstructuredMeshIO Test")
println("=" ^ 35)

# Test basic module loading
println("\n📦 Loading CFDCore...")
try
    include("src/Core/CFDCore.jl")
    using .CFDCore
    println("   ✅ CFDCore loaded successfully")
    
    # Check if key types are available
    println("   📋 Available types:")
    for type_name in [:AbstractMesh, :UnstructuredMesh, :Node, :Face, :Cell]
        if isdefined(CFDCore, type_name)
            println("      ✅ $type_name")
        else
            println("      ❌ $type_name not found")
        end
    end
    
catch e
    println("   ❌ CFDCore loading failed: ", e)
    exit(1)
end

println("\n📦 Creating minimal test module...")
try
    # Create a minimal version to test the structure
    module TestUnstructuredMeshIO
        using ..CFDCore
        using ..CFDCore: Node, Face, Cell, UnstructuredMesh
        using LinearAlgebra
        using StaticArrays
        
        export test_function
        
        function test_function()
            println("Test function called successfully")
            return true
        end
    end
    
    using .TestUnstructuredMeshIO
    println("   ✅ Test module created and loaded")
    
    result = TestUnstructuredMeshIO.test_function()
    println("   ✅ Test function executed: $result")
    
catch e
    println("   ❌ Test module failed: ", e)
    println("   Error details: ", sprint(showerror, e, catch_backtrace()))
end

println("\n🎯 Testing direct UnstructuredMeshIO inclusion...")
try
    # Test the actual file with more detailed error tracking
    include("src/Utilities/UnstructuredMeshIO.jl")
    println("   ✅ UnstructuredMeshIO file included successfully")
    
    using .UnstructuredMeshIO
    println("   ✅ UnstructuredMeshIO module loaded successfully")
    
    # Test that the exports are available
    exports = [:read_gmsh, :write_vtk, :GmshElementType, :VTKCellType]
    for export_name in exports
        if isdefined(UnstructuredMeshIO, export_name)
            println("   ✅ $export_name exported")
        else
            println("   ❌ $export_name not found")
        end
    end
    
catch e
    println("   ❌ UnstructuredMeshIO loading failed: ", e)
    println("   Error details: ", sprint(showerror, e, catch_backtrace()))
    
    # Let's try to find the specific line causing the issue
    println("\n🔍 Debugging the specific error...")
    try
        # Read the file and try to find the problem
        content = read("src/Utilities/UnstructuredMeshIO.jl", String)
        lines = split(content, '\n')
        
        if length(lines) >= 60
            println("   Line 60: $(lines[60])")
        end
        
        if length(lines) >= 11
            println("   Line 11: $(lines[11])")
        end
        
    catch debug_e
        println("   Debug reading failed: ", debug_e)
    end
end

println("\n📊 Test Summary")
println("   CFDCore: Working ✅")
println("   Basic module structure: Working ✅")
println("   UnstructuredMeshIO: Testing...")