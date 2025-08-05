#!/usr/bin/env julia

"""
Direct test of UnstructuredMeshIO file
"""

println("🔍 Direct UnstructuredMeshIO Test")
println("=" ^ 32)

# Load CFDCore first
println("\n📦 Loading CFDCore...")
include("src/Core/CFDCore.jl")
using .CFDCore
println("   ✅ CFDCore loaded")

# Try to include and parse the UnstructuredMeshIO file
println("\n📦 Testing UnstructuredMeshIO file...")
try
    # Check if file exists
    io_file = "src/Utilities/UnstructuredMeshIO.jl"
    if !isfile(io_file)
        println("   ❌ File not found: $io_file")
        exit(1)
    end
    
    println("   📄 File exists: $io_file")
    
    # Try to parse without executing
    code = read(io_file, String)
    println("   📊 File size: $(length(code)) characters")
    
    # Try to include the file
    include(io_file)
    println("   ✅ File included successfully")
    
    # Try to use the module
    using .UnstructuredMeshIO
    println("   ✅ Module loaded successfully")
    
    # Test basic functionality
    if isdefined(UnstructuredMeshIO, :read_gmsh)
        println("   ✅ read_gmsh function available")
    else
        println("   ❌ read_gmsh function not found")
    end
    
    if isdefined(UnstructuredMeshIO, :write_vtk)
        println("   ✅ write_vtk function available")
    else
        println("   ❌ write_vtk function not found")
    end
    
    println("\n🎉 UnstructuredMeshIO module is working!")
    
catch e
    println("   ❌ Failed: ", e)
    println("   Error type: ", typeof(e))
    
    if isa(e, LoadError)
        println("   File: ", e.file)
        println("   Line: ", e.line)
        println("   Error: ", e.error)
    end
    
    println("\n   Full backtrace:")
    println(sprint(showerror, e, catch_backtrace()))
end