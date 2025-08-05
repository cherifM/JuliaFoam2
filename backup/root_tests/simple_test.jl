#!/usr/bin/env julia

"""
Simple test of fixed UnstructuredMeshIO parsing
"""

println("🔍 Simple UnstructuredMeshIO Test")
println("=" ^ 35)

# Load modules
include("src/Core/CFDCore.jl")
using .CFDCore

include("src/Utilities/UnstructuredMeshIO.jl")
using .UnstructuredMeshIO

# Test the mesh reading with our corrected test file
try
    println("\n📄 Testing mesh reading...")
    mesh = UnstructuredMeshIO.read_gmsh("correct_test.msh")
    
    println("   ✅ Mesh read successfully!")
    println("   📊 Mesh statistics:")
    println("      - Nodes: $(length(mesh.nodes))")
    println("      - Cells: $(length(mesh.cells))")
    println("      - Faces: $(length(mesh.faces))")
    println("      - Boundaries: $(length(mesh.boundaries))")
    
    # Check if the mesh makes sense
    if length(mesh.cells) == 1 && length(mesh.nodes) == 4
        println("   ✅ Correct topology detected")
        
        # Check the single cell
        cell = mesh.cells[1]
        println("      - Cell nodes: $(cell.nodes)")
        println("      - Cell center: $(cell.center)")
        println("      - Cell volume: $(cell.volume)")
        
        if length(cell.nodes) == 3
            println("   ✅ Triangle cell parsed correctly")
        else
            println("   ⚠️  Unexpected cell type: $(length(cell.nodes)) nodes")
        end
        
    else
        println("   ⚠️  Unexpected mesh topology")
    end
    
catch e
    println("   ❌ Test failed: $e")
    println("   Error details:")
    println(sprint(showerror, e, catch_backtrace()))
end