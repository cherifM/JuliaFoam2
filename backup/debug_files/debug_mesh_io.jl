#!/usr/bin/env julia

"""
Debug UnstructuredMeshIO element processing
"""

println("🔍 Debug UnstructuredMeshIO Element Processing")
println("=" ^ 50)

# Load modules (ensure fresh reload)
Base.loaded_modules_order = []; 
Base.loaded_modules = Dict();
include("src/Core/CFDCore.jl")
using .CFDCore

include("src/Utilities/UnstructuredMeshIO.jl")
using .UnstructuredMeshIO

# Read and analyze the test mesh step by step
filename = "correct_test.msh"
println("\n📄 Analyzing mesh file: $filename")

# Initialize data structures
nodes_data = Vector{Tuple{Int, Float64, Float64, Float64}}()
elements_data = Vector{Tuple{Int, GmshElementType, Vector{Int}, Vector{Int}}}()
physical_groups = Dict{Int, String}()

open(filename, "r") do file
    line_number = 0
    
    while !eof(file)
        line = strip(readline(file))
        line_number += 1
        
        if line == "\$Nodes"
            # Read node coordinates
            num_nodes = parse(Int, strip(readline(file)))
            line_number += 1
            
            println("   📍 Reading $num_nodes nodes...")
            
            for i in 1:num_nodes
                node_line = strip(readline(file))
                line_number += 1
                
                parts = split(node_line)
                node_id = parse(Int, parts[1])
                x = parse(Float64, parts[2])
                y = parse(Float64, parts[3])
                z = parse(Float64, parts[4])
                
                push!(nodes_data, (node_id, x, y, z))
                println("      Node $node_id: ($x, $y, $z)")
            end
            
            # Read $EndNodes
            end_line = strip(readline(file))
            line_number += 1
            
        elseif line == "\$Elements"
            # Read elements
            num_elements = parse(Int, strip(readline(file)))
            line_number += 1
            
            println("   🔷 Reading $num_elements elements...")
            
            for i in 1:num_elements
                elem_line = strip(readline(file))
                line_number += 1
                
                parts = split(elem_line)
                elem_id = parse(Int, parts[1])
                elem_type_int = parse(Int, parts[2])
                num_tags = parse(Int, parts[3])
                
                # Convert to enum
                elem_type = try
                    GmshElementType(elem_type_int)
                catch
                    println("      ❌ Unsupported element type $elem_type_int")
                    continue
                end
                
                # Read tags
                tags = [parse(Int, parts[4+j]) for j in 0:(num_tags-1)]
                
                # Read node connectivity
                node_start = 4 + num_tags
                nodes = [parse(Int, parts[node_start+j]) for j in 1:(length(parts)-node_start)]
                
                push!(elements_data, (elem_id, elem_type, tags, nodes))
                println("      Element $elem_id: Type $elem_type ($(Int(elem_type))), Nodes: $nodes, Tags: $tags")
            end
            
            # Read $EndElements  
            end_line = strip(readline(file))
            line_number += 1
        end
    end
end

println("\n🔍 Element Classification:")

# Separate volume elements from boundary elements
volume_elements = []
boundary_elements = []

function is_volume_element_local(elem_type, N::Int)
    if N == 2
        return elem_type in [UnstructuredMeshIO.TRIANGLE, UnstructuredMeshIO.QUADRILATERAL]
    elseif N == 3
        return elem_type in [UnstructuredMeshIO.TETRAHEDRON, UnstructuredMeshIO.HEXAHEDRON, UnstructuredMeshIO.PRISM, UnstructuredMeshIO.PYRAMID]
    else
        return false
    end
end

for (elem_id, elem_type, tags, elem_nodes) in elements_data
    N = 2  # Assume 2D mesh
    if is_volume_element_local(elem_type, N)
        push!(volume_elements, (elem_id, elem_type, tags, elem_nodes))
        println("   Volume: Element $elem_id, Type $elem_type, Nodes: $elem_nodes")
    else
        push!(boundary_elements, (elem_id, elem_type, tags, elem_nodes))
        println("   Boundary: Element $elem_id, Type $elem_type, Nodes: $elem_nodes")
    end
end

println("\n📊 Summary:")
println("   Volume elements: $(length(volume_elements))")
println("   Boundary elements: $(length(boundary_elements))")

println("\n🔍 Boundary Element Processing:")
for (elem_id, elem_type, tags, elem_nodes) in boundary_elements
    println("   Processing element $elem_id:")
    println("      Type: $elem_type ($(Int(elem_type)))")
    println("      Node count: $(length(elem_nodes))")
    println("      Nodes: $elem_nodes")
    
    if elem_type == UnstructuredMeshIO.POINT
        println("      ✅ POINT element - will be skipped")
    elseif elem_type == UnstructuredMeshIO.LINE
        println("      ✅ LINE element - should work")
    else
        println("      ⚠️  Other element type")
    end
end