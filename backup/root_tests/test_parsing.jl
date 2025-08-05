#!/usr/bin/env julia

"""
Test Gmsh element parsing
"""

# Test the parsing logic for different element lines
test_lines = [
    "1 15 2 1 1 1",         # Point: elem_id=1, type=15, num_tags=2, tags=[1,1], nodes=[1]
    "5 1 2 1 1 1 2",        # Line: elem_id=5, type=1, num_tags=2, tags=[1,1], nodes=[1,2] 
    "6 2 2 0 1 1 2 3 4"     # Triangle: elem_id=6, type=2, num_tags=2, tags=[0,1], nodes=[1,2,3,4]
]

println("🔍 Testing Gmsh Element Parsing")
println("=" ^ 40)

for (i, line) in enumerate(test_lines)
    println("\nTest $i: \"$line\"")
    
    parts = split(line)
    println("   Parts: $parts")
    println("   Length: $(length(parts))")
    
    elem_id = parse(Int, parts[1])
    elem_type_int = parse(Int, parts[2])
    num_tags = parse(Int, parts[3])
    
    println("   Element ID: $elem_id")
    println("   Element type: $elem_type_int")
    println("   Number of tags: $num_tags")
    
    # Read tags
    tags = [parse(Int, parts[4+j]) for j in 0:(num_tags-1)]
    println("   Tags: $tags")
    
    # Calculate node start position
    node_start = 4 + num_tags
    println("   Node start position: $node_start")
    println("   Available parts from position $node_start: $(parts[node_start:end])")
    
    # Test various indexing approaches
    if length(parts) > node_start
        try
            approach1 = [parse(Int, parts[j]) for j in (node_start+1):length(parts)]
            println("   Approach 1 (node_start+1:end): $approach1")
        catch e
            println("   Approach 1 failed: $e")
        end
        
        try
            approach2 = [parse(Int, parts[j]) for j in (node_start):length(parts)]
            println("   Approach 2 (node_start:end): $approach2")
        catch e
            println("   Approach 2 failed: $e")
        end
        
        try
            approach3 = [parse(Int, parts[j]) for j in (4+num_tags+1):length(parts)]
            println("   Approach 3 (4+num_tags+1:end): $approach3")
        catch e
            println("   Approach 3 failed: $e")
        end
        
        try
            approach4 = [parse(Int, parts[j]) for j in (3+num_tags+1):length(parts)]
            println("   Approach 4 (3+num_tags+1:end): $approach4")
        catch e
            println("   Approach 4 failed: $e")
        end
    end
    
    println("   Expected:")
    if i == 1
        println("      Nodes: [1]")
    elseif i == 2
        println("      Nodes: [1, 2]")
    elseif i == 3
        println("      Nodes: [1, 2, 3, 4]")
    end
end