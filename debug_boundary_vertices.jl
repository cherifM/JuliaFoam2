#!/usr/bin/env julia

"""
Debug Boundary Vertices - Check actual vertex mapping
"""

using Pkg
Pkg.activate(".")

using CFD.Utilities.BlockMesh
using CFD.CFDCore
using Printf

println("🔍 Debugging Boundary Vertex Mapping")
println("="^50)

function debug_boundary_vertices()
    println("\n1. Creating BlockMeshDict...")
    
    # Create a simple unit cube mesh (smaller for easier debugging)
    block_dict = BlockMesh.create_unit_cube_dict(2, 2, 2)
    
    println("✅ BlockMeshDict created")
    
    println("\n2. Expected boundary faces from BlockMeshDict:")
    for (i, boundary) in enumerate(block_dict.boundaries)
        println("   Boundary '$( boundary.name)':")
        for (j, face_vertices) in enumerate(boundary.faces)
            println("     Face $j: vertices $(face_vertices)")
        end
    end
    
    println("\n3. Generating mesh...")
    mesh = BlockMesh.generate_mesh(block_dict)
    
    println("✅ Mesh generated")
    println("   Total boundary faces: $(count(f -> f.boundary, mesh.faces))")
    
    println("\n4. Actual boundary face vertices in generated mesh:")
    boundary_face_count = 0
    for (i, face) in enumerate(mesh.faces)
        if face.boundary
            boundary_face_count += 1
            if boundary_face_count <= 20  # Limit output
                println("   Face $(i-1) (0-based): nodes $(face.nodes)")
            end
        end
    end
    
    if boundary_face_count > 20
        println("   ... and $(boundary_face_count - 20) more boundary faces")
    end
    
    println("\n5. Checking specific expected faces:")
    expected_faces = [
        ("inlet", [0, 4, 7, 3]),
        ("outlet", [1, 2, 6, 5]),
        ("walls bottom", [0, 1, 5, 4]),
        ("walls top", [3, 7, 6, 2]),
        ("walls front", [0, 3, 2, 1]),
        ("walls back", [4, 5, 6, 7])
    ]
    
    for (patch_name, expected_vertices) in expected_faces
        found = false
        expected_set = Set(expected_vertices)
        
        for (i, face) in enumerate(mesh.faces)
            if face.boundary && Set(face.nodes) == expected_set
                println("   ✅ Found $patch_name face: Face $(i-1) with vertices $(face.nodes)")
                found = true
                break
            end
        end
        
        if !found
            println("   ❌ NOT FOUND: $patch_name face with vertices $(expected_vertices)")
            
            # Look for similar faces
            println("      Similar faces (within 1-2 vertices):")
            for (i, face) in enumerate(mesh.faces)
                if face.boundary
                    face_set = Set(face.nodes)
                    intersection_size = length(intersect(face_set, expected_set))
                    if intersection_size >= length(expected_set) - 1  # At least n-1 vertices match
                        println("        Face $(i-1): vertices $(face.nodes) ($(intersection_size)/$(length(expected_set)) match)")
                    end
                end
            end
        end
    end
    
    return mesh, block_dict
end

# Run the debug
mesh, block_dict = debug_boundary_vertices()

println("\n" * "="^50)
println("🔍 Vertex mapping debug completed!")