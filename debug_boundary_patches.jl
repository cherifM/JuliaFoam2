#!/usr/bin/env julia

"""
Debug Boundary Patches - Check actual patch names being created
"""

using Pkg
Pkg.activate(".")

using CFD.Utilities.BlockMesh
using CFD.CFDCore
using Printf

println("🔍 Debugging Boundary Patch Names")
println("="^50)

function debug_boundary_patches()
    println("\n1. Creating BlockMeshDict...")
    
    # Create a simple unit cube mesh
    block_dict = BlockMesh.create_unit_cube_dict(4, 4, 4)
    
    println("✅ BlockMeshDict created")
    println("   Number of boundaries defined: $(length(block_dict.boundaries))")
    
    println("\n2. Examining boundary definitions in BlockMeshDict:")
    for (i, boundary) in enumerate(block_dict.boundaries)
        println("   Boundary $i:")
        println("     Name: '$(boundary.name)'")
        println("     Type: '$(boundary.type)'")
        println("     Faces: $(length(boundary.faces)) face groups")
        for (j, face_group) in enumerate(boundary.faces)
            println("       Face group $j: vertices $(face_group)")
        end
    end
    
    println("\n3. Generating mesh from BlockMeshDict...")
    mesh = BlockMesh.generate_mesh(block_dict)
    
    println("✅ Mesh generated")
    println("   Total cells: $(length(mesh.cells))")
    println("   Total faces: $(length(mesh.faces))")
    println("   Boundary faces: $(count(f -> f.boundary, mesh.faces))")
    
    println("\n4. Examining mesh boundaries dictionary:")
    println("   Number of boundary patches in mesh: $(length(mesh.boundaries))")
    
    for (patch_name, face_ids) in mesh.boundaries
        println("   Patch: '$(patch_name)'")
        println("     Face IDs: $(face_ids)")
        println("     Number of faces: $(length(face_ids))")
    end
    
    println("\n5. Checking face-to-patch association:")
    total_boundary_faces_in_patches = 0
    
    for (patch_name, face_ids) in mesh.boundaries
        valid_faces = 0
        invalid_faces = 0
        
        for face_id in face_ids
            face_index = face_id + 1  # Convert 0-based to 1-based
            if face_index <= length(mesh.faces)
                face = mesh.faces[face_index]
                if face.boundary
                    valid_faces += 1
                else
                    invalid_faces += 1
                end
            else
                invalid_faces += 1
            end
        end
        
        total_boundary_faces_in_patches += valid_faces
        
        println("   Patch '$(patch_name)': $(valid_faces) valid boundary faces, $(invalid_faces) invalid/internal faces")
    end
    
    actual_boundary_faces = count(f -> f.boundary, mesh.faces)
    
    println("\n6. Summary:")
    println("   Actual boundary faces in mesh: $(actual_boundary_faces)")
    println("   Boundary faces in patches: $(total_boundary_faces_in_patches)")
    println("   Unassigned boundary faces: $(actual_boundary_faces - total_boundary_faces_in_patches)")
    
    if actual_boundary_faces == total_boundary_faces_in_patches
        println("✅ All boundary faces are properly assigned to patches!")
    else
        println("❌ Some boundary faces are not assigned to patches!")
        
        # Find unassigned boundary faces
        assigned_face_ids = Set{Int}()
        for (patch_name, face_ids) in mesh.boundaries
            for face_id in face_ids
                push!(assigned_face_ids, face_id)
            end
        end
        
        println("\n7. Unassigned boundary faces:")
        unassigned_count = 0
        for (i, face) in enumerate(mesh.faces)
            face_id = i - 1  # Convert to 0-based
            if face.boundary && !(face_id in assigned_face_ids)
                unassigned_count += 1
                if unassigned_count <= 10  # Limit output
                    println("   Face $face_id (1-based: $i): nodes $(face.nodes), center $(face.center)")
                end
            end
        end
        
        if unassigned_count > 10
            println("   ... and $(unassigned_count - 10) more unassigned faces")
        end
    end
    
    return mesh, block_dict
end

# Run the debug
mesh, block_dict = debug_boundary_patches()

println("\n" * "="^50)
println("🔍 Debug completed!")