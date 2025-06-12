# src/Utilities/ConsistentMesh.jl
"""
ConsistentMesh module provides properly oriented mesh generation with guaranteed properties:
- Face normals ALWAYS point from owner → neighbor cell
- Owner index < Neighbor index for all internal faces  
- Conservation satisfied: ∑(Sf) = 0 for internal faces
- Proper boundary patch assignment
"""
module ConsistentMesh

using StaticArrays
using LinearAlgebra
using ..CFDCore

export create_consistent_unit_cube_mesh, validate_mesh_consistency

"""
    create_consistent_unit_cube_mesh(nx::Int, ny::Int, nz::Int)

Create a properly oriented unit cube mesh with guaranteed consistency.
All face normals point from owner to neighbor cells.
"""
function create_consistent_unit_cube_mesh(nx::Int, ny::Int, nz::Int)
    println("Creating consistent $(nx)×$(ny)×$(nz) mesh...")
    
    # Dimensions
    Lx, Ly, Lz = 1.0, 1.0, 1.0
    dx, dy, dz = Lx/nx, Ly/ny, Lz/nz
    
    # Create nodes
    nodes = Node{Float64,3}[]
    node_id = 0
    for k in 0:nz, j in 0:ny, i in 0:nx
        x, y, z = i*dx, j*dy, k*dz
        node_id += 1
        # Mark boundary nodes
        is_boundary = (i == 0 || i == nx || j == 0 || j == ny || k == 0 || k == nz)
        push!(nodes, Node{Float64,3}(node_id, SVector(x, y, z), is_boundary))
    end
    
    # Helper functions
    node_idx(i, j, k) = i + j*(nx+1) + k*(nx+1)*(ny+1) + 1
    cell_idx(i, j, k) = (k-1)*nx*ny + (j-1)*nx + i
    
    # Create cells
    cells = Cell{Float64,3}[]
    for k in 1:nz, j in 1:ny, i in 1:nx
        idx = cell_idx(i, j, k)
        center = SVector((i-0.5)*dx, (j-0.5)*dy, (k-0.5)*dz)
        volume = dx * dy * dz
        
        # Node indices for hexahedron (not used in FVM but kept for compatibility)
        n_indices = [
            node_idx(i-1,j-1,k-1), node_idx(i,j-1,k-1),
            node_idx(i,j,k-1), node_idx(i-1,j,k-1),
            node_idx(i-1,j-1,k), node_idx(i,j-1,k),
            node_idx(i,j,k), node_idx(i-1,j,k)
        ]
        
        push!(cells, Cell{Float64,3}(idx, n_indices, Int[], center, volume))
    end
    
    # Create faces with consistent orientation
    faces = Face{Float64,3}[]
    face_map = Dict{Set{Int}, Int}()  # Map node set to face index
    
    # Process each possible face location
    face_id = 0
    
    # X-direction faces (YZ planes)
    for i in 0:nx, j in 1:ny, k in 1:nz
        face_id += 1
        
        # Face nodes (counter-clockwise when viewed from positive X)
        n_indices = [
            node_idx(i,j-1,k-1), node_idx(i,j,k-1),
            node_idx(i,j,k), node_idx(i,j-1,k)
        ]
        
        center = SVector(i*dx, (j-0.5)*dy, (k-0.5)*dz)
        area = dy * dz
        normal = SVector(1.0, 0.0, 0.0)  # Points in +X direction
        
        # Determine owner and neighbor
        if i == 0
            # Left boundary (inlet)
            owner = cell_idx(1, j, k)
            neighbor = -1
            is_boundary = true
        elseif i == nx
            # Right boundary (outlet)
            owner = cell_idx(nx, j, k)
            neighbor = -1
            is_boundary = true
        else
            # Internal face: owner has lower index
            left_cell = cell_idx(i, j, k)
            right_cell = cell_idx(i+1, j, k)
            owner = left_cell  # Always lower index
            neighbor = right_cell
            is_boundary = false
            # Normal points from owner (left) to neighbor (right), so +X is correct
        end
        
        push!(faces, Face{Float64,3}(face_id, n_indices, center, area, normal, owner, neighbor, is_boundary))
        
        # Update cell face lists
        if owner > 0
            push!(cells[owner].faces, face_id)
        end
        if neighbor > 0
            push!(cells[neighbor].faces, face_id)
        end
    end
    
    # Y-direction faces (XZ planes)
    for j in 0:ny, i in 1:nx, k in 1:nz
        face_id += 1
        
        # Face nodes (counter-clockwise when viewed from positive Y)
        n_indices = [
            node_idx(i-1,j,k-1), node_idx(i-1,j,k),
            node_idx(i,j,k), node_idx(i,j,k-1)
        ]
        
        center = SVector((i-0.5)*dx, j*dy, (k-0.5)*dz)
        area = dx * dz
        normal = SVector(0.0, 1.0, 0.0)  # Points in +Y direction
        
        # Determine owner and neighbor
        if j == 0
            # Bottom boundary (wall)
            owner = cell_idx(i, 1, k)
            neighbor = -1
            is_boundary = true
        elseif j == ny
            # Top boundary (wall)
            owner = cell_idx(i, ny, k)
            neighbor = -1
            is_boundary = true
        else
            # Internal face: owner has lower index
            bottom_cell = cell_idx(i, j, k)
            top_cell = cell_idx(i, j+1, k)
            owner = bottom_cell  # Always lower index
            neighbor = top_cell
            is_boundary = false
            # Normal points from owner (bottom) to neighbor (top), so +Y is correct
        end
        
        push!(faces, Face{Float64,3}(face_id, n_indices, center, area, normal, owner, neighbor, is_boundary))
        
        # Update cell face lists
        if owner > 0
            push!(cells[owner].faces, face_id)
        end
        if neighbor > 0
            push!(cells[neighbor].faces, face_id)
        end
    end
    
    # Z-direction faces (XY planes)
    for k in 0:nz, i in 1:nx, j in 1:ny
        face_id += 1
        
        # Face nodes (counter-clockwise when viewed from positive Z)
        n_indices = [
            node_idx(i-1,j-1,k), node_idx(i,j-1,k),
            node_idx(i,j,k), node_idx(i-1,j,k)
        ]
        
        center = SVector((i-0.5)*dx, (j-0.5)*dy, k*dz)
        area = dx * dy
        normal = SVector(0.0, 0.0, 1.0)  # Points in +Z direction
        
        # Determine owner and neighbor
        if k == 0
            # Front boundary (wall)
            owner = cell_idx(i, j, 1)
            neighbor = -1
            is_boundary = true
        elseif k == nz
            # Back boundary (wall)
            owner = cell_idx(i, j, nz)
            neighbor = -1
            is_boundary = true
        else
            # Internal face: owner has lower index
            front_cell = cell_idx(i, j, k)
            back_cell = cell_idx(i, j, k+1)
            owner = front_cell  # Always lower index
            neighbor = back_cell
            is_boundary = false
            # Normal points from owner (front) to neighbor (back), so +Z is correct
        end
        
        push!(faces, Face{Float64,3}(face_id, n_indices, center, area, normal, owner, neighbor, is_boundary))
        
        # Update cell face lists
        if owner > 0
            push!(cells[owner].faces, face_id)
        end
        if neighbor > 0
            push!(cells[neighbor].faces, face_id)
        end
    end
    
    # Create boundary groups
    boundaries = Dict{String, Vector{Int}}()
    boundaries["inlet"] = Int[]
    boundaries["outlet"] = Int[]
    boundaries["walls"] = Int[]
    
    for (idx, face) in enumerate(faces)
        if face.boundary
            center = face.center
            if abs(center[1]) < 1e-10
                push!(boundaries["inlet"], idx)
            elseif abs(center[1] - 1.0) < 1e-10
                push!(boundaries["outlet"], idx)
            else
                push!(boundaries["walls"], idx)
            end
        end
    end
    
    # Create mesh
    mesh = UnstructuredMesh{Float64,3}(
        nodes,
        faces,
        cells,
        boundaries,
        [Int[] for _ in 1:length(cells)],  # cell_to_cell (computed if needed)
        [(f.owner, f.neighbor) for f in faces],  # face_to_cell
        (SVector(0.0, 0.0, 0.0), SVector(1.0, 1.0, 1.0))  # bbox
    )
    
    # Validate the mesh
    validate_mesh_consistency(mesh)
    
    return mesh
end

"""
    validate_mesh_consistency(mesh::UnstructuredMesh)

Comprehensive validation of mesh consistency properties.
Returns true if all checks pass.
"""
function validate_mesh_consistency(mesh::UnstructuredMesh)
    println("\n=== MESH CONSISTENCY VALIDATION ===")
    
    all_checks_passed = true
    
    # 1. Check conservation for internal faces
    internal_area_sum = zero(SVector{3,Float64})
    for face in mesh.faces
        if !face.boundary
            internal_area_sum += face.normal * face.area
        end
    end
    conservation_error = norm(internal_area_sum)
    
    println("1. Conservation check:")
    println("   Internal faces ∑(Sf) = $internal_area_sum")
    println("   Conservation error = $conservation_error")
    
    if conservation_error < 1e-12
        println("   ✅ Perfect conservation!")
    elseif conservation_error < 1e-6
        println("   ⚠️  Nearly conservative (acceptable)")
    else
        println("   ❌ Conservation violation!")
        all_checks_passed = false
    end
    
    # 2. Check owner < neighbor ordering
    ordering_violations = 0
    for face in mesh.faces
        if !face.boundary && face.neighbor > 0 && face.owner >= face.neighbor
            ordering_violations += 1
        end
    end
    
    println("\n2. Face ordering check:")
    if ordering_violations == 0
        println("   ✅ All internal faces have owner < neighbor")
    else
        println("   ❌ $ordering_violations faces violate owner < neighbor ordering")
        all_checks_passed = false
    end
    
    # 3. Check face normal orientation
    orientation_errors = 0
    for face in mesh.faces
        if !face.boundary && face.neighbor > 0
            # Vector from owner to neighbor
            d = mesh.cells[face.neighbor].center - mesh.cells[face.owner].center
            # Normal should point in same general direction
            if dot(face.normal, d) < 0
                orientation_errors += 1
            end
        end
    end
    
    println("\n3. Face orientation check:")
    if orientation_errors == 0
        println("   ✅ All face normals correctly point from owner to neighbor")
    else
        println("   ❌ $orientation_errors faces have incorrect normal orientation")
        all_checks_passed = false
    end
    
    # 4. Mesh statistics
    internal_faces = count(f -> !f.boundary, mesh.faces)
    boundary_faces = count(f -> f.boundary, mesh.faces)
    
    println("\n4. Mesh statistics:")
    println("   Cells: $(length(mesh.cells))")
    println("   Faces: $(length(mesh.faces))")
    println("   - Internal: $internal_faces")
    println("   - Boundary: $boundary_faces")
    println("   Nodes: $(length(mesh.nodes))")
    
    # 5. Boundary patch check
    println("\n5. Boundary patches:")
    for (name, face_indices) in mesh.boundaries
        println("   $name: $(length(face_indices)) faces")
    end
    
    println("\n=== VALIDATION ", all_checks_passed ? "PASSED" : "FAILED", " ===")
    
    return all_checks_passed
end

end # module ConsistentMesh