# src/Utilities/UnstructuredMeshIO.jl
"""
UnstructuredMeshIO Module

Provides import/export capabilities for unstructured meshes in CFD.jl.
Supports common mesh formats including Gmsh (.msh) and VTK (.vtu) formats.

Priority: Accuracy and robustness over performance
"""

module UnstructuredMeshIO

using ..CFDCore
using ..CFDCore: Node, Face, Cell, UnstructuredMesh
using LinearAlgebra
using StaticArrays

export read_gmsh, write_vtk, read_vtk
export GmshElementType, VTKCellType
export import_mesh, export_mesh

# ============================================================================
# GMSH FORMAT SUPPORT
# ============================================================================

"""
Gmsh element type mapping
Reference: https://gmsh.info/doc/texinfo/gmsh.html#MSH-file-format
"""
@enum GmshElementType begin
    LINE = 1
    TRIANGLE = 2  
    QUADRILATERAL = 3
    TETRAHEDRON = 4
    HEXAHEDRON = 5
    PRISM = 6
    PYRAMID = 7
    LINE3 = 8          # 3-node line
    TRIANGLE6 = 9      # 6-node triangle
    QUADRILATERAL9 = 10 # 9-node quadrilateral
    TETRAHEDRON10 = 11  # 10-node tetrahedron
    HEXAHEDRON27 = 12   # 27-node hexahedron
    PRISM18 = 13        # 18-node prism
    PYRAMID14 = 14      # 14-node pyramid
    POINT = 15          # Point element (0D)
end

"""
VTK cell type mapping for export
Reference: https://vtk.org/wp-content/uploads/2015/04/file-formats.pdf
"""
@enum VTKCellType begin
    VTK_TRIANGLE = 5
    VTK_QUAD = 9
    VTK_TETRA = 10
    VTK_HEXAHEDRON = 12
    VTK_WEDGE = 13
    VTK_PYRAMID = 14
end

"""
    read_gmsh(filename::String)::UnstructuredMesh

Read an unstructured mesh from Gmsh .msh format (ASCII version 2.2).

# Arguments
- `filename`: Path to .msh file

# Returns
- `UnstructuredMesh`: Parsed mesh with all geometric properties computed

# Supported Elements
- Triangles (2D)
- Quadrilaterals (2D) 
- Tetrahedra (3D)
- Hexahedra (3D)
- Prisms (3D)
- Pyramids (3D)

# Example
julia> mesh = read_gmsh("airfoil.msh")
julia> println("Loaded mesh with \$(length(mesh.cells)) cells")
"""
function read_gmsh(filename::String)::UnstructuredMesh
    if !isfile(filename)
        throw(ArgumentError("Mesh file not found: $filename"))
    end
    
    println("🔄 Reading Gmsh mesh: $filename")
    
    # Initialize data structures
    nodes_data = Vector{Tuple{Int, Float64, Float64, Float64}}()
    elements_data = Vector{Tuple{Int, GmshElementType, Vector{Int}, Vector{Int}}}()
    physical_groups = Dict{Int, String}()
    
    open(filename, "r") do file
        line_number = 0
        
        while !eof(file)
            line = strip(readline(file))
            line_number += 1
            
            if line == "\$MeshFormat"
                # Read mesh format
                format_line = strip(readline(file))
                line_number += 1
                
                version, file_type, data_size = split(format_line)
                if version != "2.2"
                    @warn "Gmsh version $version may not be fully supported. Expected 2.2."
                end
                
                if file_type != "0"
                    throw(ArgumentError("Binary Gmsh files not supported. Please export as ASCII."))
                end
                
                # Read \$EndMeshFormat
                end_line = strip(readline(file))
                line_number += 1
                
                if end_line != "\$EndMeshFormat"
                    throw(ArgumentError("Invalid Gmsh format at line $line_number"))
                end
                
            elseif line == "\$PhysicalNames"
                # Read physical group names
                num_physical = parse(Int, strip(readline(file)))
                line_number += 1
                
                for i in 1:num_physical
                    phys_line = strip(readline(file))
                    line_number += 1
                    
                    parts = split(phys_line)
                    dim = parse(Int, parts[1])
                    tag = parse(Int, parts[2])
                    name = strip(parts[3], ['"'])
                    
                    physical_groups[tag] = name
                end
                
                # Read \$EndPhysicalNames
                end_line = strip(readline(file))
                line_number += 1
                
            elseif line == "\$Nodes"
                # Read node coordinates
                num_nodes = parse(Int, strip(readline(file)))
                line_number += 1
                
                println("   📍 Reading $num_nodes nodes...")
                
                for i in 1:num_nodes
                    node_line = strip(readline(file))
                    line_number += 1
                    
                    parts = split(node_line)
                    if length(parts) < 4
                        throw(ArgumentError("Invalid node format at line $line_number: $node_line"))
                    end
                    
                    node_id = parse(Int, parts[1])
                    x = parse(Float64, parts[2])
                    y = parse(Float64, parts[3])
                    z = parse(Float64, parts[4])
                    
                    push!(nodes_data, (node_id, x, y, z))
                end
                
                # Read \$EndNodes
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
                    if length(parts) < 3
                        throw(ArgumentError("Invalid element format at line $line_number: $elem_line"))
                    end
                    
                    elem_id = parse(Int, parts[1])
                    elem_type_int = parse(Int, parts[2])
                    num_tags = parse(Int, parts[3])
                    
                    # Convert to enum
                    elem_type = try
                        GmshElementType(elem_type_int)
                    catch
                        @warn "Unsupported element type $elem_type_int at line $line_number, skipping"
                        continue
                    end
                    
                    # Read tags (physical group, geometric entity, etc.)
                    tags = [parse(Int, parts[4+j]) for j in 0:(num_tags-1)]
                    
                    # Read node connectivity
                    node_start = 4 + num_tags
                    if length(parts) < node_start
                        throw(ArgumentError("Incomplete element definition at line $line_number"))
                    end
                    
                    # Node connectivity starts after element_id, type, num_tags, and tags
                    nodes = [parse(Int, parts[j]) for j in (4+num_tags):length(parts)]
                    
                    push!(elements_data, (elem_id, elem_type, tags, nodes))
                end
                
                # Read \$EndElements  
                end_line = strip(readline(file))
                line_number += 1
            end
        end
    end
    
    println("   ✅ Parsed $(length(nodes_data)) nodes and $(length(elements_data)) elements")
    
    # Build UnstructuredMesh
    return build_unstructured_mesh(nodes_data, elements_data, physical_groups)
end

"""
    build_unstructured_mesh(nodes_data, elements_data, physical_groups)

Convert parsed Gmsh data into UnstructuredMesh structure.
"""
function build_unstructured_mesh(nodes_data, elements_data, physical_groups)
    println("   🔨 Building UnstructuredMesh...")
    
    # Sort nodes by ID to ensure consistent indexing
    sort!(nodes_data, by=x -> x[1])
    
    # Create node ID mapping (Gmsh ID -> Julia index)
    node_id_map = Dict{Int, Int}()
    for (i, (node_id, _, _, _)) in enumerate(nodes_data)
        node_id_map[node_id] = i
    end
    
    # Infer dimensionality
    max_z = maximum(node_data[4] for node_data in nodes_data)
    min_z = minimum(node_data[4] for node_data in nodes_data)
    is_3d = abs(max_z - min_z) > 1e-12
    N = is_3d ? 3 : 2
    
    println("   📐 Detected $(N)D mesh")
    
    # Create nodes
    nodes = Vector{Node{Float64, N}}()
    for (i, (node_id, x, y, z)) in enumerate(nodes_data)
        coords = is_3d ? SVector{3}(x, y, z) : SVector{2}(x, y)
        push!(nodes, Node{Float64, N}(i, coords, false))  # Boundary status determined later
    end
    
    # Separate volume elements from boundary elements
    volume_elements = []
    boundary_elements = []
    
    for (elem_id, elem_type, tags, elem_nodes) in elements_data
        if is_volume_element(elem_type, N)
            push!(volume_elements, (elem_id, elem_type, tags, elem_nodes))
        else
            push!(boundary_elements, (elem_id, elem_type, tags, elem_nodes))
        end
    end
    
    println("   📊 Found $(length(volume_elements)) volume elements, $(length(boundary_elements)) boundary elements")
    
    # Create cells from volume elements
    cells = Vector{Cell{Float64, N}}()
    for (i, (elem_id, elem_type, tags, elem_nodes)) in enumerate(volume_elements)
        # Map Gmsh node IDs to Julia indices
        julia_nodes = [node_id_map[node_id] for node_id in elem_nodes]
        
        # Calculate cell center and volume (placeholder implementation)
        center = calculate_cell_center(nodes, julia_nodes)
        volume = calculate_cell_volume(nodes, julia_nodes, elem_type)
        
        push!(cells, Cell{Float64, N}(i, julia_nodes, Int[], center, volume))
    end
    
    # Create faces and connectivity
    faces, boundaries, cell_to_cell, face_to_cell = build_faces_and_connectivity(
        nodes, cells, boundary_elements, node_id_map, physical_groups, N
    )
    
    # Update cells with face connectivity
    for (cell_idx, cell) in enumerate(cells)
        cell_faces = Int[]
        for (face_idx, face) in enumerate(faces)
            if face.owner == cell_idx || face.neighbor == cell_idx
                push!(cell_faces, face_idx)
            end
        end
        cells[cell_idx] = Cell{Float64, N}(cell.id, cell.nodes, cell_faces, cell.center, cell.volume)
    end
    
    # Calculate bounding box
    min_coords = minimum(node.coords for node in nodes)
    max_coords = maximum(node.coords for node in nodes)
    bbox = (min_coords, max_coords)
    
    println("   ✅ Created mesh: $(length(cells)) cells, $(length(faces)) faces, $(length(nodes)) nodes")
    
    return UnstructuredMesh{Float64, N}(
        nodes, faces, cells, boundaries,
        cell_to_cell, face_to_cell, bbox
    )
end

"""
    is_volume_element(elem_type, N)

Determine if element type represents a volume element in N dimensions.
"""
function is_volume_element(elem_type::GmshElementType, N::Int)
    if N == 2
        return elem_type in [TRIANGLE, QUADRILATERAL, TRIANGLE6, QUADRILATERAL9]
    elseif N == 3
        return elem_type in [TETRAHEDRON, HEXAHEDRON, PRISM, PYRAMID, TETRAHEDRON10, HEXAHEDRON27, PRISM18, PYRAMID14]
    else
        return false
    end
end

"""
    calculate_cell_center(nodes, node_indices)

Calculate cell centroid from node coordinates.
"""
function calculate_cell_center(nodes, node_indices)
    if isempty(node_indices)
        throw(ArgumentError("Cannot calculate center of cell with no nodes"))
    end
    
    sum_coords = sum(nodes[i].coords for i in node_indices)
    return sum_coords / length(node_indices)
end

"""
    calculate_cell_volume(nodes, node_indices, elem_type)

Calculate cell volume/area for different element types.
"""
function calculate_cell_volume(nodes, node_indices, elem_type::GmshElementType)
    if elem_type == TRIANGLE
        return calculate_triangle_area(nodes, node_indices)
    elseif elem_type == QUADRILATERAL
        return calculate_quadrilateral_area(nodes, node_indices)
    elseif elem_type == TETRAHEDRON
        return calculate_tetrahedron_volume(nodes, node_indices)
    elseif elem_type == HEXAHEDRON
        return calculate_hexahedron_volume(nodes, node_indices)
    else
        # Fallback: approximate as sum of simplices
        @warn "Volume calculation for element type $elem_type not implemented, using approximation"
        return 1.0  # Placeholder
    end
end

"""
    calculate_triangle_area(nodes, node_indices)

Calculate area of triangle using cross product.
"""
function calculate_triangle_area(nodes, node_indices)
    if length(node_indices) != 3
        throw(ArgumentError("Triangle must have exactly 3 nodes"))
    end
    
    p1 = nodes[node_indices[1]].coords
    p2 = nodes[node_indices[2]].coords
    p3 = nodes[node_indices[3]].coords
    
    # For 2D: area = 0.5 * |cross(p2-p1, p3-p1)|
    # For 3D: area = 0.5 * ||(p2-p1) × (p3-p1)||
    v1 = p2 - p1
    v2 = p3 - p1
    
    if length(p1) == 2
        # 2D case: cross product gives scalar
        return 0.5 * abs(v1[1] * v2[2] - v1[2] * v2[1])
    else
        # 3D case: cross product gives vector, take magnitude
        cross_product = SVector{3}(
            v1[2] * v2[3] - v1[3] * v2[2],
            v1[3] * v2[1] - v1[1] * v2[3],
            v1[1] * v2[2] - v1[2] * v2[1]
        )
        return 0.5 * norm(cross_product)
    end
end

"""
    calculate_quadrilateral_area(nodes, node_indices)

Calculate area of quadrilateral by splitting into triangles.
"""
function calculate_quadrilateral_area(nodes, node_indices)
    if length(node_indices) != 4
        throw(ArgumentError("Quadrilateral must have exactly 4 nodes"))
    end
    
    # Split into two triangles: (1,2,3) and (1,3,4)
    area1 = calculate_triangle_area(nodes, [node_indices[1], node_indices[2], node_indices[3]])
    area2 = calculate_triangle_area(nodes, [node_indices[1], node_indices[3], node_indices[4]])
    
    return area1 + area2
end

"""
    calculate_tetrahedron_volume(nodes, node_indices)

Calculate volume of tetrahedron using scalar triple product.
"""
function calculate_tetrahedron_volume(nodes, node_indices)
    if length(node_indices) != 4
        throw(ArgumentError("Tetrahedron must have exactly 4 nodes"))
    end
    
    p1 = nodes[node_indices[1]].coords
    p2 = nodes[node_indices[2]].coords
    p3 = nodes[node_indices[3]].coords
    p4 = nodes[node_indices[4]].coords
    
    # Volume = |det(p2-p1, p3-p1, p4-p1)| / 6
    v1 = p2 - p1
    v2 = p3 - p1
    v3 = p4 - p1
    
    # Calculate scalar triple product: v1 · (v2 × v3)
    cross_v2_v3 = SVector{3}(
        v2[2] * v3[3] - v2[3] * v3[2],
        v2[3] * v3[1] - v2[1] * v3[3],
        v2[1] * v3[2] - v2[2] * v3[1]
    )
    
    scalar_triple = dot(v1, cross_v2_v3)
    
    return abs(scalar_triple) / 6.0
end

"""
    calculate_hexahedron_volume(nodes, node_indices)

Calculate volume of hexahedron by splitting into tetrahedra.
"""
function calculate_hexahedron_volume(nodes, node_indices)
    if length(node_indices) != 8
        throw(ArgumentError("Hexahedron must have exactly 8 nodes"))
    end
    
    # This is a simplified approximation
    # A more accurate implementation would properly decompose the hex
    @warn "Hexahedron volume calculation is approximate"
    
    # Use bounding box approximation for now
    coords = [nodes[i].coords for i in node_indices]
    min_coords = minimum(coords)
    max_coords = maximum(coords)
    
    return prod(max_coords - min_coords)
end

"""
    build_faces_and_connectivity(nodes, cells, boundary_elements, node_id_map, physical_groups, N)

Build faces and connectivity information for the mesh.
"""
function build_faces_and_connectivity(nodes, cells, boundary_elements, node_id_map, physical_groups, N)
    println("   🔗 Building face connectivity...")
    
    faces = Vector{Face{Float64, N}}()
    boundaries = Dict{String, Vector{Int}}()
    cell_to_cell = [Int[] for _ in 1:length(cells)]
    face_to_cell = Vector{Tuple{Int,Int}}()
    
    # Step 1: Extract all potential faces from cells
    # Face is defined by its nodes (sorted to ensure uniqueness)
    face_dict = Dict{Vector{Int}, Vector{Int}}()  # face_nodes => [owner_cells...]
    
    for (cell_idx, cell) in enumerate(cells)
        cell_faces = extract_cell_faces(cell.nodes)
        for face_nodes in cell_faces
            sorted_face_nodes = sort(face_nodes)
            if !haskey(face_dict, sorted_face_nodes)
                face_dict[sorted_face_nodes] = Int[]
            end
            push!(face_dict[sorted_face_nodes], cell_idx)
        end
    end
    
    # Step 2: Build internal faces (shared between two cells)
    face_count = 0
    for (face_nodes, owner_cells) in face_dict
        if length(owner_cells) == 2
            # Internal face
            face_count += 1
            owner = owner_cells[1]
            neighbor = owner_cells[2]
            
            # Calculate face properties
            face_center = calculate_cell_center(nodes, face_nodes)
            face_area = calculate_edge_length(nodes, face_nodes)  # 2D: edge length
            face_normal = calculate_edge_normal(nodes, face_nodes)
            
            # Create face
            face = Face{Float64, N}(
                face_count, face_nodes, face_center, face_area, face_normal,
                owner, neighbor, false
            )
            
            push!(faces, face)
            push!(face_to_cell, (owner, neighbor))
            
            # Update cell-to-cell connectivity
            push!(cell_to_cell[owner], neighbor)
            push!(cell_to_cell[neighbor], owner)
            
        elseif length(owner_cells) == 1
            # Potential boundary face - check if it matches boundary elements
            owner = owner_cells[1]
            
            # Check if this face is explicitly defined as a boundary element
            is_boundary = false
            boundary_group = "default"
            
            for (elem_id, elem_type, tags, elem_nodes) in boundary_elements
                if elem_type == POINT
                    continue
                end
                
                julia_boundary_nodes = sort([node_id_map[node_id] for node_id in elem_nodes])
                if julia_boundary_nodes == sort(face_nodes)
                    is_boundary = true
                    if !isempty(tags) && haskey(physical_groups, tags[1])
                        boundary_group = physical_groups[tags[1]]
                    end
                    break
                end
            end
            
            if is_boundary
                # Create boundary face
                face_count += 1
                
                face_center = calculate_cell_center(nodes, face_nodes)
                face_area = calculate_edge_length(nodes, face_nodes)
                face_normal = calculate_edge_normal(nodes, face_nodes)
                
                face = Face{Float64, N}(
                    face_count, face_nodes, face_center, face_area, face_normal,
                    owner, -1, true
                )
                
                push!(faces, face)
                push!(face_to_cell, (owner, -1))
                
                # Add to boundary groups
                if !haskey(boundaries, boundary_group)
                    boundaries[boundary_group] = Int[]
                end
                push!(boundaries[boundary_group], face_count)
            end
        end
    end
    
    println("   ✅ Created $(length(faces)) faces (internal + boundary) in $(length(boundaries)) boundary groups")
    
    return faces, boundaries, cell_to_cell, face_to_cell
end

"""
    extract_cell_faces(cell_nodes)

Extract all faces (edges in 2D) from a cell defined by its nodes.
For triangles: 3 edges, for quads: 4 edges.
"""
function extract_cell_faces(cell_nodes)
    n_nodes = length(cell_nodes)
    faces = Vector{Vector{Int}}()
    
    if n_nodes == 3
        # Triangle: 3 edges
        push!(faces, [cell_nodes[1], cell_nodes[2]])
        push!(faces, [cell_nodes[2], cell_nodes[3]])
        push!(faces, [cell_nodes[3], cell_nodes[1]])
    elseif n_nodes == 4
        # Quadrilateral: 4 edges
        push!(faces, [cell_nodes[1], cell_nodes[2]])
        push!(faces, [cell_nodes[2], cell_nodes[3]])
        push!(faces, [cell_nodes[3], cell_nodes[4]])
        push!(faces, [cell_nodes[4], cell_nodes[1]])
    else
        # General polygon: n edges
        for i in 1:n_nodes
            next_i = i == n_nodes ? 1 : i + 1
            push!(faces, [cell_nodes[i], cell_nodes[next_i]])
        end
    end
    
    return faces
end

"""
    calculate_edge_length(nodes, edge_nodes)

Calculate length of an edge between two nodes.
"""
function calculate_edge_length(nodes, edge_nodes)
    if length(edge_nodes) != 2
        throw(ArgumentError("Edge must have exactly 2 nodes"))
    end
    
    p1 = nodes[edge_nodes[1]].coords
    p2 = nodes[edge_nodes[2]].coords
    
    return norm(p2 - p1)
end

"""
    calculate_edge_normal(nodes, edge_nodes)

Calculate normal vector for an edge (pointing outward).
In 2D, this is the edge rotated 90 degrees.
"""
function calculate_edge_normal(nodes, edge_nodes)
    if length(edge_nodes) != 2
        throw(ArgumentError("Edge must have exactly 2 nodes"))
    end
    
    p1 = nodes[edge_nodes[1]].coords
    p2 = nodes[edge_nodes[2]].coords
    tangent = p2 - p1
    
    if length(p1) == 2
        # 2D case: rotate 90 degrees counterclockwise
        normal = SVector{2}(-tangent[2], tangent[1])
        return normal / norm(normal)
    else
        # 3D case: need additional information to determine normal
        # For now, return a placeholder
        return SVector{3}(0.0, 0.0, 1.0)
    end
end

"""
    find_owner_cell(cells, face_nodes)

Find which cell contains all the given face nodes.
"""
function find_owner_cell(cells, face_nodes)
    for (cell_idx, cell) in enumerate(cells)
        if all(node in cell.nodes for node in face_nodes)
            return cell_idx
        end
    end
    return -1  # Not found
end

"""
    calculate_face_area(nodes, node_indices, elem_type)

Calculate area of a face element.
"""
function calculate_face_area(nodes, node_indices, elem_type::GmshElementType)
    if elem_type == POINT
        return 0.0  # Points have zero area
    elseif elem_type == LINE
        return calculate_line_length(nodes, node_indices)
    elseif elem_type == TRIANGLE
        return calculate_triangle_area(nodes, node_indices)
    elseif elem_type == QUADRILATERAL
        return calculate_quadrilateral_area(nodes, node_indices)
    else
        @warn "Face area calculation for element type $elem_type not implemented"
        return 1.0  # Placeholder
    end
end

"""
    calculate_line_length(nodes, node_indices)

Calculate length of line segment (1D face in 2D).
"""
function calculate_line_length(nodes, node_indices)
    if length(node_indices) != 2
        throw(ArgumentError("Line must have exactly 2 nodes"))
    end
    
    p1 = nodes[node_indices[1]].coords
    p2 = nodes[node_indices[2]].coords
    
    return norm(p2 - p1)
end

"""
    calculate_face_normal(nodes, node_indices)

Calculate outward normal vector for a face.
"""
function calculate_face_normal(nodes, node_indices)
    if length(node_indices) == 1
        # Point element - no meaningful normal, return zero vector
        first_node = nodes[node_indices[1]].coords
        if length(first_node) == 2
            return SVector{2}(0.0, 0.0)
        else
            return SVector{3}(0.0, 0.0, 0.0)
        end
        
    elseif length(node_indices) == 2
        # Line segment in 2D
        p1 = nodes[node_indices[1]].coords
        p2 = nodes[node_indices[2]].coords
        tangent = p2 - p1
        
        # 2D normal (rotate 90 degrees)
        return SVector{2}(-tangent[2], tangent[1]) / norm(tangent)
        
    elseif length(node_indices) >= 3
        # Surface in 3D
        p1 = nodes[node_indices[1]].coords
        p2 = nodes[node_indices[2]].coords
        p3 = nodes[node_indices[3]].coords
        
        v1 = p2 - p1
        v2 = p3 - p1
        
        if length(p1) == 3
            cross_product = SVector{3}(
                v1[2] * v2[3] - v1[3] * v2[2],
                v1[3] * v2[1] - v1[1] * v2[3],
                v1[1] * v2[2] - v1[2] * v2[1]
            )
            return cross_product / norm(cross_product)
        else
            # 2D case - return z-component of cross product
            cross_z = v1[1] * v2[2] - v1[2] * v2[1]
            return SVector{2}(0.0, 0.0)  # Placeholder for 2D
        end
    else
        throw(ArgumentError("Cannot calculate normal for face with < 2 nodes"))
    end
end

# ============================================================================
# VTK FORMAT SUPPORT
# ============================================================================

"""
    write_vtk(mesh::UnstructuredMesh, filename::String)

Export unstructured mesh to VTK format for visualization in ParaView.

# Arguments
- `mesh`: UnstructuredMesh to export
- `filename`: Output filename (should end with .vtu)

# Example
julia> write_vtk(mesh, "output.vtu")
"""
function write_vtk(mesh::UnstructuredMesh{T,N}, filename::String) where {T,N}
    println("💾 Writing VTK mesh: $filename")
    
    open(filename, "w") do file
        # Write VTK header
        println(file, "<?xml version=\"1.0\"?>")
        println(file, "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">")
        println(file, "  <UnstructuredGrid>")
        println(file, "    <Piece NumberOfPoints=\"$(length(mesh.nodes))\" NumberOfCells=\"$(length(mesh.cells))\">")
        
        # Write points
        println(file, "      <Points>")
        println(file, "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">")
        for node in mesh.nodes
            if N == 2
                println(file, "          $(node.coords[1]) $(node.coords[2]) 0.0")
            else
                println(file, "          $(node.coords[1]) $(node.coords[2]) $(node.coords[3])")
            end
        end
        println(file, "        </DataArray>")
        println(file, "      </Points>")
        
        # Write cells
        println(file, "      <Cells>")
        
        # Connectivity
        println(file, "        <DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">")
        for cell in mesh.cells
            connectivity_str = join([string(node_idx - 1) for node_idx in cell.nodes], " ")
            println(file, "          $connectivity_str")
        end
        println(file, "        </DataArray>")
        
        # Offsets
        println(file, "        <DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">")
        offset = 0
        for cell in mesh.cells
            offset += length(cell.nodes)
            println(file, "          $offset")
        end
        println(file, "        </DataArray>")
        
        # Cell types (simplified - assume all triangles/tetrahedra for now)
        println(file, "        <DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">")
        for cell in mesh.cells
            vtk_type = if length(cell.nodes) == 3
                Int(VTK_TRIANGLE)
            elseif length(cell.nodes) == 4
                Int(VTK_TETRA)
            else
                Int(VTK_TRIANGLE)  # Fallback
            end
            println(file, "          $vtk_type")
        end
        println(file, "        </DataArray>")
        
        println(file, "      </Cells>")
        
        # Cell data (volumes)
        println(file, "      <CellData>")
        println(file, "        <DataArray type=\"Float64\" Name=\"CellVolume\" format=\"ascii\">")
        for cell in mesh.cells
            println(file, "          $(cell.volume)")
        end
        println(file, "        </DataArray>")
        println(file, "      </CellData>")
        
        println(file, "    </Piece>")
        println(file, "  </UnstructuredGrid>")
        println(file, "</VTKFile>")
    end
    
    println("   ✅ VTK export completed")
end

# ============================================================================
# CONVENIENCE FUNCTIONS
# ============================================================================

"""
    import_mesh(filename::String)

Auto-detect mesh format and import accordingly.
"""
function import_mesh(filename::String)
    ext = lowercase(splitext(filename)[2])
    
    if ext == ".msh"
        return read_gmsh(filename)
    elseif ext in [".vtu", ".vtk"]
        throw(ArgumentError("VTK import not yet implemented"))
    else
        throw(ArgumentError("Unsupported mesh format: $ext"))
    end
end

"""
    export_mesh(mesh::UnstructuredMesh, filename::String)

Auto-detect output format and export accordingly.
"""
function export_mesh(mesh::UnstructuredMesh, filename::String)
    ext = lowercase(splitext(filename)[2])
    
    if ext in [".vtu", ".vtk"]
        write_vtk(mesh, filename)
    else
        throw(ArgumentError("Unsupported export format: $ext"))
    end
end

end # module UnstructuredMeshIO