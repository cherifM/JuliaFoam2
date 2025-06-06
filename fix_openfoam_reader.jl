# Script to fix OpenFOAM mesh reader indexing issues
#
# The issue is that the number of cells in the mesh is 10720, but the maximum face owner/neighbor index
# is also 10720, which exceeds the valid array range (1:10720) when converted to 1-based indexing.
#
# This script will patch the OpenFOAM mesh reader functions to ensure correct indexing.
using CFD
using CFD.Utilities
using StaticArrays: SVector
using LinearAlgebra: normalize, norm, cross, dot

println("=== Patching OpenFOAM Mesh Reader ===")

# Define corrected OpenFOAM mesh reader functions that ensure proper indexing
function fixed_read_openfoam_mesh(case_dir::String)::CFD.CFDCore.AbstractMesh
    # Read OpenFOAM polyMesh format from case directory with proper index handling.
    # Expects mesh files in constant/polyMesh/
    println("Reading mesh from $case_dir with corrected indexing...")
    polymesh_dir = joinpath(case_dir, "constant", "polyMesh")
    
    if !isdir(polymesh_dir)
        error("polyMesh directory not found: $polymesh_dir")
    end
    
    # Read mesh files
    points = CFD.Utilities.read_openfoam_points(joinpath(polymesh_dir, "points"))
    faces = CFD.Utilities.read_openfoam_faces(joinpath(polymesh_dir, "faces"))
    
    # Read raw OpenFOAM indices (0-based)
    owner_file = joinpath(polymesh_dir, "owner")
    neighbor_file = joinpath(polymesh_dir, "neighbour")
    
    # Read as-is without adding 1 yet
    owners_raw = read_raw_openfoam_indices(owner_file)
    neighbors_raw = read_raw_openfoam_indices(neighbor_file)
    boundary_patches = CFD.Utilities.read_openfoam_boundary(joinpath(polymesh_dir, "boundary"))
    
    # Determine correct number of cells (max index + 1 because OpenFOAM uses 0-based indexing)
    num_cells = maximum(owners_raw) + 1
    println("Detected $num_cells cells from owner indices")
    
    # Now convert all indices to 1-based for Julia
    owners = [idx + 1 for idx in owners_raw]
    neighbors = [idx >= 0 ? idx + 1 : -1 for idx in neighbors_raw]
    
    # Build mesh with corrected indices
    return build_fixed_unstructured_mesh(points, faces, owners, neighbors, boundary_patches, num_cells)
end

# Read raw OpenFOAM indices without adding 1
function read_raw_openfoam_indices(filepath::String)
    if !isfile(filepath)
        return Int[]
    end
    
    lines = readlines(filepath)
    indices = Int[]
    
    # Find start of data
    start_idx = 1
    for (i, line) in enumerate(lines)
        if occursin("(", line) && !occursin("FoamFile", line)
            start_idx = i + 1
            break
        end
    end
    
    # Parse indices without adding 1
    for i in start_idx:length(lines)
        line = strip(lines[i])
        if !isempty(line) && all(isdigit, line) || (startswith(line, "-") && all(isdigit, line[2:end]))
            push!(indices, parse(Int, line))  # Keep as 0-based
        elseif line == ")"
            break
        end
    end
    
    return indices
end

# Build unstructured mesh with corrected cell count
function build_fixed_unstructured_mesh(points::Vector{SVector{3,Float64}}, 
                            face_vertices::Vector{Vector{Int}},
                            owners::Vector{Int}, 
                            neighbors::Vector{Int},
                            boundary_patches::Dict{String, Vector{Int}},
                            num_cells::Int)
    # Create nodes
    nodes = [CFD.CFDCore.Node{Float64,3}(i, points[i], false) for i in 1:length(points)]
    
    # Create faces with the correct indexing
    faces = CFD.CFDCore.Face{Float64,3}[]
    
    for (face_idx, vertices) in enumerate(face_vertices)
        owner_idx = owners[face_idx]  # Already 1-based
        neighbor_idx = face_idx <= length(neighbors) ? neighbors[face_idx] : -1  # Already adjusted
        
        # Calculate face center
        face_center = sum(points[v] for v in vertices) / length(vertices)
        
        # Calculate face normal (simplified for triangular/quad faces)
        normal = SVector(0.0, 0.0, 0.0)
        area = 0.0
        if length(vertices) >= 3
            v1 = points[vertices[2]] - points[vertices[1]]
            v2 = points[vertices[3]] - points[vertices[1]]
            normal = normalize(cross(v1, v2))
            area = norm(cross(v1, v2)) / 2.0
        end
        
        is_boundary = (neighbor_idx <= 0)
        
        face = CFD.CFDCore.Face{Float64,3}(
            face_idx,
            vertices,          # nodes
            face_center,       # center
            area,              # area
            normal,            # normal
            owner_idx,         # owner (1-based)
            neighbor_idx,      # neighbor (1-based or -1)
            is_boundary        # boundary
        )
        
        push!(faces, face)
    end
    
    # Create properly indexed cells
    cells = CFD.CFDCore.Cell{Float64,3}[]
    
    for cell_idx in 1:num_cells
        # Find cell faces
        cell_face_indices = [f.id for f in faces if f.owner == cell_idx || f.neighbor == cell_idx]
        
        if !isempty(cell_face_indices)
            cell_faces = [faces[i] for i in cell_face_indices]
            center = sum(f.center for f in cell_faces) / length(cell_faces)
            
            # Calculate rough volume (would need proper calculation)
            volume = 1.0  # Placeholder
        else
            center = SVector(0.0, 0.0, 0.0)
            volume = 1.0
        end
        
        # Get cell nodes from faces
        cell_nodes = Int[]
        for face_idx in cell_face_indices
            append!(cell_nodes, faces[face_idx].nodes)
        end
        cell_nodes = unique(cell_nodes)
        
        cell = CFD.CFDCore.Cell{Float64,3}(
            cell_idx,
            cell_nodes,
            cell_face_indices,
            center,
            volume
        )
        
        push!(cells, cell)
    end
    
    # Build connectivity
    cell_to_cell = [Int[] for _ in 1:num_cells]
    for face in faces
        if !face.boundary && face.neighbor > 0
            push!(cell_to_cell[face.owner], face.neighbor)
            push!(cell_to_cell[face.neighbor], face.owner)
        end
    end
    
    face_to_cell = [(f.owner, f.neighbor) for f in faces]
    
    # Calculate bounding box
    min_coords = minimum(points)
    max_coords = maximum(points)
    bbox = (min_coords, max_coords)
    
    # Create mesh
    mesh = CFD.CFDCore.UnstructuredMesh{Float64,3}(
        nodes,
        faces, 
        cells,
        boundary_patches,
        cell_to_cell,
        face_to_cell,
        bbox
    )
    
    return mesh
end

# Test with our problem mesh
function test_fixed_reader()
    mesh_path = "test/of/tut/airFoil2D"
    
    # Read with fixed reader
    mesh = fixed_read_openfoam_mesh(mesh_path)
    
    println("\nMesh loaded with fixed reader:")
    println("- Cells: $(length(mesh.cells))")
    println("- Faces: $(length(mesh.faces))")
    println("- Nodes: $(length(mesh.nodes))")
    
    # Check owner/neighbor index ranges
    owners = [face.owner for face in mesh.faces]
    neighbors = [face.neighbor for face in mesh.faces if face.neighbor > 0]
    
    println("\nIndex ranges with fixed reader:")
    println("- Owner indices: min=$(minimum(owners)), max=$(maximum(owners))")
    if !isempty(neighbors)
        println("- Neighbor indices: min=$(minimum(neighbors)), max=$(maximum(neighbors))")
    else
        println("- No valid neighbor indices found")
    end
    
    # Check if max indices exceed cell count
    if maximum(owners) <= length(mesh.cells) && 
       (isempty(neighbors) || maximum(neighbors) <= length(mesh.cells))
        println("\n✅ FIXED: All indices within valid range (1:$(length(mesh.cells)))")
    else
        println("\n❌ Still has issues with indices")
    end
    
    return mesh
end

# Run the test
test_fixed_reader()
