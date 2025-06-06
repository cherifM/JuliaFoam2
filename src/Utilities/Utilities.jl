# src/Utilities/Utilities.jl
module Utilities

export MeshReader, VTKWriter # ParallelIO was exported but not defined in plane.md
export read_mesh, write_solution # write_field was exported but not defined
export @timed_section
export decompose_mesh, DomainDecomposition # reconstruct_field was exported but not defined
export calculate_forces, ConvergenceMonitor, check_convergence, timed_section
export read_openfoam_mesh, read_openfoam_points, read_openfoam_faces, read_openfoam_owner
export create_unit_cube_mesh, create_periodic_mesh_2d # BlockMesh functions

# Utilities Unicode symbols for enhanced notation
export ℳ, 𝒱, ℱ  # Mesh, Volume, and Force operators
export ∫, ∮, Σ  # Integration symbols

using ..CFDCore
using ..CFDCore: AbstractMesh, ScalarField, VectorField, Field, AbstractBoundaryCondition, UnstructuredMesh, StructuredMesh, TensorField
using ..Numerics # For fvc, fvm, etc. if used by utility functions implicitly
using WriteVTK # For VTKWriter
using HDF5     # For HDF5 I/O
using MPI      # For Parallel utilities
using Printf   # For @sprintf
using StaticArrays # For SVector in calculate_forces
using LinearAlgebra: normalize, norm, cross # For vector operations

# include("OpenFOAMMeshReader.jl")
# using .OpenFOAMMeshReader

include("BlockMesh.jl")
using .BlockMesh

function read_openfoam_mesh(case_dir::String)::AbstractMesh
    """
    Read OpenFOAM polyMesh format from case directory.
    Expects mesh files in constant/polyMesh/
    """
    polymesh_dir = joinpath(case_dir, "constant", "polyMesh")
    
    if !isdir(polymesh_dir)
        error("polyMesh directory not found: $polymesh_dir")
    end
    
    # Read mesh files
    points = read_openfoam_points(joinpath(polymesh_dir, "points"))
    faces = read_openfoam_faces(joinpath(polymesh_dir, "faces"))
    owner = read_openfoam_owner(joinpath(polymesh_dir, "owner"))
    neighbor = read_openfoam_neighbor(joinpath(polymesh_dir, "neighbour"))
    boundary_patches = read_openfoam_boundary(joinpath(polymesh_dir, "boundary"))
    
    # Build mesh connectivity
    return build_unstructured_mesh(points, faces, owner, neighbor, boundary_patches)
end

function read_openfoam_points(filepath::String)
    """Read OpenFOAM points file - coordinates of mesh vertices"""
    if !isfile(filepath)
        error("Points file not found: $filepath")
    end
    
    lines = readlines(filepath)
    points = SVector{3,Float64}[]
    
    # Find start of point data (after header)
    start_idx = 1
    for (i, line) in enumerate(lines)
        if occursin("(", line) && !occursin("FoamFile", line)
            start_idx = i + 1
            break
        end
    end
    
    # Parse points
    for i in start_idx:length(lines)
        line = strip(lines[i])
        if startswith(line, "(") && endswith(line, ")")
            # Remove parentheses and parse coordinates
            coords_str = line[2:end-1]
            coords = parse.(Float64, split(coords_str))
            if length(coords) == 3
                push!(points, SVector{3,Float64}(coords...))
            end
        elseif line == ")"
            break
        end
    end
    
    return points
end

function read_openfoam_faces(filepath::String)
    """Read OpenFOAM faces file - face-to-vertex connectivity"""
    if !isfile(filepath)
        error("Faces file not found: $filepath")
    end
    
    lines = readlines(filepath)
    faces = Vector{Int}[]
    
    # Find start of face data (look for standalone opening parenthesis)
    start_idx = 1
    for (i, line) in enumerate(lines)
        if strip(line) == "("
            start_idx = i + 1
            break
        end
    end
    
    # Parse faces
    for i in start_idx:length(lines)
        line = strip(lines[i])
        if occursin("(", line) && occursin(")", line)
            # Extract face vertices - format: 4(1 12 133 122)
            face_match = match(r"(\d+)\((.+?)\)", line)
            if face_match !== nothing
                vertices_str = face_match.captures[2]  # Second capture group has the vertices
                vertices = parse.(Int, split(vertices_str)) .+ 1  # Convert to 1-based indexing
                push!(faces, vertices)
            end
        elseif line == ")"
            break
        end
    end
    
    return faces
end

function read_openfoam_owner(filepath::String)
    """Read OpenFOAM owner file - face owner cells"""
    if !isfile(filepath)
        error("Owner file not found: $filepath")
    end
    
    lines = readlines(filepath)
    owners = Int[]
    
    # Find start of data
    start_idx = 1
    for (i, line) in enumerate(lines)
        if occursin("(", line) && !occursin("FoamFile", line)
            start_idx = i + 1
            break
        end
    end
    
    # Parse owner indices
    for i in start_idx:length(lines)
        line = strip(lines[i])
        if !isempty(line) && all(isdigit, line)
            push!(owners, parse(Int, line) + 1)  # Convert to 1-based indexing
        elseif line == ")"
            break
        end
    end
    
    return owners
end

function read_openfoam_neighbor(filepath::String)
    """Read OpenFOAM neighbour file - face neighbor cells"""
    if !isfile(filepath)
        # Neighbor file may not exist for some meshes
        return Int[]
    end
    
    lines = readlines(filepath)
    neighbors = Int[]
    
    # Find start of data
    start_idx = 1
    for (i, line) in enumerate(lines)
        if occursin("(", line) && !occursin("FoamFile", line)
            start_idx = i + 1
            break
        end
    end
    
    # Parse neighbor indices
    for i in start_idx:length(lines)
        line = strip(lines[i])
        if !isempty(line) && all(isdigit, line)
            push!(neighbors, parse(Int, line) + 1)  # Convert to 1-based indexing
        elseif line == ")"
            break
        end
    end
    
    return neighbors
end

function read_openfoam_boundary(filepath::String)
    """Read OpenFOAM boundary file - boundary patch definitions"""
    if !isfile(filepath)
        error("Boundary file not found: $filepath")
    end
    
    boundary_patches = Dict{String, Vector{Int}}()
    
    # For now, return empty boundary dict - would need full parser
    # This is a simplified version
    println("Warning: OpenFOAM boundary parsing not fully implemented")
    
    return boundary_patches
end

function build_unstructured_mesh(points::Vector{SVector{3,Float64}}, 
                                face_vertices::Vector{Vector{Int}},
                                owners::Vector{Int}, 
                                neighbors::Vector{Int},
                                boundary_patches::Dict{String, Vector{Int}})
    """
    Build UnstructuredMesh from OpenFOAM mesh data
    """
    # Create nodes
    nodes = [Node{Float64,3}(i, points[i], false) for i in 1:length(points)]
    
    # Determine number of cells (max of owner/neighbor indices)
    num_cells = max(maximum(owners), isempty(neighbors) ? 0 : maximum(neighbors))
    
    # Create basic face and cell structures (simplified)
    faces = Face{Float64,3}[]
    cells = Cell{Float64,3}[]
    
    # Build faces
    for (face_idx, vertices) in enumerate(face_vertices)
        owner_idx = owners[face_idx]
        neighbor_idx = length(neighbors) >= face_idx ? neighbors[face_idx] : 0
        
        # Calculate face center (simplified)
        face_center = sum(points[v] for v in vertices) / length(vertices)
        
        # Calculate face normal (simplified for triangular/quad faces)
        if length(vertices) >= 3
            v1 = points[vertices[2]] - points[vertices[1]]
            v2 = points[vertices[3]] - points[vertices[1]]
            normal = normalize(cross(v1, v2))
        else
            normal = SVector(1.0, 0.0, 0.0)  # Default normal
        end
        
        # Calculate face area (simplified)
        area = norm(cross(v1, v2)) / 2.0
        
        is_boundary = (neighbor_idx == 0)
        
        face = Face{Float64,3}(
            face_idx,
            vertices,          # nodes
            face_center,       # center
            area,              # area
            normal,            # normal
            owner_idx,         # owner
            neighbor_idx,      # neighbor
            is_boundary        # boundary
        )
        
        push!(faces, face)
    end
    
    # Create basic cells (simplified - would need proper volume calculation)
    for cell_idx in 1:num_cells
        # Find cell center (average of face centers)
        cell_faces = [f for f in faces if f.owner == cell_idx || f.neighbor == cell_idx]
        if !isempty(cell_faces)
            center = sum(f.center for f in cell_faces) / length(cell_faces)
            volume = 1.0  # Placeholder - would need proper calculation
        else
            center = SVector(0.0, 0.0, 0.0)
            volume = 1.0
        end
        
        cell = Cell{Float64,3}(
            cell_idx,
            Int[],  # nodes - would need to populate from faces
            Int[],  # face_indices - would need to populate
            center,
            volume
        )
        
        push!(cells, cell)
    end
    
    # Build connectivity (simplified)
    cell_to_cell = [Int[] for _ in 1:num_cells]
    face_to_cell = [(f.owner, f.neighbor) for f in faces]
    
    # Calculate bounding box
    min_coords = minimum(points)
    max_coords = maximum(points)
    bbox = (min_coords, max_coords)
    
    # Create mesh
    mesh = UnstructuredMesh{Float64,3}(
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

function read_gmsh_mesh(filename::String)::AbstractMesh
    println("Placeholder: read_gmsh_mesh for filename $filename. Implement Gmsh parsing.")
    # For now, returns a dummy mesh - need proper constructor
    error("GMSH mesh reading not implemented yet")
end

function mesh_to_vtk(mesh::AbstractMesh)
    println("Placeholder: mesh_to_vtk for mesh. Implement conversion to VTK-compatible points and cells.")
    if mesh isa UnstructuredMesh
        points_vtk = hcat([node.coords for node in mesh.nodes]...) # 3xN Array
        
        # Cells need to be converted to WriteVTK.MeshCell array
        # This requires knowing cell shapes (e.g., VTK_TRIANGLE, VTK_QUAD, VTK_TETRA, VTK_HEXAHEDRON)
        # and mapping node IDs correctly.
        vtk_cells = MeshCell[] # Placeholder
        # Example for a mesh of triangles (node_indices is a list of 3-element vectors)
        # for tri_nodes in node_indices_of_triangles
        #     push!(vtk_cells, MeshCell(VTKCellTypes.VTK_TRIANGLE, tri_nodes))
        # end
        return points_vtk, vtk_cells
    elseif mesh isa StructuredMesh
        # Structured mesh conversion is different
        println("mesh_to_vtk for StructuredMesh not implemented yet.")
        return zeros(Float64, 3, 1), MeshCell[]
    else
        error("Unsupported mesh type for mesh_to_vtk")
    end
end

function geometric_decomposition(mesh::AbstractMesh, ndomains::Int)::Vector{AbstractMesh}
    println("Placeholder: geometric_decomposition for mesh into $ndomains domains.")
    return [mesh] # Returns a list containing the original mesh as a single domain
end

function graph_decomposition(mesh::AbstractMesh, ndomains::Int, method::Symbol)::Vector{AbstractMesh}
    println("Placeholder: graph_decomposition for mesh into $ndomains domains using $method.")
    return [mesh] # Returns a list containing the original mesh
end
# --- End Placeholder functions ---

# Mesh I/O
struct MeshReader
    format::Symbol  # :openfoam, :gmsh, :cgns, :fluent
end

function read_mesh(reader::MeshReader, filename::String)::AbstractMesh
    if reader.format == :openfoam
        return read_openfoam_mesh(filename) # filename is case_dir for OpenFOAM
    elseif reader.format == :gmsh
        return read_gmsh_mesh(filename)
    else
        error("Unsupported mesh format: $(reader.format)")
    end
end

# Solution I/O
struct VTKWriter
    basename::String
    append::Bool # Default to false, true if trying to append to existing multi-timestep file if supported
    VTKWriter(basename::String, append=false) = new(basename, append)
end

function write_solution(writer::VTKWriter, mesh::AbstractMesh,
                       fields::Dict{Symbol,<:Field}, 
                       timestep::Int, time::Float64)
    # Ensure basename does not include extensions, they will be added.
    filename_noext = writer.basename
    vtk_filename = @sprintf("%s_%06d", filename_noext, timestep) # .vtu will be added by vtk_grid for unstructured

    points_for_vtk, cells_for_vtk = mesh_to_vtk(mesh)

    vtk_grid(vtk_filename, points_for_vtk, cells_for_vtk; append=writer.append) do vtkfile
        # Add time/cycle metadata to field data (associated with the whole dataset)
        vtkfile["TimeValue", VTKFieldData()] = time
        vtkfile["TimeStep", VTKFieldData()] = timestep
        
        for (fieldname, field_obj) in fields
            field_str_name = string(fieldname)
            if field_obj.data isa AbstractVector{<:Number} # ScalarField
                vtkfile[field_str_name, VTKCellData()] = field_obj.data # Or VTKPointData()
            elseif field_obj.data isa AbstractVector{<:SVector} # VectorField
                # WriteVTK can often handle Vector{SVector} directly for point/cell data
                vtkfile[field_str_name, VTKCellData()] = field_obj.data # Or VTKPointData()
            # Add TensorField if needed, may require conversion to array of fixed-size arrays or components
            else
                println("Warning: Field $(field_str_name) has unsupported data type for VTK export: $(typeof(field_obj.data))")
            end
        end
    end
    println("Solution written to $(vtk_filename).vtu (or .vts for structured)")
end


# Parallel utilities
struct DomainDecomposition
    method::Symbol  # :metis, :scotch, :simple
    ndomains::Int
end

function decompose_mesh(mesh::AbstractMesh, decomp::DomainDecomposition)::Vector{AbstractMesh}
    if decomp.method == :simple
        return geometric_decomposition(mesh, decomp.ndomains)
    else # :metis, :scotch, etc.
        return graph_decomposition(mesh, decomp.ndomains, decomp.method)
    end
end

# HDF5 I/O for large datasets
function write_checkpoint(filename::String, fields::Dict{Symbol,<:Field}, metadata::Dict{Symbol,Any})
    h5open(filename, "w") do file
        # Write metadata
        if haskey(metadata, :time) file["metadata/time"] = metadata[:time] end
        if haskey(metadata, :timestep) file["metadata/timestep"] = metadata[:timestep] end
        
        for (fieldname, field_obj) in fields
            group_name = string(fieldname)
            g = create_group(file, group_name)
            write(g, "data", field_obj.data) # HDF5.jl can often handle SVectors directly
            
            attrs(g)["field_name"] = string(field_obj.name) # Redundant with group_name but ok
            if field_obj isa ScalarField
                attrs(g)["field_type"] = "ScalarField"
            elseif field_obj isa VectorField
                attrs(g)["field_type"] = "VectorField"
            elseif field_obj isa TensorField
                attrs(g)["field_type"] = "TensorField"
            else
                attrs(g)["field_type"] = "Unknown"
            end
            # Could also store mesh identifier if multiple meshes are involved.
        end
    end
    println("Checkpoint written to $filename")
end

function read_checkpoint(filename::String, mesh::AbstractMesh)::Tuple{Dict{Symbol,Field}, Dict{Symbol,Any}}
    fields_read = Dict{Symbol,Field}()
    metadata_read = Dict{Symbol,Any}()

    h5open(filename, "r") do file
        if exists(file, "metadata/time") metadata_read[:time] = read(file["metadata/time"]) end
        if exists(file, "metadata/timestep") metadata_read[:timestep] = read(file["metadata/timestep"]) end
        
        for group_name in keys(file)
            if group_name == "metadata" continue end

            g = file[group_name]
            data = read(g["data"])
            
            sym_fieldname = Symbol(group_name) # Use group_name as field symbol
            # field_type_str = read(attrs(g)["field_type"]) # read attributes
            field_type_str = HDF5.read_attribute(g, "field_type")


            # Reconstruct field (boundary_conditions are empty for now)
            bcs = Dict{String, AbstractBoundaryCondition}() 
            local current_field::Field
            if field_type_str == "ScalarField"
                current_field = ScalarField(sym_fieldname, mesh, data, bcs)
            elseif field_type_str == "VectorField"
                # Data for SVector might need explicit conversion if not stored perfectly
                # For example, if it's a flat array or Array{T,N} instead of Vector{SVector{D,T}}
                # Assuming HDF5.jl + StaticArrays handles this well during read/write.
                current_field = VectorField(sym_fieldname, mesh, data, bcs)
            elseif field_type_str == "TensorField"
                current_field = TensorField(sym_fieldname, mesh, data, bcs)
            else
                error("Unknown field_type '$field_type_str' in checkpoint for group '$group_name'")
            end
            fields_read[sym_fieldname] = current_field
        end
    end
    println("Checkpoint read from $filename")
    return fields_read, metadata_read
end

# Post-processing utilities
function calculate_forces(p_field::ScalarField{TF,NF,MeshT}, 
                          U_field::VectorField{TF_Vec, NF_Vec, MeshT_Vec}, 
                          patch_name::String, 
                          ρ::Float64, ν::Float64, 
                          reference_point::SVector{NF_Vec,TF_Vec} = zero(SVector{NF_Vec,TF_Vec})) where {TF,NF,MeshT, TF_Vec,NF_Vec,MeshT_Vec}
    
    mesh = p_field.mesh # Assuming p_field and U_field are on the same mesh
    N = NF_Vec # Spatial dimension from VectorField SVector component count

    total_force_on_surface = zero(SVector{N, promote_type(TF, TF_Vec, Float64)})
    total_moment_on_surface = zero(SVector{N, promote_type(TF, TF_Vec, Float64)})
    
    if !haskey(mesh.boundaries, patch_name)
        error("Patch name '$patch_name' not found in mesh boundaries.")
    end
    face_indices_on_patch = mesh.boundaries[patch_name]
    
    for face_idx in face_indices_on_patch
        face = mesh.faces[face_idx]
        
        # Pressure at face (from owner cell - a common simplification)
        p_val = p_field.data[face.owner]
        
        # Pressure force on surface element: Fp_elem = p_val * face.normal * face.area
        # This force is exerted BY the fluid ON the surface if normal points out of fluid.
        # If face.normal points from owner to neighbor (or outside for boundary), this is correct.
        fp_element = p_val * face.normal * face.area
        total_force_on_surface += fp_element
        
        # Viscous force on surface element: Fv_elem = (τ_wall ⋅ n) * face.area
        # τ_wall = μ (∇U + (∇U)ᵀ) where μ = ρν
        # Calculating ∇U at the wall face is complex. Simplified/Placeholder in plane.md.
        # For a no-slip wall, if U_wall = 0, then ∇U has non-zero wall-normal component.
        # gradU_wall_approx = (U_field.data[face.owner] - zero(SVector{N,TF_Vec})) / (distance_to_wall_center) 
        # This is a very rough approximation of wall shear stress related terms.
        # For now, viscous force is omitted as per plane.md's simplified approach.
        
        # Moment calculation: M_elem = r × F_elem_total
        r_vec = face.center - reference_point # Vector from ref point to element
        total_moment_on_surface += cross(r_vec, fp_element) # Add cross(r_vec, fv_element) if viscous force is included
    end
    
    return total_force_on_surface, total_moment_on_surface
end

# Monitoring and convergence
mutable struct ConvergenceMonitor
    fields_to_monitor::Vector{Symbol}
    tolerances::Dict{Symbol,Float64}
    residuals_history::Dict{Symbol,Vector{Float64}} # Stores history of residuals
    current_iteration::Int

    function ConvergenceMonitor(fields::Vector{Symbol}, tols::Dict{Symbol,Float64})
        res_hist = Dict{Symbol,Vector{Float64}}(f => Float64[] for f in fields)
        new(fields, tols, res_hist, 0)
    end
end

function check_convergence(monitor::ConvergenceMonitor, current_iter_residuals::Dict{Symbol,Float64})::Bool
    all_fields_converged = true
    
    for field_symbol in monitor.fields_to_monitor
        if !haskey(current_iter_residuals, field_symbol)
            println("Warning: Residual for monitored field '$field_symbol' not found in current iteration residuals.")
            all_fields_converged = false # Or handle as error / non-convergence
            continue
        end
        
        res_val = current_iter_residuals[field_symbol]
        push!(monitor.residuals_history[field_symbol], res_val)
        
        if res_val > monitor.tolerances[field_symbol]
            all_fields_converged = false
        end
    end
    
    monitor.current_iteration += 1
    return all_fields_converged
end

# Performance profiling
macro timed_section(name_expr, code_block)
    # name_expr should be a string literal or a symbol that evaluates to a string
    name_str = string(name_expr) 
    quote
        local t_start = time_ns()
        local result = $(esc(code_block))
        local t_end = time_ns()
        println("Timed Section [", $name_str, "]: ", round((t_end - t_start) / 1e6, digits=3), " ms")
        result # Return the value of the code_block
    end
end

# BlockMesh convenience functions for validation framework

"""
Create a unit cube mesh using blockMesh
"""
function create_unit_cube_mesh(nx::Int, ny::Int, nz::Int)
    block_dict = BlockMesh.create_unit_cube_dict(nx, ny, nz)
    return BlockMesh.generate_mesh(block_dict)
end

"""
Create a periodic mesh in 2D (for validation purposes)
For now, creates a simple rectangular mesh
"""
function create_periodic_mesh_2d(nx::Int, ny::Int, lx::Float64, ly::Float64)
    @info "Creating 2D periodic mesh: $(nx)×$(ny), domain: $(lx)×$(ly)"
    
    # Create a 2D mesh by making a thin 3D mesh
    T = Float64
    
    vertices = [
        BlockMesh.Vertex{T}(0, SVector{3,T}(0, 0, 0)),
        BlockMesh.Vertex{T}(1, SVector{3,T}(lx, 0, 0)),
        BlockMesh.Vertex{T}(2, SVector{3,T}(lx, ly, 0)),
        BlockMesh.Vertex{T}(3, SVector{3,T}(0, ly, 0)),
        BlockMesh.Vertex{T}(4, SVector{3,T}(0, 0, 0.1)),
        BlockMesh.Vertex{T}(5, SVector{3,T}(lx, 0, 0.1)),
        BlockMesh.Vertex{T}(6, SVector{3,T}(lx, ly, 0.1)),
        BlockMesh.Vertex{T}(7, SVector{3,T}(0, ly, 0.1))
    ]
    
    blocks = [
        BlockMesh.Block{T}(
            1,
            [0, 1, 2, 3, 4, 5, 6, 7],
            SVector{3,Int}(nx, ny, 1),  # 1 cell in z-direction
            SVector{3,T}(1.0, 1.0, 1.0)
        )
    ]
    
    edges = BlockMesh.AbstractEdge[]
    
    boundaries = [
        BlockMesh.BoundaryPatch("left", "cyclic", [[0, 4, 7, 3]]),
        BlockMesh.BoundaryPatch("right", "cyclic", [[1, 2, 6, 5]]),
        BlockMesh.BoundaryPatch("bottom", "cyclic", [[0, 1, 5, 4]]),
        BlockMesh.BoundaryPatch("top", "cyclic", [[3, 7, 6, 2]]),
        BlockMesh.BoundaryPatch("front", "empty", [[0, 3, 2, 1]]),
        BlockMesh.BoundaryPatch("back", "empty", [[4, 5, 6, 7]])
    ]
    
    block_dict = BlockMesh.BlockMeshDict{T}(1.0, vertices, blocks, edges, boundaries, nothing)
    return BlockMesh.generate_mesh(block_dict)
end

# ============================================================================
# Utilities Unicode Symbols for Enhanced CFD Notation
# ============================================================================

"""
Utilities Unicode symbols for enhanced CFD notation.
These provide intuitive mathematical notation for mesh and post-processing operations.
"""

# Mesh and geometry operators
"""
    ℳ(mesh_params...)

Mesh generation operator using Unicode notation.
"""
function ℳ(mesh_params...)
    # Placeholder for mesh generation operator
    error("Mesh generation operator ℳ not yet implemented")
end

"""
    𝒱(mesh)

Volume calculation operator. Computes total volume of mesh.
"""
function 𝒱(mesh::AbstractMesh)
    total_volume = 0.0
    for cell in mesh.cells
        total_volume += cell.volume
    end
    return total_volume
end

"""
    ℱ(field, patch_names)

Force calculation operator using Unicode notation.
"""
function ℱ(field::Union{ScalarField, VectorField}, patch_names::Vector{String})
    return calculate_forces(field, patch_names)
end

# Integration symbols
"""
    ∫(integrand, domain)

Volume integral operator using Unicode notation.
"""
function ∫(integrand::Union{ScalarField, VectorField}, domain::AbstractMesh)
    # Placeholder for volume integration
    error("Volume integral operator ∫ not yet implemented")
end

"""
    ∮(integrand, boundary)

Surface integral operator using Unicode notation.
"""
function ∮(integrand::Union{ScalarField, VectorField}, boundary::Vector{String})
    # Placeholder for surface integration
    error("Surface integral operator ∮ not yet implemented")
end

"""
    Σ(field)

Summation operator for field values.
"""
function Σ(field::Union{ScalarField, VectorField})
    if field isa ScalarField
        return sum(field.data)
    else
        return sum(norm(v) for v in field.data)
    end
end

end # module Utilities