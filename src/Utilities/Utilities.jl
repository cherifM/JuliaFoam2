# src/Utilities/Utilities.jl
module Utilities

export MeshReader, VTKWriter # ParallelIO was exported but not defined in plane.md
export read_mesh, write_solution # write_field was exported but not defined
export decompose_mesh, DomainDecomposition # reconstruct_field was exported but not defined
export calculate_forces, ConvergenceMonitor, check_convergence, timed_section

using ..Core
using ..Numerics # For fvc, fvm, etc. if used by utility functions implicitly
using WriteVTK # For VTKWriter
using HDF5     # For HDF5 I/O
using MPI      # For Parallel utilities
using Printf   # For @sprintf
using StaticArrays # For SVector in calculate_forces

# --- Placeholder functions for undefined elements from plane.md ---
# These would need actual implementation based on specific mesh file formats.

function read_openfoam_points(path::String)::Vector{SVector{3,Float64}}
    println("Placeholder: read_openfoam_points for path $path. Implement parsing logic.")
    return [SVector(0.0,0.0,0.0)] 
end

function read_openfoam_faces(path::String)::Vector{Vector{Int}}
    println("Placeholder: read_openfoam_faces for path $path. Implement parsing logic.")
    return [[1,2,3]] 
end

function read_openfoam_owner_neighbour(path::String)::Vector{Int}
    println("Placeholder: read_openfoam_owner_neighbour for path $path. Implement parsing logic.")
    return [1]
end

function read_openfoam_boundary_file(path::String)::Dict{String, Any}
    println("Placeholder: read_openfoam_boundary_file for path $path. Implement parsing logic.")
    # Example structure: Dict("wallName" => Dict(:type => :wall, :nFaces => 10, :startFace => 100))
    return Dict{String,Any}()
end

function construct_unstructured_mesh(points_data::Vector{SVector{3,Float64}}, 
                                     faces_data::Vector{Vector{Int}}, 
                                     owner_data::Vector{Int}, 
                                     neighbour_data::Vector{Int}, 
                                     boundary_patches_data::Dict{String, Any})::UnstructuredMesh{Float64,3}
    println("Placeholder: construct_unstructured_mesh. Implement mesh construction logic.")
    # This function would create Node, Face, Cell objects and populate the UnstructuredMesh
    num_nodes = length(points_data)
    nodes = [Node(i, points_data[i], false) for i in 1:num_nodes] # Boundary flag needs proper logic

    # Face construction needs more details (centers, areas, normals, owner/neighbor from raw data)
    # Cell construction also needs details (nodes, faces, centers, volumes)
    
    dummy_nodes = [Node(1, SVector(0.0,0.0,0.0), false)]
    dummy_faces = [Face(1, [1], SVector(0.0,0.0,0.0), 0.0, SVector(0.0,1.0,0.0), 1, 0, true)] # neighbor 0 for boundary
    dummy_cells = [Cell(1, [1], [1], SVector(0.0,0.0,0.0), 1.0)]
    dummy_boundaries = Dict{String, Vector{Int}}("defaultPatch" => [1])
    
    return UnstructuredMesh{Float64, 3}(
        dummy_nodes, dummy_faces, dummy_cells, dummy_boundaries,
        Vector{Vector{Int}}(), Vector{Tuple{Int,Int}}(), 
        (SVector(0.0,0.0,0.0), SVector(1.0,1.0,1.0))
    )
end

function read_openfoam_mesh(case_dir::String)::UnstructuredMesh{Float64,3}
    println("Reading OpenFOAM mesh from directory: $case_dir")
    points = read_openfoam_points(joinpath(case_dir, "constant/polyMesh/points"))
    faces_raw = read_openfoam_faces(joinpath(case_dir, "constant/polyMesh/faces")) # Raw face-node connectivity
    owner = read_openfoam_owner_neighbour(joinpath(case_dir, "constant/polyMesh/owner"))
    neighbour = read_openfoam_owner_neighbour(joinpath(case_dir, "constant/polyMesh/neighbour"))
    boundary_info = read_openfoam_boundary_file(joinpath(case_dir, "constant/polyMesh/boundary"))
    
    return construct_unstructured_mesh(points, faces_raw, owner, neighbour, boundary_info)
end


function read_gmsh_mesh(filename::String)::AbstractMesh
    println("Placeholder: read_gmsh_mesh for filename $filename. Implement Gmsh parsing.")
    # For now, returns a dummy mesh
    return construct_unstructured_mesh([SVector(0.0,0.0,0.0)], [[1,2,3]], [1], [0], Dict())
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

end # module Utilities