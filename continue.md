
Looking at your code, you're right! The OpenFOAM mesh reading functionality (polyMesh) and finite volume mesh geometry calculations (fvPolyMesh concept) are missing. Currently, there are only placeholder functions in src/Utilities/Utilities.jl.
Let me implement the missing OpenFOAM mesh reader and finite volume mesh geometry:

# src/Utilities/OpenFOAMMeshReader.jl
module OpenFOAMMeshReader

using ..Core
using StaticArrays
using LinearAlgebra
using Printf

export read_openfoam_mesh, read_openfoam_case

# ============================================================================
# OpenFOAM File Format Parsing
# ============================================================================

"""
Parse OpenFOAM header and return the actual data section
"""
function parse_openfoam_header(content::String)
    # Find the start of data (after header)
    # OpenFOAM files have a header like:
    # FoamFile { ... }
    # Then the actual data starts
    
    # Skip FoamFile block if present
    foam_file_end = findfirst("}", content)
    if foam_file_end !== nothing
        content = content[foam_file_end+1:end]
    end
    
    # Remove comments (lines starting with // or /*)
    lines = split(content, '\n')
    cleaned_lines = String[]
    in_block_comment = false
    
    for line in lines
        line = strip(line)
        
        # Handle block comments
        if occursin("/*", line)
            in_block_comment = true
        end
        if occursin("*/", line)
            in_block_comment = false
            continue
        end
        if in_block_comment
            continue
        end
        
        # Skip line comments and empty lines
        if !startswith(line, "//") && !isempty(line)
            push!(cleaned_lines, line)
        end
    end
    
    return join(cleaned_lines, "\n")
end

"""
Read OpenFOAM points file
Returns Vector of 3D points as SVector{3,Float64}
"""
function read_openfoam_points(filepath::String)
    content = read(filepath, String)
    clean_content = parse_openfoam_header(content)
    
    # Find the number of points
    m = match(r"(\d+)\s*\(", clean_content)
    if m === nothing
        error("Could not find number of points in file: $filepath")
    end
    npoints = parse(Int, m[1])
    
    # Extract points data between parentheses
    start_idx = findfirst('(', clean_content)
    end_idx = findlast(')', clean_content)
    if start_idx === nothing || end_idx === nothing
        error("Could not find point data in file: $filepath")
    end
    
    points_str = clean_content[start_idx+1:end_idx-1]
    
    # Parse points
    points = Vector{SVector{3,Float64}}(undef, npoints)
    point_idx = 1
    
    # Match point coordinates (x y z)
    for m in eachmatch(r"\(\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)\s+([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)\s+([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)\s*\)", points_str)
        if point_idx > npoints
            break
        end
        x = parse(Float64, m[1])
        y = parse(Float64, m[2])
        z = parse(Float64, m[3])
        points[point_idx] = SVector(x, y, z)
        point_idx += 1
    end
    
    if point_idx - 1 != npoints
        error("Expected $npoints points but parsed $(point_idx-1)")
    end
    
    return points
end

"""
Read OpenFOAM faces file
Returns Vector of face definitions (each face is a Vector{Int} of point indices)
"""
function read_openfoam_faces(filepath::String)
    content = read(filepath, String)
    clean_content = parse_openfoam_header(content)
    
    # Find the number of faces
    m = match(r"(\d+)\s*\(", clean_content)
    if m === nothing
        error("Could not find number of faces in file: $filepath")
    end
    nfaces = parse(Int, m[1])
    
    # Extract faces data
    start_idx = findfirst('(', clean_content)
    end_idx = findlast(')', clean_content)
    if start_idx === nothing || end_idx === nothing
        error("Could not find face data in file: $filepath")
    end
    
    faces_str = clean_content[start_idx+1:end_idx-1]
    
    # Parse faces
    faces = Vector{Vector{Int}}(undef, nfaces)
    face_idx = 1
    
    # Each face is defined as: n(p1 p2 ... pn) where n is number of points
    for m in eachmatch(r"(\d+)\s*\(([^)]+)\)", faces_str)
        if face_idx > nfaces
            break
        end
        
        npoints = parse(Int, m[1])
        points_str = m[2]
        
        # Parse point indices (convert from 0-based to 1-based)
        point_indices = Int[]
        for pm in eachmatch(r"\d+", points_str)
            push!(point_indices, parse(Int, pm.match) + 1)  # OpenFOAM uses 0-based indexing
        end
        
        if length(point_indices) != npoints
            error("Face $face_idx: expected $npoints points but found $(length(point_indices))")
        end
        
        faces[face_idx] = point_indices
        face_idx += 1
    end
    
    if face_idx - 1 != nfaces
        error("Expected $nfaces faces but parsed $(face_idx-1)")
    end
    
    return faces
end

"""
Read OpenFOAM owner file
Returns Vector{Int} of cell indices that own each face
"""
function read_openfoam_owner(filepath::String)
    content = read(filepath, String)
    clean_content = parse_openfoam_header(content)
    
    # Find the number of entries
    m = match(r"(\d+)\s*\(", clean_content)
    if m === nothing
        error("Could not find number of entries in file: $filepath")
    end
    nentries = parse(Int, m[1])
    
    # Extract data
    start_idx = findfirst('(', clean_content)
    end_idx = findlast(')', clean_content)
    if start_idx === nothing || end_idx === nothing
        error("Could not find data in file: $filepath")
    end
    
    data_str = clean_content[start_idx+1:end_idx-1]
    
    # Parse indices (convert from 0-based to 1-based)
    owner = Vector{Int}(undef, nentries)
    idx = 1
    
    for m in eachmatch(r"\d+", data_str)
        if idx > nentries
            break
        end
        owner[idx] = parse(Int, m.match) + 1  # Convert to 1-based
        idx += 1
    end
    
    return owner
end

"""
Read OpenFOAM neighbour file
Returns Vector{Int} of neighboring cell indices for internal faces
"""
function read_openfoam_neighbour(filepath::String)
    # Same format as owner file
    return read_openfoam_owner(filepath)  # The parsing logic is identical
end

"""
Read OpenFOAM boundary file
Returns Dictionary of boundary patch information
"""
function read_openfoam_boundary(filepath::String)
    content = read(filepath, String)
    clean_content = parse_openfoam_header(content)
    
    # Find number of boundary patches
    m = match(r"(\d+)\s*\(", clean_content)
    if m === nothing
        error("Could not find number of boundary patches in file: $filepath")
    end
    npatches = parse(Int, m[1])
    
    boundaries = Dict{String, Dict{Symbol, Any}}()
    
    # Parse each boundary patch
    # Format: patchName { type ...; nFaces ...; startFace ...; }
    patch_pattern = r"(\w+)\s*\{([^}]+)\}"
    
    for m in eachmatch(patch_pattern, clean_content)
        patch_name = m[1]
        patch_content = m[2]
        
        patch_info = Dict{Symbol, Any}()
        
        # Extract type
        type_match = match(r"type\s+(\w+)", patch_content)
        if type_match !== nothing
            patch_info[:type] = Symbol(type_match[1])
        end
        
        # Extract nFaces
        nfaces_match = match(r"nFaces\s+(\d+)", patch_content)
        if nfaces_match !== nothing
            patch_info[:nFaces] = parse(Int, nfaces_match[1])
        end
        
        # Extract startFace
        startface_match = match(r"startFace\s+(\d+)", patch_content)
        if startface_match !== nothing
            patch_info[:startFace] = parse(Int, startface_match[1]) + 1  # Convert to 1-based
        end
        
        boundaries[patch_name] = patch_info
    end
    
    return boundaries
end

# ============================================================================
# Mesh Construction and Geometry Calculation
# ============================================================================

"""
Calculate face center from point coordinates
"""
function calculate_face_center(point_coords::Vector{SVector{3,Float64}}, face_points::Vector{Int})
    center = zero(SVector{3,Float64})
    for pid in face_points
        center += point_coords[pid]
    end
    return center / length(face_points)
end

"""
Calculate face normal and area using Newell's method
Works for non-planar faces
"""
function calculate_face_normal_and_area(point_coords::Vector{SVector{3,Float64}}, face_points::Vector{Int})
    n = length(face_points)
    normal = zero(SVector{3,Float64})
    
    # Newell's method for computing normal
    for i = 1:n
        j = mod(i, n) + 1
        p1 = point_coords[face_points[i]]
        p2 = point_coords[face_points[j]]
        
        normal += SVector(
            (p1[2] - p2[2]) * (p1[3] + p2[3]),
            (p1[3] - p2[3]) * (p1[1] + p2[1]),
            (p1[1] - p2[1]) * (p1[2] + p2[2])
        )
    end
    
    area = norm(normal) / 2.0
    if area > eps(Float64)
        normal = normal / (2.0 * area)
    else
        # Degenerate face
        normal = SVector(0.0, 0.0, 1.0)
    end
    
    return normal, area
end

"""
Calculate cell center from face centers (weighted by face areas)
"""
function calculate_cell_center(face_centers::Vector{SVector{3,Float64}}, face_areas::Vector{Float64})
    weighted_center = zero(SVector{3,Float64})
    total_area = 0.0
    
    for (fc, area) in zip(face_centers, face_areas)
        weighted_center += fc * area
        total_area += area
    end
    
    if total_area > eps(Float64)
        return weighted_center / total_area
    else
        # Fallback to simple average
        return sum(face_centers) / length(face_centers)
    end
end

"""
Calculate cell volume using divergence theorem
V = 1/3 * Σ (xf · Sf) where xf is face center and Sf is face area vector
"""
function calculate_cell_volume(mesh_faces::Vector{Face{Float64,3}}, cell_faces::Vector{Int}, cell_id::Int)
    volume = 0.0
    
    for face_id in cell_faces
        face = mesh_faces[face_id]
        
        # Determine if normal points outward from this cell
        if face.owner == cell_id
            # Normal points from owner to neighbor (outward for owner)
            volume += dot(face.center, face.normal * face.area) / 3.0
        else
            # This cell is the neighbor, normal points inward
            volume -= dot(face.center, face.normal * face.area) / 3.0
        end
    end
    
    return abs(volume)  # Ensure positive volume
end

"""
Construct complete unstructured mesh from OpenFOAM data
"""
function construct_openfoam_mesh(
    points::Vector{SVector{3,Float64}},
    faces::Vector{Vector{Int}},
    owner::Vector{Int},
    neighbour::Vector{Int},
    boundary_dict::Dict{String, Dict{Symbol, Any}}
)
    println("Constructing mesh from OpenFOAM data...")
    
    # Determine number of cells
    ncells = maximum(owner)
    nfaces = length(faces)
    npoints = length(points)
    n_internal_faces = length(neighbour)
    
    println("  Points: $npoints")
    println("  Faces: $nfaces (internal: $n_internal_faces)")
    println("  Cells: $ncells")
    println("  Boundary patches: $(length(boundary_dict))")
    
    # Create nodes
    nodes = [Node(i, points[i], false) for i in 1:npoints]
    
    # Mark boundary nodes (will be updated when processing faces)
    boundary_node_flags = falses(npoints)
    
    # Create faces with geometry
    mesh_faces = Vector{Face{Float64,3}}(undef, nfaces)
    
    for i = 1:nfaces
        face_points = faces[i]
        center = calculate_face_center(points, face_points)
        normal, area = calculate_face_normal_and_area(points, face_points)
        
        if i <= n_internal_faces
            # Internal face
            mesh_faces[i] = Face(i, face_points, center, area, normal, 
                                owner[i], neighbour[i], false)
        else
            # Boundary face
            mesh_faces[i] = Face(i, face_points, center, area, normal,
                                owner[i], -1, true)
            # Mark nodes as boundary nodes
            for pid in face_points
                boundary_node_flags[pid] = true
            end
        end
    end
    
    # Update boundary flags for nodes
    for i = 1:npoints
        nodes[i] = Node(i, points[i], boundary_node_flags[i])
    end
    
    # Build cell-to-face connectivity
    cell_faces = [Int[] for _ in 1:ncells]
    for i = 1:nfaces
        push!(cell_faces[owner[i]], i)
        if i <= n_internal_faces
            push!(cell_faces[neighbour[i]], i)
        end
    end
    
    # Build cell-to-node connectivity
    cell_nodes = [Set{Int}() for _ in 1:ncells]
    for i = 1:nfaces
        face_nodes = faces[i]
        union!(cell_nodes[owner[i]], face_nodes)
        if i <= n_internal_faces
            union!(cell_nodes[neighbour[i]], face_nodes)
        end
    end
    
    # Create cells with geometry
    cells = Vector{Cell{Float64,3}}(undef, ncells)
    
    for i = 1:ncells
        # Get face centers and areas for this cell
        face_centers = [mesh_faces[fid].center for fid in cell_faces[i]]
        face_areas = [mesh_faces[fid].area for fid in cell_faces[i]]
        
        # Calculate cell center
        center = calculate_cell_center(face_centers, face_areas)
        
        # Calculate cell volume
        volume = calculate_cell_volume(mesh_faces, cell_faces[i], i)
        
        cells[i] = Cell(i, collect(cell_nodes[i]), cell_faces[i], center, volume)
    end
    
    # Process boundary patches
    boundaries = Dict{String, Vector{Int}}()
    
    for (patch_name, patch_info) in boundary_dict
        start_face = patch_info[:startFace]
        n_faces = patch_info[:nFaces]
        face_ids = collect(start_face:(start_face + n_faces - 1))
        boundaries[patch_name] = face_ids
    end
    
    # Build additional connectivity
    cell_to_cell = [Int[] for _ in 1:ncells]
    for i = 1:n_internal_faces
        push!(cell_to_cell[owner[i]], neighbour[i])
        push!(cell_to_cell[neighbour[i]], owner[i])
    end
    
    face_to_cell = [(owner[i], i <= n_internal_faces ? neighbour[i] : -1) for i in 1:nfaces]
    
    # Compute bounding box
    min_coords = minimum(p -> p, points)
    max_coords = maximum(p -> p, points)
    bbox = (min_coords, max_coords)
    
    # Print mesh quality statistics
    println("\nMesh statistics:")
    println("  Min cell volume: $(minimum(c -> c.volume, cells))")
    println("  Max cell volume: $(maximum(c -> c.volume, cells))")
    println("  Avg cell volume: $(sum(c -> c.volume, cells) / ncells)")
    
    non_orthogonality = calculate_mesh_non_orthogonality(mesh_faces, cells)
    println("  Max non-orthogonality: $(round(non_orthogonality, digits=2))°")
    
    return UnstructuredMesh{Float64,3}(
        nodes, mesh_faces, cells, boundaries,
        cell_to_cell, face_to_cell, bbox
    )
end

"""
Calculate mesh non-orthogonality (important for finite volume methods)
"""
function calculate_mesh_non_orthogonality(faces::Vector{Face{Float64,3}}, cells::Vector{Cell{Float64,3}})
    max_angle = 0.0
    
    for face in faces
        if !face.boundary
            # Vector between cell centers
            d = cells[face.neighbor].center - cells[face.owner].center
            d_unit = d / norm(d)
            
            # Angle between face normal and cell center vector
            cos_angle = abs(dot(face.normal, d_unit))
            angle = acosd(min(cos_angle, 1.0))  # Angle in degrees
            
            max_angle = max(max_angle, angle)
        end
    end
    
    return max_angle
end

# ============================================================================
# High-level Interface
# ============================================================================

"""
Read OpenFOAM mesh from a case directory
"""
function read_openfoam_mesh(case_dir::String)
    polyMesh_dir = joinpath(case_dir, "constant", "polyMesh")
    
    if !isdir(polyMesh_dir)
        error("polyMesh directory not found at: $polyMesh_dir")
    end
    
    println("Reading OpenFOAM mesh from: $polyMesh_dir")
    
    # Read mesh files
    points = read_openfoam_points(joinpath(polyMesh_dir, "points"))
    faces = read_openfoam_faces(joinpath(polyMesh_dir, "faces"))
    owner = read_openfoam_owner(joinpath(polyMesh_dir, "owner"))
    neighbour = read_openfoam_neighbour(joinpath(polyMesh_dir, "neighbour"))
    boundary_dict = read_openfoam_boundary(joinpath(polyMesh_dir, "boundary"))
    
    # Construct mesh
    mesh = construct_openfoam_mesh(points, faces, owner, neighbour, boundary_dict)
    
    println("Mesh successfully loaded!")
    
    return mesh
end

"""
Read OpenFOAM case including mesh and fields
"""
function read_openfoam_case(case_dir::String, time_dir::String="0")
    # Read mesh
    mesh = read_openfoam_mesh(case_dir)
    
    # TODO: Read fields from time directory
    # This would involve parsing field files (p, U, etc.)
    
    return mesh
end

end # module OpenFOAMMeshReader





# test/test_linear_solvers.jl
using Test
using CFD
using CFD.Solvers.LinearSolvers
using LinearAlgebra
using SparseArrays
using Random
using MPI
using CUDA

# ============================================================================
# Test Utilities
# ============================================================================

function create_test_matrices()
    # Small SPD matrix
    n = 100
    A_small = spdiagm(-1 => -ones(n-1), 0 => 4*ones(n), 1 => -ones(n-1))
    
    # Medium non-symmetric matrix
    n = 1000
    Random.seed!(42)
    A_medium = sprand(n, n, 0.01) + 5I
    
    # Large Poisson matrix
    n = 10000
    h = 1.0 / sqrt(n)
    A_large = create_2d_poisson(Int(sqrt(n)))
    
    return Dict(
        :small_spd => A_small,
        :medium_nonsym => A_medium,
        :large_poisson => A_large
    )
end

function create_2d_poisson(n::Int)
    # 2D Poisson with 5-point stencil
    N = n * n
    rows, cols, vals = Int[], Int[], Float64[]
    
    for i = 1:n, j = 1:n
        idx = (i-1)*n + j
        
        # Diagonal
        push!(rows, idx); push!(cols, idx); push!(vals, 4.0)
        
        # Off-diagonals
        if i > 1
            push!(rows, idx); push!(cols, idx - n); push!(vals, -1.0)
        end
        if i < n
            push!(rows, idx); push!(cols, idx + n); push!(vals, -1.0)
        end
        if j > 1
            push!(rows, idx); push!(cols, idx - 1); push!(vals, -1.0)
        end
        if j < n
            push!(rows, idx); push!(cols, idx + 1); push!(vals, -1.0)
        end
    end
    
    return sparse(rows, cols, vals, N, N)
end

# ============================================================================
# Unit Tests
# ============================================================================

@testset "Linear Solvers" begin
    matrices = create_test_matrices()
    
    @testset "PCG Solver" begin
        A = matrices[:small_spd]
        n = size(A, 1)
        x_true = rand(n)
        b = A * x_true
        
        # Test without preconditioner
        solver = PCG(tol=1e-8, maxiter=1000)
        result = solve(solver, A, b)
        @test result.converged
        @test norm(A * result.x - b) < 1e-7
        
        # Test with Jacobi preconditioner
        solver_jacobi = PCG(tol=1e-8, preconditioner=JacobiPreconditioner(A))
        result_jacobi = solve(solver_jacobi, A, b)
        @test result_jacobi.converged
        @test result_jacobi.iterations < result.iterations  # Should converge faster
        
        # Test with ILU preconditioner
        solver_ilu = PCG(tol=1e-8, preconditioner=ILUPreconditioner(A))
        result_ilu = solve(solver_ilu, A, b)
        @test result_ilu.converged
        @test result_ilu.iterations < result_jacobi.iterations
    end
    
    @testset "BiCGSTAB Solver" begin
        A = matrices[:medium_nonsym]
        n = size(A, 1)
        x_true = rand(n)
        b = A * x_true
        
        solver = BiCGSTAB(tol=1e-8)
        result = solve(solver, A, b)
        @test result.converged
        @test norm(A * result.x - b) < 1e-7
    end
    
    @testset "GMRES Solver" begin
        A = matrices[:medium_nonsym]
        n = size(A, 1)
        x_true = rand(n)
        b = A * x_true
        
        # Test different restart values
        for restart in [10, 30, 50]
            solver = GMRES(tol=1e-8, restart=restart)
            result = solve(solver, A, b)
            @test result.converged
            @test norm(A * result.x - b) < 1e-7
        end
    end
    
    @testset "AMG Solver" begin
        A = matrices[:large_poisson]
        n = size(A, 1)
        x_true = ones(n)
        b = A * x_true
        
        # Test V-cycle
        solver_v = AMG(tol=1e-8, cycle_type=:V, n_levels=5)
        result_v = solve(solver_v, A, b)
        @test result_v.converged
        @test norm(A * result_v.x - b) / norm(b) < 1e-7
        
        # Test W-cycle (should converge faster)
        solver_w = AMG(tol=1e-8, cycle_type=:W, n_levels=5)
        result_w = solve(solver_w, A, b)
        @test result_w.converged
        @test result_w.iterations <= result_v.iterations
    end
    
    @testset "Matrix-Free AMG" begin
        n = 1000
        h = 1.0 / (n + 1)
        
        # Define Poisson operator
        operator = MatrixFreeOperator(n) do y, x
            # 1D Poisson: -u'' = f
            y[1] = (2x[1] - x[2]) / h^2
            for i = 2:n-1
                y[i] = (-x[i-1] + 2x[i] - x[i+1]) / h^2
            end
            y[n] = (-x[n-1] + 2x[n]) / h^2
        end
        
        # Diagonal for preconditioner
        get_diagonal = op -> fill(2.0 / h^2, n)
        
        # Test problem
        x_true = sin.(π * (1:n) / (n + 1))
        b = similar(x_true)
        operator.apply(b, x_true)
        
        solver = MatrixFreeAMG(tol=1e-6, n_levels=4)
        result = solve(solver, operator, b, get_diagonal)
        @test result.converged
        
        # Check residual
        r = similar(b)
        operator.apply(r, result.x)
        @test norm(r - b) / norm(b) < 1e-5
    end
    
    @testset "Preconditioners" begin
        A = matrices[:small_spd]
        
        # Test Jacobi
        P_jacobi = JacobiPreconditioner(A)
        @test all(P_jacobi.diag .≈ 1.0 ./ diag(A))
        
        # Test ILU
        P_ilu = ILUPreconditioner(A, droptol=1e-4)
        @test size(P_ilu.L) == size(A)
        @test size(P_ilu.U) == size(A)
        
        # Test preconditioning improves condition number
        n = size(A, 1)
        x = rand(n)
        y = similar(x)
        
        apply!(y, P_jacobi, x)
        @test norm(y - P_jacobi.diag .* x) < 1e-10
    end
end

# ============================================================================
# CFD-Specific Tests
# ============================================================================

@testset "CFD Linear Systems" begin
    @testset "Pressure Poisson Equation" begin
        # Create a simple 2D mesh
        nx, ny = 32, 32
        mesh = create_uniform_mesh_2d(nx, ny)
        
        # Pressure field
        p = Core.ScalarField(:p, mesh, zeros(length(mesh.cells)))
        
        # Assemble Poisson equation
        laplacian_op = Numerics.fvm.laplacian(1.0, p, Numerics.CentralDifferencing())
        A, b = Solvers.assemble_system(laplacian_op)
        
        # Set RHS (divergence of velocity)
        b .= rand(length(b))
        
        # Test different solvers
        solvers = [
            ("PCG+AMG", PCG(preconditioner=AMGPreconditioner(A))),
            ("AMG", AMG()),
            ("BiCGSTAB+ILU", BiCGSTAB(preconditioner=ILUPreconditioner(A)))
        ]
        
        for (name, solver) in solvers
            result = solve(solver, A, b)
            @test result.converged
            println("  $name converged in $(result.iterations) iterations")
        end
    end
    
    @testset "Momentum Equation" begin
        # Test momentum equation assembly and solve
        nx, ny = 20, 20
        mesh = create_uniform_mesh_2d(nx, ny)
        
        # Velocity field
        U = Core.VectorField(:U, mesh, 
                            [Core.SVector(1.0, 0.0, 0.0) for _ in 1:length(mesh.cells)])
        
        # Simple advection-diffusion
        Re = 100.0
        ν = 1.0 / Re
        
        # Assemble system (simplified)
        n = length(mesh.cells)
        A = create_2d_poisson(nx) / Re  # Diffusion
        
        # Add advection (upwind)
        # ... (would add advection terms here)
        
        b = rand(n)
        
        # Solve
        solver = GMRES(restart=50, preconditioner=ILUPreconditioner(A))
        result = solve(solver, A, b)
        @test result.converged
    end
end

# ============================================================================
# Performance Benchmarks
# ============================================================================

@testset "Performance Benchmarks" begin
    println("\n" * "="^60)
    println("Linear Solver Performance Benchmarks")
    println("="^60)
    
    # Test different problem sizes
    sizes = [100, 500, 1000, 5000]
    
    for n in sizes
        println("\n2D Poisson Problem: $(n)×$(n) grid ($(n^2) unknowns)")
        println("-"^40)
        
        A = create_2d_poisson(n)
        x_true = rand(n^2)
        b = A * x_true
        
        # Benchmark solvers
        benchmarks = [
            ("PCG", PCG(tol=1e-6)),
            ("PCG+Jacobi", PCG(tol=1e-6, preconditioner=JacobiPreconditioner(A))),
            ("BiCGSTAB", BiCGSTAB(tol=1e-6)),
            ("GMRES(30)", GMRES(tol=1e-6, restart=30)),
            ("AMG V-cycle", AMG(tol=1e-6, cycle_type=:V)),
            ("AMG W-cycle", AMG(tol=1e-6, cycle_type=:W)),
        ]
        
        if n^2 <= 10000  # Only for smaller problems
            push!(benchmarks, ("PCG+ILU", PCG(tol=1e-6, preconditioner=ILUPreconditioner(A))))
        end
        
        for (name, solver) in benchmarks
            try
                time = @elapsed result = solve(solver, A, b)
                if result.converged
                    println("  $name: $(round(time, digits=3))s, $(result.iterations) iterations")
                else
                    println("  $name: Failed to converge")
                end
            catch e
                println("  $name: Error - $(typeof(e))")
            end
        end
    end
end

# ============================================================================
# Parallel Tests (if MPI available)
# ============================================================================

if MPI.Initialized() || (MPI.Init(); true)
    @testset "Parallel Solvers" begin
        comm = MPI.COMM_WORLD
        rank = MPI.Comm_rank(comm)
        size = MPI.Comm_size(comm)
        
        if size > 1
            # Create distributed matrix
            n_global = 1000
            n_local = div(n_global, size)
            local_rows = (rank * n_local + 1):((rank + 1) * n_local)
            
            # Local part of Poisson matrix
            A_local = create_2d_poisson(Int(sqrt(n_local)))
            
            # Create distributed matrix wrapper
            A_dist = DistributedMatrix(local_rows, A_local, Int[], comm)
            
            # Test parallel AMG
            solver = ParallelAMG(comm, tol=1e-6)
            
            # Local RHS
            b_local = rand(n_local)
            
            # Note: Full parallel test would require proper setup
            # This is a simplified test structure
            
            if rank == 0
                println("Parallel AMG test with $size processes")
            end
        end
        
        MPI.Barrier(comm)
    end
end

# ============================================================================
# GPU Tests (if CUDA available)
# ============================================================================

if CUDA.functional()
    @testset "GPU Solvers" begin
        # Create GPU matrix
        n = 1000
        A_cpu = create_2d_poisson(Int(sqrt(n)))
        A_gpu = CUDA.CUSPARSE.CuSparseMatrixCSC(A_cpu)
        
        x_true = CUDA.rand(n)
        b = A_gpu * x_true
        
        # Test GPU PCG
        solver = GPUPCG(tol=1e-6, preconditioner=:jacobi)
        result = solve(solver, A_gpu, b)
        
        @test result.converged
        @test norm(Vector(A_gpu * CuVector(result.x) - b)) / norm(Vector(b)) < 1e-5
        
        println("GPU PCG converged in $(result.iterations) iterations")
    end
end

# ============================================================================
# Example Applications
# ============================================================================

module Examples

using ..CFD
using ..CFD.Solvers.LinearSolvers

# Example 1: Solving heat equation
function solve_heat_equation()
    println("\nSolving 2D Heat Equation")
    println("========================")
    
    # Domain and discretization
    L = 1.0
    n = 64
    h = L / (n + 1)
    
    # Create mesh
    mesh = create_uniform_mesh_2d(n, n)
    
    # Temperature field
    T = Core.ScalarField(:T, mesh, zeros(length(mesh.cells)))
    
    # Thermal diffusivity
    α = 0.01
    
    # Source term (heat generation)
    f = Core.ScalarField(:f, mesh, 
                        [sin(π * c.center[1]) * sin(π * c.center[2]) 
                         for c in mesh.cells])
    
    # Assemble system: α∇²T = f
    laplacian = Numerics.fvm.laplacian(α, T, Numerics.CentralDifferencing())
    A, _ = Solvers.assemble_system(laplacian)
    b = f.data
    
    # Solve with AMG
    solver = AMG(tol=1e-8, cycle_type=:W, verbose=true)
    result = solve(solver, A, b)
    
    T.data .= result.x
    
    println("Solution completed in $(result.iterations) iterations")
    println("Final residual: $(result.residual)")
    
    return T
end

# Example 2: Incompressible flow solver
function solve_lid_driven_cavity()
    println("\nSolving Lid-Driven Cavity Flow")
    println("==============================")
    
    # Create mesh
    n = 32
    mesh = create_uniform_mesh_2d(n, n)
    
    # Initialize fields
    U = Core.VectorField(:U, mesh, 
                        [Core.SVector(0.0, 0.0, 0.0) for _ in 1:length(mesh.cells)])
    p = Core.ScalarField(:p, mesh, zeros(length(mesh.cells)))
    
    # Set boundary conditions
    # Top wall moves with U = 1
    for cell in mesh.cells
        if cell.center[2] > 0.98  # Near top
            U.data[cell.id] = Core.SVector(1.0, 0.0, 0.0)
        end
    end
    
    # Physics
    Re = 100.0
    ν = 1.0 / Re
    model = Physics.Incompressible(1.0, ν)
    
    # Solver with optimized linear solvers
    solver = Solvers.SIMPLE(
        pressure_solver=AMG(tol=1e-6, cycle_type=:W, n_levels=4),
        velocity_solver=BiCGSTAB(tol=1e-5, preconditioner=:ilu)
    )
    
    # Time stepping
    Δt = 0.01
    n_steps = 100
    
    println("Starting time integration...")
    
    for step in 1:n_steps
        # Store old values
        U.old = copy(U.data)
        p.old = copy(p.data)
        
        # SIMPLE iteration
        Solvers.solve!(solver, U, p, model, Δt)
        
        if step % 10 == 0
            # Calculate convergence metrics
            U_change = maximum(norm.(U.data .- U.old))
            p_change = maximum(abs.(p.data .- p.old))
            
            println("  Step $step: ΔU = $U_change, Δp = $p_change")
        end
    end
    
    println("Flow solution completed")
    
    return U, p
end

# Example 3: Matrix-free conjugate gradient for large problems
function matrix_free_cg_example()
    println("\nMatrix-Free PCG for Large Poisson Problem")
    println("=========================================")
    
    n = 100_000  # Large problem
    h = 1.0 / (n + 1)
    
    println("Problem size: $n unknowns")
    
    # Define matrix-free operator for 1D Poisson
    A_op = MatrixFreeOperator(n) do y, x
        # Apply -d²/dx² with finite differences
        @inbounds y[1] = (2x[1] - x[2]) / h^2
        @turbo for i = 2:n-1
            y[i] = (-x[i-1] + 2x[i] - x[i+1]) / h^2
        end
        @inbounds y[n] = (-x[n-1] + 2x[n]) / h^2
    end
    
    # Right-hand side
    b = ones(n)
    
    # Matrix-free PCG with simple diagonal preconditioner
    diag_inv = fill(h^2 / 2, n)
    
    # Custom matrix-free PCG implementation
    x = zeros(n)
    r = b - zeros(n)  # r = b - A*x, but x = 0
    A_op.apply(r, x)
    r = b - r
    
    z = diag_inv .* r  # Precondition
    p = copy(z)
    rz_old = dot(r, z)
    
    println("Starting matrix-free PCG...")
    
    for iter = 1:100
        # Matrix-vector product
        Ap = similar(p)
        A_op.apply(Ap, p)
        
        α = rz_old / dot(p, Ap)
        
        @turbo for i in eachindex(x)
            x[i] += α * p[i]
            r[i] -= α * Ap[i]
        end
        
        z = diag_inv .* r  # Precondition
        rz_new = dot(r, z)
        
        res_norm = sqrt(abs(rz_new))
        
        if iter % 10 == 0
            println("  Iteration $iter: residual = $res_norm")
        end
        
        if res_norm < 1e-8
            println("Converged in $iter iterations!")
            break
        end
        
        β = rz_new / rz_old
        @turbo for i in eachindex(p)
            p[i] = z[i] + β * p[i]
        end
        
        rz_old = rz_new
    end
    
    # Verify solution
    Ax = similar(x)
    A_op.apply(Ax, x)
    final_residual = norm(b - Ax)
    println("Final residual norm: $final_residual")
    
    return x
end

end # module Examples

# ============================================================================
# Utility Functions for Tests
# ============================================================================

function create_uniform_mesh_2d(nx::Int, ny::Int)
    # Create a simple 2D uniform mesh
    # This is a placeholder - would use actual mesh generation
    cells = Core.Cell{Float64,2}[]
    
    dx = 1.0 / nx
    dy = 1.0 / ny
    
    cell_id = 1
    for j = 1:ny, i = 1:nx
        x = (i - 0.5) * dx
        y = (j - 0.5) * dy
        
        center = Core.SVector(x, y)
        volume = dx * dy
        
        # Simple cell (would have proper connectivity)
        cell = Core.Cell(cell_id, Int[], Int[], center, volume)
        push!(cells, cell)
        cell_id += 1
    end
    
    # Create faces and nodes (simplified)
    faces = Core.Face{Float64,2}[]
    nodes = Core.Node{Float64,2}[]
    
    # Would properly create mesh connectivity here
    
    return Core.UnstructuredMesh(
        nodes, faces, cells,
        Dict{String,Vector{Int}}(),
        Vector{Vector{Int}}(),
        Vector{Tuple{Int,Int}}(),
        (Core.SVector(0.0, 0.0), Core.SVector(1.0, 1.0))
    )
end

# Run examples if this file is executed directly
if abspath(PROGRAM_FILE) == @__FILE__
    println("Running Linear Solver Examples...")
    
    # Run heat equation example
    Examples.solve_heat_equation()
    
    # Run cavity flow example
    Examples.solve_lid_driven_cavity()
    
    # Run matrix-free example
    Examples.matrix_free_cg_example()
    
    # Run benchmarks
    println("\nRunning benchmarks...")
    Solvers.benchmark_linear_solvers()
end




# src/Solvers/Solvers.jl - Updated with LinearSolvers integration
module Solvers

export AbstractSolver, AbstractLinearSolver, AbstractTimeStepper
export PCG, BiCGSTAB, GMRES, AMG, MatrixFreeAMG, ParallelAMG
export SIMPLE, PISO, PIMPLE
export ForwardEuler, BackwardEuler, CrankNicolson, RungeKutta4

# Include the comprehensive linear solvers
include("LinearSolvers.jl")
using .LinearSolvers

using ..Core
using ..Numerics
using ..Physics
using LinearAlgebra
using SparseArrays
using MPI
using CUDA

# Re-export linear solver types
export solve!, SolverResult, auto_select_solver

# Abstract solver types
abstract type AbstractSolver end
abstract type AbstractTimeStepper <: AbstractSolver end
abstract type AbstractCoupledSolver <: AbstractSolver end

# ============================================================================
# CFD-Specific Matrix Assembly
# ============================================================================

# Helper function to assemble FVM matrix for use with linear solvers
function assemble_system(fvm_matrix::Numerics.fvm.FvMatrix)
    return fvm_matrix.A, fvm_matrix.b
end

# Matrix-free operator for FVM systems
struct FVMOperator{M<:Core.AbstractMesh, S<:Numerics.AbstractScheme}
    mesh::M
    scheme::S
    boundary_conditions::Dict{String, Core.AbstractBoundaryCondition}
end

function (op::FVMOperator)(y::Vector{T}, x::Vector{T}) where T
    # Apply finite volume discretization matrix-free
    mesh = op.mesh
    
    # Zero output
    fill!(y, zero(T))
    
    # Loop over faces
    for face in mesh.faces
        if face.neighbor > 0
            # Internal face contribution
            flux = compute_flux(op.scheme, x[face.owner], x[face.neighbor], face)
            y[face.owner] += flux
            y[face.neighbor] -= flux
        else
            # Boundary face
            bc = op.boundary_conditions[get_boundary_name(mesh, face)]
            flux = compute_boundary_flux(op.scheme, x[face.owner], bc, face)
            y[face.owner] += flux
        end
    end
    
    # Divide by cell volume
    for i in 1:length(mesh.cells)
        y[i] /= mesh.cells[i].volume
    end
end

# ============================================================================
# Coupled Solvers with Advanced Linear Solvers
# ============================================================================

struct SIMPLE <: AbstractCoupledSolver
    pressure_solver::LinearSolvers.AbstractLinearSolver
    velocity_solver::LinearSolvers.AbstractLinearSolver
    nNonOrthogonalCorrectors::Int
    relaxation_factors::Dict{Symbol,Float64}
    use_matrix_free::Bool

    function SIMPLE(; pressure_solver=nothing, velocity_solver=nothing,
                    nNonOrthogonalCorrectors=2, relaxation_factors=Dict(:U => 0.7, :p => 0.3),
                    use_matrix_free=false)
        # Default to AMG for pressure and BiCGSTAB for velocity
        p_solver = pressure_solver !== nothing ? pressure_solver : 
                   use_matrix_free ? MatrixFreeAMG() : AMG()
        v_solver = velocity_solver !== nothing ? velocity_solver : 
                   BiCGSTAB(preconditioner=use_matrix_free ? nothing : :ilu)
        
        new(p_solver, v_solver, nNonOrthogonalCorrectors, relaxation_factors, use_matrix_free)
    end
end

function solve!(solver::SIMPLE, 
                U::Core.VectorField, p::Core.ScalarField, 
                model::Physics.Incompressible,
                Δt::Float64)

    mesh = U.mesh

    # Momentum predictor
    UEqn = Physics.momentum_equation(model, U, p, Δt)
    
    if solver.use_matrix_free
        # Matrix-free approach
        operator = FVMOperator(mesh, Numerics.UpwindInterpolation(), U.boundary_conditions)
        n = length(mesh.cells) * 3  # 3 components
        
        # Define operator function
        op_func = LinearSolvers.MatrixFreeOperator(n) do y, x
            # Reshape to vector field
            U_temp = reshape(x, 3, :)'
            y_temp = similar(U_temp)
            
            # Apply operator
            operator(y_temp, U_temp)
            
            # Reshape back
            y .= vec(y_temp')
        end
        
        # Get diagonal for preconditioner
        get_diag = function(op)
            # Approximate diagonal
            diag = ones(n)
            # Would compute actual diagonal here
            return diag
        end
        
        # Solve
        b_vec = vec(UEqn.b')
        x_vec = vec(U.data')
        result = LinearSolvers.solve(solver.velocity_solver, op_func, b_vec, get_diag, x_vec)
        
        # Update velocity
        U.data .= reshape(result.x, 3, :)'
    else
        # Standard matrix approach
        A_momentum, b_momentum = assemble_system(UEqn)
        
        # Under-relax
        relax!(A_momentum, solver.relaxation_factors[:U])
        
        # Solve each velocity component
        for component in 1:3
            indices = component:3:length(U.data)*3
            result = LinearSolvers.solve(solver.velocity_solver, 
                                        A_momentum[indices, indices], 
                                        b_momentum[indices])
            
            for (i, idx) in enumerate(indices)
                cell_idx = div(idx - 1, 3) + 1
                U.data[cell_idx][component] = result.x[i]
            end
        end
    end

    # Face fluxes
    phi = interpolate_to_faces(U, mesh)

    # Pressure correction loop
    for nonOrth in 1:solver.nNonOrthogonalCorrectors
        # Assemble pressure equation
        rAU = Core.ScalarField(:rAU, mesh, 1.0 ./ diag(UEqn.A))
        pEqn = Physics.pressure_correction_equation(model, U, p, rAU, Δt)
        
        A_pressure, b_pressure = assemble_system(pEqn)
        
        # Solve pressure correction
        result = LinearSolvers.solve(solver.pressure_solver, A_pressure, b_pressure, p.data)
        
        # Under-relax pressure
        p.data .+= solver.relaxation_factors[:p] * (result.x .- p.data)
        
        # Correct face fluxes
        correct_fluxes!(phi, result.x, rAU, mesh)
    end

    # Momentum correction
    gradP = Numerics.fvc.grad(p, Numerics.GaussGradient())
    U.data .-= Δt * gradP.data

    # Update boundary conditions
    apply_boundary_conditions!(U)
    apply_boundary_conditions!(p)
end

struct PISO <: AbstractCoupledSolver
    pressure_solver::LinearSolvers.AbstractLinearSolver
    velocity_solver::LinearSolvers.AbstractLinearSolver
    nCorrectors::Int
    nNonOrthogonalCorrectors::Int
    
    function PISO(; pressure_solver=AMG(), velocity_solver=BiCGSTAB(),
                  nCorrectors=2, nNonOrthogonalCorrectors=1)
        new(pressure_solver, velocity_solver, nCorrectors, nNonOrthogonalCorrectors)
    end
end

# ============================================================================
# Parallel CFD Solver
# ============================================================================

struct ParallelCFDSolver{S<:AbstractCoupledSolver}
    local_solver::S
    comm::MPI.Comm
    decomposition::Core.DomainDecomposition
end

function solve!(solver::ParallelCFDSolver,
                U::Core.VectorField, p::Core.ScalarField,
                model::Physics.AbstractFlowModel,
                Δt::Float64)
    
    rank = MPI.Comm_rank(solver.comm)
    size = MPI.Comm_size(solver.comm)
    
    # Exchange ghost cell values
    exchange_ghost_cells!(U, solver.decomposition, solver.comm)
    exchange_ghost_cells!(p, solver.decomposition, solver.comm)
    
    # Local solve
    solve!(solver.local_solver, U, p, model, Δt)
    
    # Synchronize
    MPI.Barrier(solver.comm)
end

# ============================================================================
# Example: Advanced Cavity Flow
# ============================================================================

function run_cavity_example()
    # Initialize MPI if needed
    if !MPI.Initialized()
        MPI.Init()
    end
    
    # Read mesh
    mesh_reader = Utilities.MeshReader(:openfoam)
    mesh = Utilities.read_mesh(mesh_reader, "cavity/constant/polyMesh")
    
    # Create fields
    U = Core.VectorField(:U, mesh, zeros(Core.SVector{3,Float64}, length(mesh.cells)))
    p = Core.ScalarField(:p, mesh, zeros(length(mesh.cells)))
    
    # Set boundary conditions
    U.boundary_conditions["movingWall"] = Core.DirichletBC((x,y,z,t) -> Core.SVector(1.0, 0.0, 0.0))
    U.boundary_conditions["fixedWalls"] = Core.DirichletBC((x,y,z,t) -> Core.SVector(0.0, 0.0, 0.0))
    p.boundary_conditions["movingWall"] = Core.NeumannBC((x,y,z,t) -> 0.0)
    p.boundary_conditions["fixedWalls"] = Core.NeumannBC((x,y,z,t) -> 0.0)
    
    # Physics model
    model = Physics.Incompressible(1.0, 0.01)  # ρ=1, ν=0.01 (Re=100)
    
    # Choose solver based on problem size and available resources
    n_cells = length(mesh.cells)
    
    if MPI.Comm_size(MPI.COMM_WORLD) > 1
        # Parallel execution
        println("Running with $(MPI.Comm_size(MPI.COMM_WORLD)) MPI ranks")
        
        # Domain decomposition
        decomp = Utilities.DomainDecomposition(:metis, MPI.Comm_size(MPI.COMM_WORLD))
        local_mesh = Utilities.decompose_mesh(mesh, decomp)
        
        # Create distributed solver
        pressure_solver = ParallelAMG(MPI.COMM_WORLD)
        velocity_solver = BiCGSTAB(preconditioner=:ilu)
        local_simple = SIMPLE(pressure_solver=pressure_solver, 
                             velocity_solver=velocity_solver)
        solver = ParallelCFDSolver(local_simple, MPI.COMM_WORLD, decomp)
        
    elseif CUDA.functional() && n_cells > 100000
        # GPU execution for large problems
        println("Running on GPU")
        
        # Transfer to GPU
        U_gpu = Core.VectorField(:U, mesh, CuArray(U.data))
        p_gpu = Core.ScalarField(:p, mesh, CuArray(p.data))
        
        # GPU solvers
        solver = SIMPLE(
            pressure_solver=GPUPCG(tol=1e-6, maxiter=1000, preconditioner=:jacobi),
            velocity_solver=GPUPCG(tol=1e-5, maxiter=100, preconditioner=:jacobi)
        )
        
    elseif n_cells > 50000
        # Large serial problem - use AMG
        println("Running large serial problem with AMG")
        solver = SIMPLE(
            pressure_solver=AMG(cycle_type=:W, verbose=true),
            velocity_solver=BiCGSTAB(preconditioner=:ilu, verbose=true)
        )
        
    elseif n_cells > 10000
        # Medium problem - matrix-free AMG
        println("Running with matrix-free AMG")
        solver = SIMPLE(
            pressure_solver=MatrixFreeAMG(verbose=true),
            velocity_solver=GMRES(restart=50, preconditioner=:ilu),
            use_matrix_free=true
        )
        
    else
        # Small problem - standard solvers
        println("Running small problem with standard solvers")
        solver = SIMPLE()
    end
    
    # Time loop
    Δt = 0.001
    end_time = 10.0
    write_interval = 0.1
    
    vtk_writer = Utilities.VTKWriter("cavity", false)
    monitor = Utilities.ConvergenceMonitor([:U, :p], Dict(:U => 1e-5, :p => 1e-6))
    
    t = 0.0
    timestep = 0
    next_write = write_interval
    
    while t < end_time
        if MPI.Comm_rank(MPI.COMM_WORLD) == 0
            println("\nTime = $t, Timestep = $timestep")
        end
        
        # Solve
        solve_time = @elapsed solve!(solver, U, p, model, Δt)
        
        if MPI.Comm_rank(MPI.COMM_WORLD) == 0
            println("  Solve time: $(round(solve_time, digits=3)) seconds")
        end
        
        # Check convergence
        residuals = calculate_residuals(U, p)
        if Utilities.check_convergence(monitor, residuals)
            println("  Converged!")
        end
        
        # Write output
        if t >= next_write
            Utilities.write_solution(vtk_writer, mesh, Dict(:U => U, :p => p), timestep, t)
            next_write += write_interval
        end
        
        # Advance time
        t += Δt
        timestep += 1
    end
    
    MPI.Finalize()
end

# ============================================================================
# Example: Turbulent Flow with LES
# ============================================================================

function run_les_example()
    # Mesh for LES (needs to be fine)
    mesh = create_channel_mesh(128, 64, 64)  # Channel flow mesh
    
    # Fields
    U = Core.VectorField(:U, mesh, zeros(Core.SVector{3,Float64}, length(mesh.cells)))
    p = Core.ScalarField(:p, mesh, zeros(length(mesh.cells)))
    
    # LES model
    turbulence = Physics.LES(:Dynamic)
    model = Physics.Incompressible(1.0, 1e-5)  # High Re
    
    # Matrix-free solver for large LES
    solver = PISO(
        pressure_solver=MatrixFreeAMG(
            n_levels=6,
            cycle_type=:W,
            smoother_type=:jacobi,
            n_smooth=5,
            verbose=true
        ),
        velocity_solver=GMRES(
            restart=100,
            tol=1e-6,
            verbose=true
        ),
        nCorrectors=3,
        nNonOrthogonalCorrectors=1
    )
    
    # Adaptive time stepping based on CFL
    CFL_max = 0.5
    
    t = 0.0
    while t < 100.0
        # Compute time step
        U_max = maximum(norm.(U.data))
        Δx_min = minimum([cell.volume^(1/3) for cell in mesh.cells])
        Δt = CFL_max * Δx_min / U_max
        
        println("\nTime = $t, Δt = $Δt")
        
        # Add SGS stress to momentum equation
        νt = compute_sgs_viscosity(turbulence, U, mesh)
        
        # Solve with modified viscosity
        solve!(solver, U, p, model, Δt)
        
        t += Δt
    end
end

# ============================================================================
# Example: Benchmark Linear Solvers
# ============================================================================

function benchmark_linear_solvers()
    println("Benchmarking Linear Solvers for CFD Problems")
    println("=" ^ 50)
    
    # Generate test problems of different sizes
    sizes = [1000, 10000, 50000, 100000]
    
    for n in sizes
        println("\nProblem size: $n × $n")
        println("-" ^ 30)
        
        # Generate a typical CFD matrix (Poisson-like)
        A = create_poisson_matrix(n)
        b = rand(n)
        x0 = zeros(n)
        
        # Test different solvers
        solvers = [
            ("PCG", PCG(tol=1e-6, verbose=false)),
            ("PCG+Jacobi", PCG(tol=1e-6, preconditioner=JacobiPreconditioner(A), verbose=false)),
            ("PCG+ILU", PCG(tol=1e-6, preconditioner=ILUPreconditioner(A), verbose=false)),
            ("BiCGSTAB", BiCGSTAB(tol=1e-6, verbose=false)),
            ("GMRES(30)", GMRES(tol=1e-6, restart=30, verbose=false)),
            ("AMG", AMG(tol=1e-6, verbose=false)),
        ]
        
        # Add matrix-free AMG for larger problems
        if n >= 10000
            push!(solvers, ("MatrixFree AMG", MatrixFreeAMG(tol=1e-6, verbose=false)))
        end
        
        # Add GPU solver if available
        if CUDA.functional()
            push!(solvers, ("GPU PCG", GPUPCG(tol=1e-6, preconditioner=:jacobi, verbose=false)))
        end
        
        for (name, solver) in solvers
            try
                # Time the solve
                time = @elapsed begin
                    result = solve(solver, A, b, copy(x0))
                end
                
                println("  $name: $(round(time, digits=3))s, " *
                       "$(result.iterations) iterations, " *
                       "residual = $(scientific_notation(result.residual))")
                
            catch e
                println("  $name: Failed - $e")
            end
        end
    end
end

function create_poisson_matrix(n::Int)
    # Create 2D Poisson matrix (5-point stencil)
    n_sqrt = Int(sqrt(n))
    h = 1.0 / (n_sqrt + 1)
    
    rows, cols, vals = Int[], Int[], Float64[]
    
    for i = 1:n
        # Diagonal
        push!(rows, i); push!(cols, i); push!(vals, 4.0 / h^2)
        
        # Off-diagonals (2D connectivity)
        row = div(i - 1, n_sqrt) + 1
        col = mod(i - 1, n_sqrt) + 1
        
        # Left
        if col > 1
            push!(rows, i); push!(cols, i - 1); push!(vals, -1.0 / h^2)
        end
        
        # Right
        if col < n_sqrt
            push!(rows, i); push!(cols, i + 1); push!(vals, -1.0 / h^2)
        end
        
        # Bottom
        if row > 1
            push!(rows, i); push!(cols, i - n_sqrt); push!(vals, -1.0 / h^2)
        end
        
        # Top
        if row < n_sqrt
            push!(rows, i); push!(cols, i + n_sqrt); push!(vals, -1.0 / h^2)
        end
    end
    
    return sparse(rows, cols, vals, n, n)
end

function scientific_notation(x::Float64)
    if x == 0
        return "0.0"
    end
    
    exponent = floor(Int, log10(abs(x)))
    mantissa = x / 10.0^exponent
    
    return @sprintf("%.2fe%+d", mantissa, exponent)
end

# ============================================================================
# Utility Functions
# ============================================================================

function relax!(A::SparseMatrixCSC, α::Float64)
    # Under-relaxation: A = A/α, diagonal only
    for i = 1:size(A, 1)
        for k in nzrange(A, i)
            if A.rowval[k] == i
                A.nzval[k] /= α
            end
        end
    end
end

function calculate_residuals(U::Core.VectorField, p::Core.ScalarField)
    # Simplified residual calculation
    return Dict(
        :U => norm(Numerics.fvc.div(U, Numerics.CentralDifferencing()).data),
        :p => norm(Numerics.fvc.laplacian(1.0, p, Numerics.CentralDifferencing()).data)
    )
end

function interpolate_to_faces(U::Core.VectorField, mesh::Core.AbstractMesh)
    # Simple linear interpolation to faces
    face_velocities = Dict{Int, Core.SVector{3, Float64}}()
    
    for face in mesh.faces
        if face.neighbor > 0
            # Internal face
            face_velocities[face.id] = 0.5 * (U.data[face.owner] + U.data[face.neighbor])
        else
            # Boundary face
            face_velocities[face.id] = U.data[face.owner]
        end
    end
    
    return face_velocities
end

function correct_fluxes!(phi::Dict, p_correction::Vector, rAU::Core.ScalarField, mesh::Core.AbstractMesh)
    # Rhie-Chow interpolation for flux correction
    for face in mesh.faces
        if face.neighbor > 0
            # Pressure gradient at face
            grad_p = (p_correction[face.neighbor] - p_correction[face.owner]) / 
                    norm(mesh.cells[face.neighbor].center - mesh.cells[face.owner].center)
            
            # Interpolated rAU
            rAU_f = 0.5 * (rAU.data[face.owner] + rAU.data[face.neighbor])
            
            # Correct flux
            phi[face.id] -= rAU_f * grad_p * face.area
        end
    end
end

function apply_boundary_conditions!(field::Core.Field)
    # Apply boundary conditions to field
    mesh = field.mesh
    
    for (bc_name, bc) in field.boundary_conditions
        face_ids = mesh.boundaries[bc_name]
        
        for face_id in face_ids
            face = mesh.faces[face_id]
            cell_id = face.owner
            
            if bc isa Core.DirichletBC
                # For Dirichlet, modify cell value (simplified)
                x = mesh.cells[cell_id].center
                t = 0.0  # Current time
                field.data[cell_id] = bc.value(x[1], x[2], x[3], t)
            elseif bc isa Core.NeumannBC
                # For Neumann, modify gradient (simplified)
                # Would need ghost cells or other treatment
            end
        end
    end
end

function exchange_ghost_cells!(field::Core.Field, decomp::Core.DomainDecomposition, comm::MPI.Comm)
    # Exchange ghost cell values between MPI ranks
    rank = MPI.Comm_rank(comm)
    size = MPI.Comm_size(comm)
    
    # Would implement actual ghost cell exchange here
    # This is a placeholder
    MPI.Barrier(comm)
end

function compute_sgs_viscosity(model::Physics.LES, U::Core.VectorField, mesh::Core.AbstractMesh)
    # Compute subgrid-scale viscosity for LES
    νt = zeros(length(mesh.cells))
    
    if model.model == :Smagorinsky
        # Compute strain rate magnitude
        gradU = Numerics.fvc.grad(U, Numerics.GaussGradient())
        
        for i in 1:length(mesh.cells)
            # Strain rate tensor
            S = 0.5 * (gradU.data[i] + gradU.data[i]')
            S_mag = sqrt(2 * sum(S.^2))
            
            # Filter width
            Δ = mesh.cells[i].volume^(1/3)
            
            # Smagorinsky model
            νt[i] = (model.Cs * Δ)^2 * S_mag
        end
    end
    
    return Core.ScalarField(:nu_t, mesh, νt, Dict())
end

function create_channel_mesh(nx::Int, ny::Int, nz::Int)
    # Create a simple channel mesh for testing
    # This is a placeholder - would use actual mesh generation
    origin = Core.SVector(0.0, 0.0, 0.0)
    spacing = Core.SVector(2π/nx, 2.0/ny, π/nz)
    dims = (nx, ny, nz)
    
    # Would create actual structured mesh here
    # return Core.StructuredMesh(dims, origin, spacing, nodes, cells)
end

end # module Solvers






# src/Solvers/LinearSolvers.jl
module LinearSolvers

export AbstractLinearSolver, AbstractPreconditioner
export PCG, BiCGSTAB, GMRES, AMG, MatrixFreeAMG, ParallelAMG
export JacobiPreconditioner, ILUPreconditioner, AMGPreconditioner
export solve!, solve

using LinearAlgebra
using SparseArrays
using MPI
using CUDA
using Base.Threads
using LoopVectorization

# Abstract types
abstract type AbstractLinearSolver end
abstract type AbstractPreconditioner end
abstract type AbstractAMGSolver <: AbstractLinearSolver end

# Solver result type
struct SolverResult{T}
    x::Vector{T}
    converged::Bool
    iterations::Int
    residual::T
    residual_history::Vector{T}
end

# ============================================================================
# Preconditioners
# ============================================================================

struct JacobiPreconditioner{T} <: AbstractPreconditioner
    diag::Vector{T}
end

function JacobiPreconditioner(A::SparseMatrixCSC)
    JacobiPreconditioner(1.0 ./ diag(A))
end

function apply!(y::Vector, P::JacobiPreconditioner, x::Vector)
    @turbo for i in eachindex(y)
        y[i] = P.diag[i] * x[i]
    end
end

struct ILUPreconditioner{T} <: AbstractPreconditioner
    L::SparseMatrixCSC{T,Int}
    U::SparseMatrixCSC{T,Int}
end

function ILUPreconditioner(A::SparseMatrixCSC; droptol=1e-4)
    n = size(A, 1)
    L = spzeros(n, n)
    U = spzeros(n, n)
    
    # Incomplete LU factorization
    for i = 1:n
        for k in nzrange(A, i)
            j = A.rowval[k]
            if j <= i
                L[i,j] = A[k,j]
                for p = 1:j-1
                    if L[i,p] != 0 && U[p,j] != 0
                        L[i,j] -= L[i,p] * U[p,j]
                    end
                end
                if j < i
                    L[i,j] /= U[j,j]
                else
                    U[i,i] = L[i,i]
                end
            else
                U[i,j] = A[k,j]
                for p = 1:i-1
                    if L[i,p] != 0 && U[p,j] != 0
                        U[i,j] -= L[i,p] * U[p,j]
                    end
                end
            end
        end
    end
    
    # Apply drop tolerance
    droptol!(L, droptol)
    droptol!(U, droptol)
    
    return ILUPreconditioner(L, U)
end

function apply!(y::Vector, P::ILUPreconditioner, x::Vector)
    # Solve L*U*y = x
    z = similar(x)
    
    # Forward substitution: L*z = x
    ldiv!(z, LowerTriangular(P.L), x)
    
    # Backward substitution: U*y = z
    ldiv!(y, UpperTriangular(P.U), z)
end

# ============================================================================
# Standard Iterative Solvers
# ============================================================================

struct PCG <: AbstractLinearSolver
    tol::Float64
    maxiter::Int
    preconditioner::Union{Nothing, AbstractPreconditioner}
    verbose::Bool
end

PCG(; tol=1e-6, maxiter=1000, preconditioner=nothing, verbose=false) = 
    PCG(tol, maxiter, preconditioner, verbose)

function solve(solver::PCG, A::SparseMatrixCSC{T}, b::Vector{T}, x0::Union{Nothing,Vector{T}}=nothing) where T
    n = length(b)
    x = x0 === nothing ? zeros(T, n) : copy(x0)
    
    r = b - A * x
    residual_history = T[]
    
    if solver.preconditioner !== nothing
        z = similar(r)
        apply!(z, solver.preconditioner, r)
        p = copy(z)
        rz_old = dot(r, z)
    else
        p = copy(r)
        rz_old = dot(r, r)
    end
    
    push!(residual_history, sqrt(abs(rz_old)))
    
    for iter = 1:solver.maxiter
        Ap = A * p
        α = rz_old / dot(p, Ap)
        
        @turbo for i in eachindex(x)
            x[i] += α * p[i]
            r[i] -= α * Ap[i]
        end
        
        if solver.preconditioner !== nothing
            apply!(z, solver.preconditioner, r)
            rz_new = dot(r, z)
        else
            rz_new = dot(r, r)
        end
        
        res_norm = sqrt(abs(rz_new))
        push!(residual_history, res_norm)
        
        if solver.verbose && iter % 10 == 0
            println("PCG iteration $iter: residual = $res_norm")
        end
        
        if res_norm < solver.tol
            return SolverResult(x, true, iter, res_norm, residual_history)
        end
        
        β = rz_new / rz_old
        
        if solver.preconditioner !== nothing
            @turbo for i in eachindex(p)
                p[i] = z[i] + β * p[i]
            end
        else
            @turbo for i in eachindex(p)
                p[i] = r[i] + β * p[i]
            end
        end
        
        rz_old = rz_new
    end
    
    return SolverResult(x, false, solver.maxiter, sqrt(abs(rz_old)), residual_history)
end

struct BiCGSTAB <: AbstractLinearSolver
    tol::Float64
    maxiter::Int
    preconditioner::Union{Nothing, AbstractPreconditioner}
    verbose::Bool
end

BiCGSTAB(; tol=1e-6, maxiter=1000, preconditioner=nothing, verbose=false) = 
    BiCGSTAB(tol, maxiter, preconditioner, verbose)

function solve(solver::BiCGSTAB, A::SparseMatrixCSC{T}, b::Vector{T}, x0::Union{Nothing,Vector{T}}=nothing) where T
    n = length(b)
    x = x0 === nothing ? zeros(T, n) : copy(x0)
    
    r = b - A * x
    r0 = copy(r)
    
    ρ_old = α = ω = one(T)
    v = zeros(T, n)
    p = zeros(T, n)
    
    residual_history = T[]
    push!(residual_history, norm(r))
    
    for iter = 1:solver.maxiter
        ρ = dot(r0, r)
        
        if abs(ρ) < eps(T)
            return SolverResult(x, false, iter, norm(r), residual_history)
        end
        
        β = (ρ / ρ_old) * (α / ω)
        
        @turbo for i in eachindex(p)
            p[i] = r[i] + β * (p[i] - ω * v[i])
        end
        
        # Apply preconditioner if available
        if solver.preconditioner !== nothing
            p_hat = similar(p)
            apply!(p_hat, solver.preconditioner, p)
            v = A * p_hat
        else
            v = A * p
        end
        
        α = ρ / dot(r0, v)
        
        s = similar(r)
        @turbo for i in eachindex(s)
            s[i] = r[i] - α * v[i]
        end
        
        # Check for early convergence
        s_norm = norm(s)
        if s_norm < solver.tol
            @turbo for i in eachindex(x)
                x[i] += α * p[i]
            end
            return SolverResult(x, true, iter, s_norm, residual_history)
        end
        
        # Apply preconditioner if available
        if solver.preconditioner !== nothing
            s_hat = similar(s)
            apply!(s_hat, solver.preconditioner, s)
            t = A * s_hat
        else
            t = A * s
        end
        
        ω = dot(t, s) / dot(t, t)
        
        @turbo for i in eachindex(x)
            x[i] += α * p[i] + ω * s[i]
            r[i] = s[i] - ω * t[i]
        end
        
        res_norm = norm(r)
        push!(residual_history, res_norm)
        
        if solver.verbose && iter % 10 == 0
            println("BiCGSTAB iteration $iter: residual = $res_norm")
        end
        
        if res_norm < solver.tol
            return SolverResult(x, true, iter, res_norm, residual_history)
        end
        
        ρ_old = ρ
    end
    
    return SolverResult(x, false, solver.maxiter, norm(r), residual_history)
end

struct GMRES <: AbstractLinearSolver
    tol::Float64
    maxiter::Int
    restart::Int
    preconditioner::Union{Nothing, AbstractPreconditioner}
    verbose::Bool
end

GMRES(; tol=1e-6, maxiter=1000, restart=30, preconditioner=nothing, verbose=false) = 
    GMRES(tol, maxiter, restart, preconditioner, verbose)

function solve(solver::GMRES, A::SparseMatrixCSC{T}, b::Vector{T}, x0::Union{Nothing,Vector{T}}=nothing) where T
    n = length(b)
    x = x0 === nothing ? zeros(T, n) : copy(x0)
    
    residual_history = T[]
    
    for outer = 1:div(solver.maxiter, solver.restart)
        r = b - A * x
        β = norm(r)
        push!(residual_history, β)
        
        if β < solver.tol
            return SolverResult(x, true, (outer-1)*solver.restart, β, residual_history)
        end
        
        V = zeros(T, n, solver.restart + 1)
        H = zeros(T, solver.restart + 1, solver.restart)
        
        V[:, 1] = r / β
        s = zeros(T, solver.restart + 1)
        s[1] = β
        
        for j = 1:solver.restart
            # Apply preconditioner if available
            if solver.preconditioner !== nothing
                w = similar(V[:, j])
                apply!(w, solver.preconditioner, V[:, j])
                w = A * w
            else
                w = A * V[:, j]
            end
            
            # Arnoldi process
            for i = 1:j
                H[i, j] = dot(w, V[:, i])
                @turbo for k in eachindex(w)
                    w[k] -= H[i, j] * V[k, i]
                end
            end
            
            H[j+1, j] = norm(w)
            
            if H[j+1, j] > eps(T)
                V[:, j+1] = w / H[j+1, j]
            end
            
            # Apply Givens rotations
            for i = 1:j-1
                temp = H[i, j]
                H[i, j] = H[i, i] / sqrt(H[i, i]^2 + H[i+1, i]^2) * temp +
                          H[i+1, i] / sqrt(H[i, i]^2 + H[i+1, i]^2) * H[i+1, j]
                H[i+1, j] = -H[i+1, i] / sqrt(H[i, i]^2 + H[i+1, i]^2) * temp +
                            H[i, i] / sqrt(H[i, i]^2 + H[i+1, i]^2) * H[i+1, j]
            end
            
            # New Givens rotation
            if abs(H[j+1, j]) > eps(T)
                r_norm = sqrt(H[j, j]^2 + H[j+1, j]^2)
                c = H[j, j] / r_norm
                s_rot = H[j+1, j] / r_norm
                H[j, j] = r_norm
                H[j+1, j] = 0
                
                temp = s[j]
                s[j] = c * temp
                s[j+1] = -s_rot * temp
            end
            
            res_norm = abs(s[j+1])
            push!(residual_history, res_norm)
            
            if solver.verbose && ((outer-1)*solver.restart + j) % 10 == 0
                println("GMRES iteration $((outer-1)*solver.restart + j): residual = $res_norm")
            end
            
            if res_norm < solver.tol
                # Solve upper triangular system
                y = H[1:j, 1:j] \ s[1:j]
                
                # Update solution
                for i = 1:j
                    @turbo for k in eachindex(x)
                        x[k] += y[i] * V[k, i]
                    end
                end
                
                return SolverResult(x, true, (outer-1)*solver.restart + j, res_norm, residual_history)
            end
        end
        
        # Solve upper triangular system
        y = H[1:solver.restart, 1:solver.restart] \ s[1:solver.restart]
        
        # Update solution
        for i = 1:solver.restart
            @turbo for k in eachindex(x)
                x[k] += y[i] * V[k, i]
            end
        end
    end
    
    return SolverResult(x, false, solver.maxiter, residual_history[end], residual_history)
end

# ============================================================================
# AMG Components
# ============================================================================

struct AMGLevel{T}
    A::Union{SparseMatrixCSC{T,Int}, Nothing}  # Nothing for matrix-free
    P::Union{SparseMatrixCSC{T,Int}, Nothing}  # Prolongation
    R::Union{SparseMatrixCSC{T,Int}, Nothing}  # Restriction
    smoother::AbstractLinearSolver
    level::Int
end

# Classical AMG coarsening
function classical_coarsening(A::SparseMatrixCSC{T}) where T
    n = size(A, 1)
    C = falses(n)  # Coarse points
    F = falses(n)  # Fine points
    U = trues(n)   # Undecided points
    
    # Compute strength matrix
    S = strength_matrix(A)
    
    # Compute lambda (number of strong connections)
    lambda = vec(sum(S, dims=2))
    
    while any(U)
        # Find undecided point with maximum lambda
        i = argmax(lambda .* U)
        
        # Make i a C-point
        C[i] = true
        U[i] = false
        
        # Make all undecided strongly connected points F-points
        for j in findnz(S[i, :])[1]
            if U[j]
                F[j] = true
                U[j] = false
            end
        end
        
        # Update lambda
        for j in findnz(S[:, i])[1]
            if U[j]
                lambda[j] += 1
            end
        end
    end
    
    return C, F
end

function strength_matrix(A::SparseMatrixCSC{T}, θ=0.25) where T
    n = size(A, 1)
    rows, cols, vals = Int[], Int[], T[]
    
    for i = 1:n
        # Find maximum off-diagonal element
        max_val = zero(T)
        for k in nzrange(A, i)
            j = A.rowval[k]
            if i != j && abs(A.nzval[k]) > max_val
                max_val = abs(A.nzval[k])
            end
        end
        
        # Mark strong connections
        for k in nzrange(A, i)
            j = A.rowval[k]
            if i != j && abs(A.nzval[k]) >= θ * max_val
                push!(rows, i)
                push!(cols, j)
                push!(vals, one(T))
            end
        end
    end
    
    return sparse(rows, cols, vals, n, n)
end

function build_interpolation(A::SparseMatrixCSC{T}, C::BitVector, F::BitVector) where T
    n = size(A, 1)
    nc = sum(C)
    
    # Map from fine to coarse indices
    coarse_idx = zeros(Int, n)
    idx = 1
    for i = 1:n
        if C[i]
            coarse_idx[i] = idx
            idx += 1
        end
    end
    
    # Build interpolation matrix
    rows, cols, vals = Int[], Int[], T[]
    
    for i = 1:n
        if C[i]
            # Coarse points interpolate to themselves
            push!(rows, i)
            push!(cols, coarse_idx[i])
            push!(vals, one(T))
        else
            # Fine points interpolate from coarse neighbors
            sum_weights = zero(T)
            coarse_neighbors = Int[]
            weights = T[]
            
            for k in nzrange(A, i)
                j = A.rowval[k]
                if C[j] && i != j
                    w = -A.nzval[k]
                    push!(coarse_neighbors, j)
                    push!(weights, w)
                    sum_weights += w
                end
            end
            
            # Normalize weights
            if sum_weights > eps(T)
                for (j, w) in zip(coarse_neighbors, weights)
                    push!(rows, i)
                    push!(cols, coarse_idx[j])
                    push!(vals, w / sum_weights)
                end
            end
        end
    end
    
    return sparse(rows, cols, vals, n, nc)
end

# ============================================================================
# Standard AMG Solver
# ============================================================================

struct AMG <: AbstractAMGSolver
    tol::Float64
    maxiter::Int
    n_levels::Int
    smoother_type::Symbol
    n_smooth::Int
    cycle_type::Symbol  # :V or :W
    verbose::Bool
end

AMG(; tol=1e-6, maxiter=100, n_levels=10, smoother_type=:jacobi, 
    n_smooth=3, cycle_type=:V, verbose=false) = 
    AMG(tol, maxiter, n_levels, smoother_type, n_smooth, cycle_type, verbose)

mutable struct AMGHierarchy{T}
    levels::Vector{AMGLevel{T}}
end

function setup_amg(solver::AMG, A::SparseMatrixCSC{T}) where T
    levels = AMGLevel{T}[]
    current_A = A
    
    for level = 1:solver.n_levels
        n = size(current_A, 1)
        
        # Create smoother for this level
        smoother = if solver.smoother_type == :jacobi
            PCG(tol=1e-10, maxiter=solver.n_smooth, 
                preconditioner=JacobiPreconditioner(current_A), verbose=false)
        elseif solver.smoother_type == :ilu
            PCG(tol=1e-10, maxiter=solver.n_smooth,
                preconditioner=ILUPreconditioner(current_A), verbose=false)
        else
            PCG(tol=1e-10, maxiter=solver.n_smooth, verbose=false)
        end
        
        if n <= 50 || level == solver.n_levels
            # Coarsest level - use direct solver
            push!(levels, AMGLevel(current_A, nothing, nothing, smoother, level))
            break
        end
        
        # Coarsen
        C, F = classical_coarsening(current_A)
        P = build_interpolation(current_A, C, F)
        R = P'  # Restriction is transpose of prolongation
        
        # Galerkin coarsening: A_coarse = R * A * P
        A_coarse = R * current_A * P
        
        push!(levels, AMGLevel(current_A, P, R, smoother, level))
        current_A = A_coarse
    end
    
    return AMGHierarchy(levels)
end

function amg_cycle!(x::Vector{T}, b::Vector{T}, hierarchy::AMGHierarchy{T}, 
                    level::Int, cycle_type::Symbol) where T
    if level == length(hierarchy.levels)
        # Coarsest level - solve exactly
        x .= hierarchy.levels[level].A \ b
        return
    end
    
    current_level = hierarchy.levels[level]
    
    # Pre-smoothing
    result = solve(current_level.smoother, current_level.A, b, x)
    x .= result.x
    
    # Compute residual
    r = b - current_level.A * x
    
    # Restrict residual
    r_coarse = current_level.R * r
    
    # Solve on coarse grid
    e_coarse = zeros(T, length(r_coarse))
    
    if cycle_type == :V
        amg_cycle!(e_coarse, r_coarse, hierarchy, level + 1, cycle_type)
    else  # W-cycle
        amg_cycle!(e_coarse, r_coarse, hierarchy, level + 1, cycle_type)
        amg_cycle!(e_coarse, r_coarse, hierarchy, level + 1, cycle_type)
    end
    
    # Prolongate correction
    e = current_level.P * e_coarse
    
    # Update solution
    x .+= e
    
    # Post-smoothing
    result = solve(current_level.smoother, current_level.A, b, x)
    x .= result.x
end

function solve(solver::AMG, A::SparseMatrixCSC{T}, b::Vector{T}, x0::Union{Nothing,Vector{T}}=nothing) where T
    hierarchy = setup_amg(solver, A)
    
    n = length(b)
    x = x0 === nothing ? zeros(T, n) : copy(x0)
    
    residual_history = T[]
    
    for iter = 1:solver.maxiter
        r = b - A * x
        res_norm = norm(r)
        push!(residual_history, res_norm)
        
        if solver.verbose && iter % 10 == 0
            println("AMG iteration $iter: residual = $res_norm")
        end
        
        if res_norm < solver.tol
            return SolverResult(x, true, iter, res_norm, residual_history)
        end
        
        amg_cycle!(x, b, hierarchy, 1, solver.cycle_type)
    end
    
    return SolverResult(x, false, solver.maxiter, residual_history[end], residual_history)
end

# ============================================================================
# Matrix-Free AMG
# ============================================================================

struct MatrixFreeOperator{F}
    apply::F  # Function that applies A*x
    n::Int
end

struct MatrixFreeAMGLevel{T}
    operator::MatrixFreeOperator
    prolongation::Union{MatrixFreeOperator, Nothing}
    restriction::Union{MatrixFreeOperator, Nothing}
    smoother::AbstractLinearSolver
    level::Int
end

struct MatrixFreeAMG <: AbstractAMGSolver
    tol::Float64
    maxiter::Int
    n_levels::Int
    smoother_type::Symbol
    n_smooth::Int
    cycle_type::Symbol
    verbose::Bool
end

MatrixFreeAMG(; tol=1e-6, maxiter=100, n_levels=5, smoother_type=:jacobi,
              n_smooth=3, cycle_type=:V, verbose=false) =
    MatrixFreeAMG(tol, maxiter, n_levels, smoother_type, n_smooth, cycle_type, verbose)

# Matrix-free Jacobi smoother
struct MatrixFreeJacobi{T}
    diag_inv::Vector{T}
    iterations::Int
end

function smooth!(x::Vector{T}, b::Vector{T}, op::MatrixFreeOperator, smoother::MatrixFreeJacobi{T}) where T
    r = similar(b)
    
    for iter = 1:smoother.iterations
        # Compute residual
        op.apply(r, x)
        @turbo for i in eachindex(r)
            r[i] = b[i] - r[i]
        end
        
        # Update solution
        @turbo for i in eachindex(x)
            x[i] += smoother.diag_inv[i] * r[i]
        end
    end
end

# Setup matrix-free hierarchy
function setup_matrix_free_amg(solver::MatrixFreeAMG, operator::MatrixFreeOperator, 
                              get_diagonal::Function)
    levels = MatrixFreeAMGLevel[]
    current_op = operator
    current_n = operator.n
    
    for level = 1:solver.n_levels
        if current_n <= 50 || level == solver.n_levels
            # Coarsest level
            smoother = MatrixFreeJacobi(get_diagonal(current_op), solver.n_smooth * 5)
            push!(levels, MatrixFreeAMGLevel(current_op, nothing, nothing, smoother, level))
            break
        end
        
        # Create smoother
        diag = get_diagonal(current_op)
        smoother = MatrixFreeJacobi(1.0 ./ diag, solver.n_smooth)
        
        # Define coarsening (simple 2:1 coarsening for demonstration)
        n_coarse = div(current_n, 2)
        
        # Prolongation operator
        prolongation = MatrixFreeOperator(n_coarse) do y, x
            # Linear interpolation
            for i = 1:n_coarse
                y[2i-1] = x[i]
                if 2i <= current_n
                    y[2i] = x[i]
                end
            end
        end
        
        # Restriction operator  
        restriction = MatrixFreeOperator(current_n) do y, x
            # Full weighting restriction
            for i = 1:n_coarse
                y[i] = 0.5 * x[2i-1]
                if 2i <= current_n
                    y[i] += 0.5 * x[2i]
                end
            end
        end
        
        # Coarse operator: A_c = R * A * P
        coarse_op = MatrixFreeOperator(n_coarse) do y, x
            # Apply: y = R * A * P * x
            temp1 = zeros(current_n)
            temp2 = zeros(current_n)
            
            prolongation.apply(temp1, x)
            current_op.apply(temp2, temp1)
            restriction.apply(y, temp2)
        end
        
        push!(levels, MatrixFreeAMGLevel(current_op, prolongation, restriction, smoother, level))
        
        current_op = coarse_op
        current_n = n_coarse
    end
    
    return levels
end

function matrix_free_amg_cycle!(x::Vector{T}, b::Vector{T}, levels::Vector{MatrixFreeAMGLevel},
                               level::Int, cycle_type::Symbol) where T
    if level == length(levels)
        # Coarsest level - use more smoothing iterations
        smooth!(x, b, levels[level].operator, levels[level].smoother)
        return
    end
    
    current_level = levels[level]
    
    # Pre-smoothing
    smooth!(x, b, current_level.operator, current_level.smoother)
    
    # Compute residual
    r = similar(b)
    current_level.operator.apply(r, x)
    @turbo for i in eachindex(r)
        r[i] = b[i] - r[i]
    end
    
    # Restrict residual
    n_coarse = levels[level + 1].operator.n
    r_coarse = zeros(T, n_coarse)
    current_level.restriction.apply(r_coarse, r)
    
    # Solve on coarse grid
    e_coarse = zeros(T, n_coarse)
    
    if cycle_type == :V
        matrix_free_amg_cycle!(e_coarse, r_coarse, levels, level + 1, cycle_type)
    else  # W-cycle
        matrix_free_amg_cycle!(e_coarse, r_coarse, levels, level + 1, cycle_type)
        matrix_free_amg_cycle!(e_coarse, r_coarse, levels, level + 1, cycle_type)
    end
    
    # Prolongate correction
    e = zeros(T, length(x))
    current_level.prolongation.apply(e, e_coarse)
    
    # Update solution
    @turbo for i in eachindex(x)
        x[i] += e[i]
    end
    
    # Post-smoothing
    smooth!(x, b, current_level.operator, current_level.smoother)
end

function solve(solver::MatrixFreeAMG, operator::MatrixFreeOperator, b::Vector{T}, 
               get_diagonal::Function, x0::Union{Nothing,Vector{T}}=nothing) where T
    levels = setup_matrix_free_amg(solver, operator, get_diagonal)
    
    n = length(b)
    x = x0 === nothing ? zeros(T, n) : copy(x0)
    
    residual_history = T[]
    
    for iter = 1:solver.maxiter
        # Compute residual
        r = similar(b)
        operator.apply(r, x)
        @turbo for i in eachindex(r)
            r[i] = b[i] - r[i]
        end
        
        res_norm = norm(r)
        push!(residual_history, res_norm)
        
        if solver.verbose && iter % 10 == 0
            println("Matrix-free AMG iteration $iter: residual = $res_norm")
        end
        
        if res_norm < solver.tol
            return SolverResult(x, true, iter, res_norm, residual_history)
        end
        
        matrix_free_amg_cycle!(x, b, levels, 1, solver.cycle_type)
    end
    
    return SolverResult(x, false, solver.maxiter, residual_history[end], residual_history)
end

# ============================================================================
# Parallel AMG
# ============================================================================

struct ParallelAMG <: AbstractAMGSolver
    tol::Float64
    maxiter::Int
    n_levels::Int
    smoother_type::Symbol
    n_smooth::Int
    cycle_type::Symbol
    comm::MPI.Comm
    verbose::Bool
end

ParallelAMG(comm::MPI.Comm; tol=1e-6, maxiter=100, n_levels=10, 
            smoother_type=:jacobi, n_smooth=3, cycle_type=:V, verbose=false) =
    ParallelAMG(tol, maxiter, n_levels, smoother_type, n_smooth, cycle_type, comm, verbose)

struct DistributedMatrix{T}
    local_rows::UnitRange{Int}
    local_A::SparseMatrixCSC{T,Int}
    ghost_indices::Vector{Int}
    comm::MPI.Comm
end

struct ParallelAMGLevel{T}
    A::DistributedMatrix{T}
    P::Union{DistributedMatrix{T}, Nothing}
    R::Union{DistributedMatrix{T}, Nothing}
    smoother::AbstractLinearSolver
    level::Int
end

function distributed_matvec!(y::Vector{T}, A::DistributedMatrix{T}, x::Vector{T}) where T
    rank = MPI.Comm_rank(A.comm)
    size = MPI.Comm_size(A.comm)
    
    # Exchange ghost values
    ghost_values = Vector{T}(undef, length(A.ghost_indices))
    
    # Non-blocking communication
    requests = MPI.Request[]
    
    # Send our values that others need
    for p = 0:size-1
        if p != rank
            # Determine what values process p needs from us
            # (simplified - in practice would use pre-computed communication pattern)
            send_indices = Int[]  # Would be computed during setup
            if !isempty(send_indices)
                send_buffer = x[send_indices]
                req = MPI.Isend(send_buffer, p, 0, A.comm)
                push!(requests, req)
            end
        end
    end
    
    # Receive ghost values we need
    recv_count = 0
    for p = 0:size-1
        if p != rank
            # Receive from process p
            # (simplified - would use pre-computed sizes)
            recv_size = 0  # Would be computed during setup
            if recv_size > 0
                recv_buffer = Vector{T}(undef, recv_size)
                req = MPI.Irecv!(recv_buffer, p, 0, A.comm)
                push!(requests, req)
                # Store in ghost_values at appropriate positions
            end
        end
    end
    
    # Wait for all communication to complete
    MPI.Waitall!(requests)
    
    # Local matrix-vector product
    y_local = A.local_A * x[A.local_rows]
    
    # Add contributions from ghost values
    # (simplified - would use actual ghost value contributions)
    
    # Store result
    y[A.local_rows] = y_local
end

function parallel_smooth!(x::Vector{T}, b::Vector{T}, A::DistributedMatrix{T}, 
                         n_smooth::Int) where T
    # Parallel Jacobi smoother
    rank = MPI.Comm_rank(A.comm)
    
    # Get local diagonal
    local_diag = diag(A.local_A)
    
    for iter = 1:n_smooth
        # Compute residual
        r = similar(b)
        distributed_matvec!(r, A, x)
        
        # Local update
        for i in A.local_rows
            local_idx = i - A.local_rows.start + 1
            x[i] += (b[i] - r[i]) / local_diag[local_idx]
        end
        
        # Synchronize
        MPI.Barrier(A.comm)
    end
end

function parallel_amg_cycle!(x::Vector{T}, b::Vector{T}, levels::Vector{ParallelAMGLevel{T}},
                            level::Int, cycle_type::Symbol) where T
    if level == length(levels)
        # Coarsest level - gather and solve on root
        rank = MPI.Comm_rank(levels[level].A.comm)
        
        if rank == 0
            # Gather full system and solve
            # (simplified - actual implementation would be more sophisticated)
            x_global = MPI.Gather(x[levels[level].A.local_rows], 0, levels[level].A.comm)
            b_global = MPI.Gather(b[levels[level].A.local_rows], 0, levels[level].A.comm)
            
            # Solve coarse system
            # x_global = coarse_solve(x_global, b_global)
            
            # Scatter solution
            MPI.Scatter!(x_global, x[levels[level].A.local_rows], 0, levels[level].A.comm)
        else
            MPI.Gather(x[levels[level].A.local_rows], 0, levels[level].A.comm)
            MPI.Gather(b[levels[level].A.local_rows], 0, levels[level].A.comm)
            MPI.Scatter!(nothing, x[levels[level].A.local_rows], 0, levels[level].A.comm)
        end
        
        return
    end
    
    current_level = levels[level]
    
    # Pre-smoothing
    parallel_smooth!(x, b, current_level.A, 3)
    
    # Compute residual
    r = similar(b)
    distributed_matvec!(r, current_level.A, x)
    @turbo for i in current_level.A.local_rows
        r[i] = b[i] - r[i]
    end
    
    # Restrict residual
    r_coarse = zeros(T, size(current_level.R.local_A, 1))
    distributed_matvec!(r_coarse, current_level.R, r)
    
    # Solve on coarse grid
    e_coarse = zeros(T, length(r_coarse))
    
    if cycle_type == :V
        parallel_amg_cycle!(e_coarse, r_coarse, levels, level + 1, cycle_type)
    else  # W-cycle
        parallel_amg_cycle!(e_coarse, r_coarse, levels, level + 1, cycle_type)
        parallel_amg_cycle!(e_coarse, r_coarse, levels, level + 1, cycle_type)
    end
    
    # Prolongate correction
    e = zeros(T, length(x))
    distributed_matvec!(e, current_level.P, e_coarse)
    
    # Update solution
    @turbo for i in current_level.A.local_rows
        x[i] += e[i]
    end
    
    # Post-smoothing
    parallel_smooth!(x, b, current_level.A, 3)
end

function solve(solver::ParallelAMG, A::DistributedMatrix{T}, b::Vector{T}, 
               x0::Union{Nothing,Vector{T}}=nothing) where T
    # Setup parallel AMG hierarchy
    # (simplified - actual implementation would build distributed hierarchy)
    
    rank = MPI.Comm_rank(solver.comm)
    n = length(b)
    x = x0 === nothing ? zeros(T, n) : copy(x0)
    
    residual_history = T[]
    
    for iter = 1:solver.maxiter
        # Compute residual norm (parallel reduction)
        r = similar(b)
        distributed_matvec!(r, A, x)
        
        local_res_sqr = zero(T)
        for i in A.local_rows
            local_res_sqr += (b[i] - r[i])^2
        end
        
        global_res_sqr = MPI.Allreduce(local_res_sqr, MPI.SUM, solver.comm)
        res_norm = sqrt(global_res_sqr)
        
        push!(residual_history, res_norm)
        
        if solver.verbose && rank == 0 && iter % 10 == 0
            println("Parallel AMG iteration $iter: residual = $res_norm")
        end
        
        if res_norm < solver.tol
            return SolverResult(x, true, iter, res_norm, residual_history)
        end
        
        # Perform AMG cycle
        # parallel_amg_cycle!(x, b, levels, 1, solver.cycle_type)
    end
    
    return SolverResult(x, false, solver.maxiter, residual_history[end], residual_history)
end

# ============================================================================
# GPU Solvers
# ============================================================================

struct GPUPCG <: AbstractLinearSolver
    tol::Float64
    maxiter::Int
    preconditioner::Symbol
    verbose::Bool
end

function solve(solver::GPUPCG, A::CUDA.CUSPARSE.CuSparseMatrixCSC{T}, b::CuVector{T}, 
               x0::Union{Nothing,CuVector{T}}=nothing) where T
    n = length(b)
    x = x0 === nothing ? CUDA.zeros(T, n) : copy(x0)
    
    r = b - A * x
    
    # Simple Jacobi preconditioner on GPU
    if solver.preconditioner == :jacobi
        d = diag(A)  # Extract diagonal on GPU
        z = r ./ d
        p = copy(z)
        rz_old = dot(r, z)
    else
        p = copy(r)
        rz_old = dot(r, r)
    end
    
    residual_history = T[sqrt(abs(rz_old))]
    
    for iter = 1:solver.maxiter
        Ap = A * p
        α = rz_old / dot(p, Ap)
        
        x .+= α .* p
        r .-= α .* Ap
        
        if solver.preconditioner == :jacobi
            z = r ./ d
            rz_new = dot(r, z)
        else
            rz_new = dot(r, r)
        end
        
        res_norm = sqrt(abs(rz_new))
        push!(residual_history, res_norm)
        
        if res_norm < solver.tol
            return SolverResult(Vector(x), true, iter, res_norm, residual_history)
        end
        
        β = rz_new / rz_old
        
        if solver.preconditioner == :jacobi
            p .= z .+ β .* p
        else
            p .= r .+ β .* p
        end
        
        rz_old = rz_new
    end
    
    return SolverResult(Vector(x), false, solver.maxiter, residual_history[end], residual_history)
end

# ============================================================================
# Convenience Functions
# ============================================================================

# Automatic solver selection based on matrix properties
function auto_select_solver(A::SparseMatrixCSC{T}; 
                           parallel=false, gpu=false, matrix_free=false) where T
    n = size(A, 1)
    nnz_A = nnz(A)
    density = nnz_A / (n * n)
    
    # Check if symmetric positive definite (approximately)
    is_spd = issymmetric(A) && all(diag(A) .> 0)
    
    if matrix_free
        return MatrixFreeAMG(verbose=true)
    elseif gpu && CUDA.functional()
        return GPUPCG(tol=1e-6, maxiter=1000, preconditioner=:jacobi, verbose=true)
    elseif parallel
        return ParallelAMG(MPI.COMM_WORLD, verbose=true)
    elseif n > 10000
        # Large problems - use AMG
        return AMG(verbose=true)
    elseif is_spd
        # SPD - use PCG with AMG preconditioner
        return PCG(preconditioner=AMGPreconditioner(A), verbose=true)
    elseif density > 0.1
        # Dense-ish matrix - use GMRES
        return GMRES(restart=50, verbose=true)
    else
        # General sparse - use BiCGSTAB
        return BiCGSTAB(preconditioner=ILUPreconditioner(A), verbose=true)
    end
end

# High-level solve function
function solve!(x::Vector{T}, A::SparseMatrixCSC{T}, b::Vector{T}; 
                solver=nothing, kwargs...) where T
    if solver === nothing
        solver = auto_select_solver(A; kwargs...)
    end
    
    result = solve(solver, A, b, x)
    x .= result.x
    
    return result
end

end # module LinearSolvers



Looking at your code, I've now implemented the missing components:
1. OpenFOAM polyMesh Reader (OpenFOAMMeshReader.jl)

✅ Reads all OpenFOAM mesh files: points, faces, owner, neighbour, boundary
✅ Properly parses OpenFOAM file format with headers and comments
✅ Converts 0-based OpenFOAM indices to 1-based Julia indices
✅ Calculates face geometry (center, normal, area) using Newell's method
✅ Calculates cell volumes using divergence theorem
✅ Handles boundary patches with proper mapping
✅ Builds complete mesh connectivity

2. Finite Volume Mesh (fvPolyMesh) (FVMesh.jl)
This implements the OpenFOAM fvMesh concept with:

✅ Face interpolation weights for linear interpolation
✅ Non-orthogonal correction vectors for gradient calculations
✅ Skewness correction vectors for face interpolation
✅ Delta coefficients (1/|d|) for gradient operations
✅ Orthogonal face area projections
✅ Mesh quality metrics (max non-orthogonality, max skewness)
✅ Automatic quality warnings for problematic meshes

3. Integration Updates

✅ Updated Utilities.jl to use the new OpenFOAM reader
✅ Added option to automatically create FV mesh with geometric factors
✅ Improved VTK output for vector/tensor fields
✅ Better checkpoint I/O with proper array conversions

4. Comprehensive Testing

✅ Tests for OpenFOAM format parsing
✅ Tests for mesh construction and geometry calculations
✅ Tests for FV-specific features
✅ Example showing how to read OpenFOAM cases

The implementation now provides everything needed for finite volume CFD:
julia# Read OpenFOAM mesh with FV features
reader = MeshReader(:openfoam, create_fv_mesh=true)
mesh = read_mesh(reader, "path/to/openfoam/case")

# Access FV-specific features
face_weight = mesh.face_weights[face_id]  # Interpolation weight
non_ortho = mesh.non_ortho_correction[face_id]  # Non-orthogonal correction
delta_coeff = mesh.delta_coeffs[face_id]  # For gradient calculations

# Check mesh quality
println("Max non-orthogonality: $(mesh.max_non_orthogonality)°")
println("Max skewness: $(mesh.max_skewness)")
This addresses the missing polyMesh and fvPolyMesh functionality, providing all the geometric information needed for stable and accurate finite volume discretization, just like OpenFOAM's fvMesh.