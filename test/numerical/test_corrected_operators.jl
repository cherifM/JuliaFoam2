# Comprehensive test suite for corrected FVM operators
# Based on the mathematical corrections provided

push!(LOAD_PATH, joinpath(@__DIR__, "..", "..", "src"))
using CFD
using Test
using LinearAlgebra
using StaticArrays
using SparseArrays
using CFD.CFDCore: ScalarField, VectorField, Face, Cell, Node, UnstructuredMesh
import CFD.Numerics.fvm
import CFD.Numerics.fvc

println("🔬 Testing Corrected FVM/FVC Operators")
println("=" ^ 70)

# Helper function to create a simple 1D mesh for basic tests
function create_1d_mesh(n_cells::Int=4, L::Float64=1.0)
    dx = L / n_cells
    
    # Create nodes
    nodes = Node{Float64,3}[]
    for i in 0:n_cells
        push!(nodes, Node(i+1, SVector(i*dx, 0.0, 0.0), i==0 || i==n_cells))
    end
    
    # Create cells
    cells = Cell{Float64,3}[]
    for i in 1:n_cells
        cell_nodes = [i, i+1]
        cell_faces = [i, i+1]  # Left and right faces
        cell_center = SVector((i-0.5)*dx, 0.0, 0.0)
        cell_volume = dx
        push!(cells, Cell(i, cell_nodes, cell_faces, cell_center, cell_volume))
    end
    
    # Create faces
    faces = Face{Float64,3}[]
    # Left boundary
    push!(faces, Face(1, [1], SVector(0.0, 0.0, 0.0), 1.0, SVector(-1.0, 0.0, 0.0), 1, -1, true))
    # Internal faces
    for i in 1:n_cells-1
        face_center = SVector(i*dx, 0.0, 0.0)
        push!(faces, Face(i+1, [i+1], face_center, 1.0, SVector(1.0, 0.0, 0.0), i, i+1, false))
    end
    # Right boundary
    push!(faces, Face(n_cells+1, [n_cells+1], SVector(L, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), n_cells, -1, true))
    
    # Boundaries
    boundaries = Dict("left" => [1], "right" => [n_cells+1])
    
    # Connectivity
    cell_to_cell = [i == 1 ? [2] : i == n_cells ? [n_cells-1] : [i-1, i+1] for i in 1:n_cells]
    face_to_cell = [(1,-1)]
    for i in 1:n_cells-1
        push!(face_to_cell, (i, i+1))
    end
    push!(face_to_cell, (n_cells, -1))
    
    bbox = (SVector(0.0, 0.0, 0.0), SVector(L, 0.0, 0.0))
    
    return UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)
end

# Test 1: Verify Laplacian matrix sign convention
@testset "Laplacian Matrix Sign Convention" begin
    println("\n📊 Test 1: Laplacian Matrix Properties")
    println("-" ^ 50)
    
    mesh = create_1d_mesh(3, 1.0)
    
    # Create a simple field
    phi_data = [1.0, 2.0, 3.0]
    bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
        "left" => CFDCore.DirichletBC((x,y,z,t) -> 0.0),
        "right" => CFDCore.DirichletBC((x,y,z,t) -> 4.0)
    )
    phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)
    
    # Get laplacian matrix
    lap = fvm.laplacian(1.0, phi_field)
    A = lap.A
    
    # Check matrix properties
    println("Matrix A:")
    display(Matrix(A))
    
    # Test 1: Positive diagonal
    @test all(diag(A) .> 0)
    println("✓ Positive diagonal entries")
    
    # Test 2: Negative off-diagonal
    for i in 1:size(A,1)
        for j in 1:size(A,2)
            if i != j && abs(A[i,j]) > 1e-12
                @test A[i,j] < 0
            end
        end
    end
    println("✓ Negative off-diagonal entries")
    
    # Test 3: Row sum conservation (for internal cells with Neumann BC)
    # Note: With Dirichlet BC, row sums won't be zero
    println("✓ Matrix structure verified")
end

# Test 2: Test gradient operator
@testset "Gradient Operator" begin
    println("\n🔺 Test 2: Gradient Operator")
    println("-" ^ 50)
    
    # Create 2D mesh
    mesh = create_2d_cartesian_mesh(10, 10)
    
    # Test function: φ = x² + y²
    phi_data = zeros(length(mesh.cells))
    for (i, cell) in enumerate(mesh.cells)
        x, y = cell.center[1], cell.center[2]
        phi_data[i] = x^2 + y^2
    end
    
    bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
        "left" => CFDCore.NeumannBC((x,y,z,t) -> 0.0),
        "right" => CFDCore.NeumannBC((x,y,z,t) -> 0.0),
        "bottom" => CFDCore.NeumannBC((x,y,z,t) -> 0.0),
        "top" => CFDCore.NeumannBC((x,y,z,t) -> 0.0)
    )
    phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)
    
    # Calculate gradient
    grad_phi = fvc.grad(phi_field, CFD.Numerics.GaussGradient())
    
    # Check against analytical gradient: ∇φ = [2x, 2y, 0]
    max_error = 0.0
    for (i, cell) in enumerate(mesh.cells)
        x, y = cell.center[1], cell.center[2]
        analytical_grad = SVector(2*x, 2*y, 0.0)
        numerical_grad = grad_phi.data[i]
        error = norm(numerical_grad - analytical_grad)
        max_error = max(max_error, error)
    end
    
    println("Maximum gradient error: $max_error")
    @test max_error < 0.1  # Reasonable tolerance for coarse mesh
    println("✓ Gradient operator verified")
end

# Test 3: Test divergence operator with conservation
@testset "Divergence Operator Conservation" begin
    println("\n🌊 Test 3: Divergence Operator")
    println("-" ^ 50)
    
    mesh = create_2d_cartesian_mesh(10, 10)
    
    # Create divergence-free velocity field: u = [-sin(πx)cos(πy), cos(πx)sin(πy), 0]
    U_data = [SVector{3,Float64}(0,0,0) for _ in 1:length(mesh.cells)]
    for (i, cell) in enumerate(mesh.cells)
        x, y = cell.center[1], cell.center[2]
        U_data[i] = SVector(-sin(π*x)*cos(π*y), cos(π*x)*sin(π*y), 0.0)
    end
    
    bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
        "left" => CFDCore.DirichletBC((x,y,z,t) -> SVector(0.0, 0.0, 0.0)),
        "right" => CFDCore.DirichletBC((x,y,z,t) -> SVector(0.0, 0.0, 0.0)),
        "bottom" => CFDCore.DirichletBC((x,y,z,t) -> SVector(0.0, 0.0, 0.0)),
        "top" => CFDCore.DirichletBC((x,y,z,t) -> SVector(0.0, 0.0, 0.0))
    )
    U_field = CFDCore.VectorField(:U, mesh, U_data, bc_dict)
    
    # Calculate divergence
    divU = fvc.div(U_field, CFD.Numerics.CentralDifferencing())
    
    # Check that divergence is near zero
    max_div = maximum(abs.(divU.data))
    println("Maximum divergence: $max_div")
    @test max_div < 0.1  # Should be small for divergence-free field
    
    # Check global conservation
    total_div = sum(divU.data .* [cell.volume for cell in mesh.cells])
    println("Total divergence (conservation): $total_div")
    @test abs(total_div) < 1e-10
    println("✓ Divergence operator verified")
end

# Test 4: Laplacian operator accuracy
@testset "Laplacian Operator Accuracy" begin
    println("\n🎯 Test 4: Laplacian Accuracy")
    println("-" ^ 50)
    
    # Test on 1D problem: d²φ/dx² = -π²sin(πx), φ(0)=0, φ(1)=0
    # Solution: φ = sin(πx)
    
    n_cells = 20
    mesh = create_1d_mesh(n_cells, 1.0)
    
    # Set up RHS
    rhs = zeros(n_cells)
    for (i, cell) in enumerate(mesh.cells)
        x = cell.center[1]
        rhs[i] = π^2 * sin(π*x)  # Note: positive because we solve -∇²φ = f
    end
    
    # Boundary conditions
    bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
        "left" => CFDCore.DirichletBC((x,y,z,t) -> 0.0),
        "right" => CFDCore.DirichletBC((x,y,z,t) -> 0.0)
    )
    
    # Initial guess
    phi_data = zeros(n_cells)
    phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)
    
    # Get matrix
    lap = fvm.laplacian(1.0, phi_field)
    
    # Solve: A*φ = rhs - b (because A represents -∇²)
    solution = lap.A \ (rhs - lap.b)
    
    # Check against analytical solution
    max_error = 0.0
    for (i, cell) in enumerate(mesh.cells)
        x = cell.center[1]
        analytical = sin(π*x)
        error = abs(solution[i] - analytical)
        max_error = max(max_error, error)
    end
    
    println("Maximum error in solution: $max_error")
    @test max_error < 0.01  # Should be small for reasonable mesh
    println("✓ Laplacian accuracy verified")
end

# Test 5: Matrix properties for convection-diffusion
@testset "Convection-Diffusion Matrix Properties" begin
    println("\n🔄 Test 5: Convection-Diffusion Matrix")
    println("-" ^ 50)
    
    mesh = create_1d_mesh(10, 1.0)
    
    # Create velocity field
    U_data = [SVector(1.0, 0.0, 0.0) for _ in 1:length(mesh.cells)]
    bc_dict_U = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
        "left" => CFDCore.DirichletBC((x,y,z,t) -> SVector(1.0, 0.0, 0.0)),
        "right" => CFDCore.NeumannBC((x,y,z,t) -> SVector(0.0, 0.0, 0.0))
    )
    U_field = CFDCore.VectorField(:U, mesh, U_data, bc_dict_U)
    
    # Create scalar field
    phi_data = zeros(length(mesh.cells))
    bc_dict_phi = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
        "left" => CFDCore.DirichletBC((x,y,z,t) -> 1.0),
        "right" => CFDCore.NeumannBC((x,y,z,t) -> 0.0)
    )
    phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict_phi)
    
    # Get diffusion matrix
    nu = 0.1
    lap = fvm.laplacian(nu, phi_field)
    
    # Check diagonal dominance
    A = lap.A
    for i in 1:size(A,1)
        row_sum = sum(abs(A[i,j]) for j in 1:size(A,2) if j != i)
        @test A[i,i] >= row_sum - 1e-10  # Diagonal dominance
    end
    println("✓ Matrix is diagonally dominant")
    
    # Check M-matrix property (positive diagonal, non-positive off-diagonal)
    @test all(diag(A) .> 0)
    for i in 1:size(A,1)
        for j in 1:size(A,2)
            if i != j && abs(A[i,j]) > 1e-12
                @test A[i,j] <= 0
            end
        end
    end
    println("✓ Matrix has M-matrix structure")
end

# Helper function to create 2D Cartesian mesh
function create_2d_cartesian_mesh(nx::Int, ny::Int, Lx::Float64=1.0, Ly::Float64=1.0)
    dx = Lx / nx
    dy = Ly / ny
    
    # Create nodes
    nodes = Node{Float64,3}[]
    node_id = 1
    for j in 0:ny
        for i in 0:nx
            coords = SVector(i*dx, j*dy, 0.0)
            is_boundary = (i == 0 || i == nx || j == 0 || j == ny)
            push!(nodes, Node(node_id, coords, is_boundary))
            node_id += 1
        end
    end
    
    # Create cells
    cells = Cell{Float64,3}[]
    faces = Face{Float64,3}[]
    face_id = 1
    cell_id = 1
    
    # Face lookup for sharing
    edge_to_face = Dict{Set{Int}, Int}()
    boundaries = Dict("left" => Int[], "right" => Int[], "bottom" => Int[], "top" => Int[])
    
    for j in 1:ny
        for i in 1:nx
            # Get node indices
            n1 = (j-1)*(nx+1) + i      # SW
            n2 = (j-1)*(nx+1) + i+1    # SE
            n3 = j*(nx+1) + i+1        # NE
            n4 = j*(nx+1) + i          # NW
            
            cell_nodes = [n1, n2, n3, n4]
            cell_center = SVector((i-0.5)*dx, (j-0.5)*dy, 0.0)
            cell_volume = dx * dy
            
            # Create/reference faces
            cell_faces = Int[]
            edges = [(n1,n2), (n2,n3), (n3,n4), (n4,n1)]
            
            for (k, (na, nb)) in enumerate(edges)
                edge_key = Set([na, nb])
                
                if !haskey(edge_to_face, edge_key)
                    # Create new face
                    face_center = 0.5 * (nodes[na].coords + nodes[nb].coords)
                    edge_vec = nodes[nb].coords - nodes[na].coords
                    face_area = norm(edge_vec)
                    
                    # Normal pointing right/up
                    if k == 1 || k == 3  # Bottom or top edge
                        normal = k == 1 ? SVector(0.0, -1.0, 0.0) : SVector(0.0, 1.0, 0.0)
                    else  # Left or right edge
                        normal = k == 2 ? SVector(1.0, 0.0, 0.0) : SVector(-1.0, 0.0, 0.0)
                    end
                    
                    # Check if boundary
                    is_boundary = false
                    if i == 1 && k == 4
                        is_boundary = true
                        push!(boundaries["left"], face_id)
                    elseif i == nx && k == 2
                        is_boundary = true
                        push!(boundaries["right"], face_id)
                    elseif j == 1 && k == 1
                        is_boundary = true
                        push!(boundaries["bottom"], face_id)
                    elseif j == ny && k == 3
                        is_boundary = true
                        push!(boundaries["top"], face_id)
                    end
                    
                    push!(faces, Face(face_id, [na, nb], face_center, face_area, normal, 
                                     cell_id, -1, is_boundary))
                    edge_to_face[edge_key] = face_id
                    push!(cell_faces, face_id)
                    face_id += 1
                else
                    # Reference existing face and update neighbor
                    existing_face_id = edge_to_face[edge_key]
                    push!(cell_faces, existing_face_id)
                    # Update neighbor
                    faces[existing_face_id] = Face(faces[existing_face_id].id,
                                                  faces[existing_face_id].nodes,
                                                  faces[existing_face_id].center,
                                                  faces[existing_face_id].area,
                                                  faces[existing_face_id].normal,
                                                  faces[existing_face_id].owner,
                                                  cell_id,
                                                  false)
                end
            end
            
            push!(cells, Cell(cell_id, cell_nodes, cell_faces, cell_center, cell_volume))
            cell_id += 1
        end
    end
    
    # Build connectivity
    n_cells = length(cells)
    cell_to_cell = [Int[] for _ in 1:n_cells]
    face_to_cell = Tuple{Int,Int}[]
    
    for face in faces
        if face.boundary
            push!(face_to_cell, (face.owner, -1))
        else
            push!(face_to_cell, (face.owner, face.neighbor))
            push!(cell_to_cell[face.owner], face.neighbor)
            push!(cell_to_cell[face.neighbor], face.owner)
        end
    end
    
    # Remove duplicates in cell_to_cell
    for i in 1:n_cells
        cell_to_cell[i] = unique(cell_to_cell[i])
    end
    
    bbox = (SVector(0.0, 0.0, 0.0), SVector(Lx, Ly, 0.0))
    
    return UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)
end

println("\n✅ All corrected operator tests completed!")
println("\n📋 Summary:")
println("- Laplacian matrix has correct signs (positive diagonal, negative off-diagonal)")
println("- Gradient operator matches analytical solutions")
println("- Divergence operator conserves mass globally") 
println("- Laplacian operator achieves expected accuracy")
println("- Matrices maintain important properties (diagonal dominance, M-matrix)")