# Comprehensive Operator Validation Tests
# Tests all basic mathematical operators with analytical solutions

push!(LOAD_PATH, joinpath(@__DIR__, "..", "..", "src"))
using CFD
using Test
using LinearAlgebra
using StaticArrays
using SparseArrays
using CFD.CFDCore: ScalarField, VectorField, Face, Cell, Node, UnstructuredMesh, DirichletBC, NeumannBC
using CFD.Utilities
import CFD.Numerics.fvc
import CFD.Numerics.fvm

println("🔬 Comprehensive Operator Validation Tests")
println("=" ^ 70)

# Helper function to create a simple 1D mesh for testing
function create_1d_mesh(n::Int; L::Float64=1.0)
    """Create a uniform 1D mesh with n cells"""
    dx = L / n
    
    # Create nodes
    nodes = Node{Float64,3}[]
    for i in 0:n
        x = i * dx
        push!(nodes, Node(i+1, SVector(x, 0.0, 0.0), false))
    end
    
    # Create cells and faces
    cells = Cell{Float64,3}[]
    faces = Face{Float64,3}[]
    boundaries = Dict{String, Vector{Int}}()
    boundaries["left"] = [1]
    boundaries["right"] = [n+1]
    
    # Create faces
    for i in 1:(n+1)
        face_center = SVector((i-1)*dx, 0.0, 0.0)
        face_normal = i == 1 ? SVector(-1.0, 0.0, 0.0) : SVector(1.0, 0.0, 0.0)
        face_area = 1.0
        
        if i == 1  # Left boundary
            owner = 1
            neighbor = -1
            is_boundary = true
        elseif i == n+1  # Right boundary
            owner = n
            neighbor = -1
            is_boundary = true
        else  # Internal face
            owner = i-1
            neighbor = i
            is_boundary = false
        end
        
        push!(faces, Face(i, [i, i+1], face_center, face_area, face_normal, owner, neighbor, is_boundary))
    end
    
    # Create cells
    for i in 1:n
        cell_center = SVector((i-0.5)*dx, 0.0, 0.0)
        cell_volume = dx
        cell_nodes = [i, i+1]
        cell_faces = i == 1 ? [1, 2] : i == n ? [n, n+1] : [i, i+1]
        
        push!(cells, Cell(i, cell_nodes, cell_faces, cell_center, cell_volume))
    end
    
    # Create connectivity
    cell_to_cell = [Int[] for _ in 1:n]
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
    
    # Bounding box
    bbox = (SVector(0.0, 0.0, 0.0), SVector(L, 0.0, 0.0))
    
    return UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)
end

# Helper function to create a 2D cartesian mesh
function create_2d_cartesian_mesh(nx::Int, ny::Int; Lx::Float64=1.0, Ly::Float64=1.0)
    """Create a uniform 2D cartesian mesh"""
    dx = Lx / nx
    dy = Ly / ny
    
    # Create nodes
    nodes = Node{Float64,3}[]
    node_id = 1
    for j in 0:ny
        for i in 0:nx
            x = i * dx
            y = j * dy
            push!(nodes, Node(node_id, SVector(x, y, 0.0), false))
            node_id += 1
        end
    end
    
    # Create cells and faces
    cells = Cell{Float64,3}[]
    faces = Face{Float64,3}[]
    boundaries = Dict{String, Vector{Int}}()
    boundaries["left"] = Int[]
    boundaries["right"] = Int[]
    boundaries["bottom"] = Int[]
    boundaries["top"] = Int[]
    
    face_id = 1
    cell_id = 1
    
    # Create cells and their faces
    for j in 1:ny
        for i in 1:nx
            # Cell center
            cell_center = SVector((i-0.5)*dx, (j-0.5)*dy, 0.0)
            cell_volume = dx * dy
            
            # Node indices for this cell
            n1 = (j-1)*(nx+1) + i      # SW
            n2 = (j-1)*(nx+1) + i+1    # SE  
            n3 = j*(nx+1) + i+1        # NE
            n4 = j*(nx+1) + i          # NW
            cell_nodes = [n1, n2, n3, n4]
            
            # Create 4 faces for this cell
            cell_faces = Int[]
            
            # Bottom face
            if j == 1
                face_center = SVector((i-0.5)*dx, 0.0, 0.0)
                face_normal = SVector(0.0, -1.0, 0.0)
                push!(faces, Face(face_id, [n1, n2], face_center, dx, face_normal, cell_id, -1, true))
                push!(boundaries["bottom"], face_id)
                push!(cell_faces, face_id)
                face_id += 1
            end
            
            # Right face
            if i == nx
                face_center = SVector(Lx, (j-0.5)*dy, 0.0)
                face_normal = SVector(1.0, 0.0, 0.0)
                push!(faces, Face(face_id, [n2, n3], face_center, dy, face_normal, cell_id, -1, true))
                push!(boundaries["right"], face_id)
                push!(cell_faces, face_id)
                face_id += 1
            end
            
            # Top face
            if j == ny
                face_center = SVector((i-0.5)*dx, Ly, 0.0)
                face_normal = SVector(0.0, 1.0, 0.0)
                push!(faces, Face(face_id, [n3, n4], face_center, dx, face_normal, cell_id, -1, true))
                push!(boundaries["top"], face_id)
                push!(cell_faces, face_id)
                face_id += 1
            end
            
            # Left face
            if i == 1
                face_center = SVector(0.0, (j-0.5)*dy, 0.0)
                face_normal = SVector(-1.0, 0.0, 0.0)
                push!(faces, Face(face_id, [n4, n1], face_center, dy, face_normal, cell_id, -1, true))
                push!(boundaries["left"], face_id)
                push!(cell_faces, face_id)
                face_id += 1
            end
            
            # Internal faces
            # Right internal face
            if i < nx
                neighbor_id = cell_id + 1
                face_center = SVector(i*dx, (j-0.5)*dy, 0.0)
                face_normal = SVector(1.0, 0.0, 0.0)
                push!(faces, Face(face_id, [n2, n3], face_center, dy, face_normal, cell_id, neighbor_id, false))
                push!(cell_faces, face_id)
                face_id += 1
            end
            
            # Top internal face
            if j < ny
                neighbor_id = cell_id + nx
                face_center = SVector((i-0.5)*dx, j*dy, 0.0)
                face_normal = SVector(0.0, 1.0, 0.0)
                push!(faces, Face(face_id, [n3, n4], face_center, dx, face_normal, cell_id, neighbor_id, false))
                push!(cell_faces, face_id)
                face_id += 1
            end
            
            push!(cells, Cell(cell_id, cell_nodes, cell_faces, cell_center, cell_volume))
            cell_id += 1
        end
    end
    
    # Create connectivity
    cell_to_cell = [Int[] for _ in 1:length(cells)]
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
    
    # Bounding box
    bbox = (SVector(0.0, 0.0, 0.0), SVector(Lx, Ly, 0.0))
    
    return UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)
end

# Test 1: 1D Laplacian operator with analytical solution
@testset "1D Laplacian Operator" begin
    println("\n🔢 Test 1: 1D Laplacian Operator")
    println("-" ^ 50)
    
    # Test function: φ(x) = x² 
    # Analytical: ∇²φ = d²φ/dx² = 2
    
    mesh_sizes = [10, 20, 40, 80]
    errors = Float64[]
    
    for n in mesh_sizes
        mesh = create_1d_mesh(n)
        
        # Create field φ = x²
        phi_data = [cell.center[1]^2 for cell in mesh.cells]
        
        # Dirichlet BC: φ(0) = 0, φ(1) = 1
        bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
            "left" => DirichletBC((x,y,z,t) -> 0.0),
            "right" => DirichletBC((x,y,z,t) -> 1.0)
        )
        
        phi_field = ScalarField(:phi, mesh, phi_data, bc_dict, nothing, nothing)
        
        # Apply FVM Laplacian
        laplacian_matrix = fvm.laplacian(1.0, phi_field)
        
        # Calculate numerical result: ∇²φ = -(A*φ + b) (since FVM returns -∇²φ)
        numerical = -(laplacian_matrix.A * phi_field.data + laplacian_matrix.b)
        
        # Analytical solution: ∇²φ = 2 everywhere
        analytical = fill(2.0, length(mesh.cells))
        
        # Calculate error (exclude boundary cells)
        interior_indices = 2:(length(mesh.cells)-1)
        if !isempty(interior_indices)
            error = norm(numerical[interior_indices] - analytical[interior_indices]) / norm(analytical[interior_indices])
            push!(errors, error)
            println("  n=$n: Error = $(round(error, digits=6))")
        end
    end
    
    # Check convergence order
    if length(errors) >= 2
        convergence_orders = [log(errors[i]/errors[i+1]) / log(2.0) for i in 1:(length(errors)-1)]
        println("  Convergence orders: $(round.(convergence_orders, digits=2))")
        
        # Should achieve at least first-order convergence
        @test all(convergence_orders .> 0.8)
        @test errors[end] < errors[1]  # Error should decrease
    end
end

# Test 2: 2D Gradient operator
@testset "2D Gradient Operator" begin
    println("\n📈 Test 2: 2D Gradient Operator")
    println("-" ^ 50)
    
    # Test function: φ(x,y) = x² + 2y²
    # Analytical gradient: ∇φ = (2x, 4y)
    
    mesh_sizes = [5, 10, 20]
    errors = Float64[]
    
    for n in mesh_sizes
        mesh = create_2d_cartesian_mesh(n, n)
        
        # Create field φ = x² + 2y²
        phi_data = [cell.center[1]^2 + 2*cell.center[2]^2 for cell in mesh.cells]
        
        bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
            "left" => NeumannBC((x,y,z,t) -> 0.0),
            "right" => NeumannBC((x,y,z,t) -> 0.0),
            "bottom" => NeumannBC((x,y,z,t) -> 0.0),
            "top" => NeumannBC((x,y,z,t) -> 0.0)
        )
        
        phi_field = ScalarField(:phi, mesh, phi_data, bc_dict, nothing, nothing)
        
        # Calculate FVC gradient
        grad_phi = fvc.grad(phi_field)
        
        # Compare with analytical gradient
        max_error = 0.0
        for (i, cell) in enumerate(mesh.cells)
            x, y = cell.center[1], cell.center[2]
            analytical_grad = SVector(2*x, 4*y, 0.0)
            numerical_grad = grad_phi.data[i]
            
            error = norm(numerical_grad - analytical_grad) / (norm(analytical_grad) + 1e-12)
            max_error = max(max_error, error)
        end
        
        push!(errors, max_error)
        println("  n=$n: Max gradient error = $(round(max_error, digits=6))")
    end
    
    # Check that error decreases with refinement
    if length(errors) >= 2
        @test errors[end] < errors[1]
        println("  ✓ Gradient error decreases with mesh refinement")
    end
end

# Test 3: 2D Divergence operator  
@testset "2D Divergence Operator" begin
    println("\n📉 Test 3: 2D Divergence Operator")
    println("-" ^ 50)
    
    mesh_sizes = [5, 10, 20]
    
    for n in mesh_sizes
        mesh = create_2d_cartesian_mesh(n, n)
        
        # Test 1: Divergence-free field U = (y, -x, 0)
        # Analytical: ∇·U = ∂y/∂x + ∂(-x)/∂y = 0 + 0 = 0
        U_data = [SVector(cell.center[2], -cell.center[1], 0.0) for cell in mesh.cells]
        
        bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}()
        U_field = VectorField(:U, mesh, U_data, bc_dict, nothing, nothing)
        
        # Calculate divergence
        div_U = fvc.div(U_field)
        
        max_div = maximum(abs.(div_U.data))
        println("  n=$n: Divergence-free field max(|∇·U|) = $(round(max_div, digits=8))")
        
        # Should be numerically zero (within discretization error)
        @test max_div < 0.1
        
        # Test 2: Linear field U = (x, y, 0)
        # Analytical: ∇·U = ∂x/∂x + ∂y/∂y = 1 + 1 = 2
        U_linear_data = [SVector(cell.center[1], cell.center[2], 0.0) for cell in mesh.cells]
        U_linear = VectorField(:U_linear, mesh, U_linear_data, bc_dict, nothing, nothing)
        
        div_U_linear = fvc.div(U_linear)
        max_error = maximum(abs.(div_U_linear.data .- 2.0))
        println("  n=$n: Linear field max(|∇·U - 2|) = $(round(max_error, digits=6))")
        
        # Should converge to 2
        @test max_error < 1.0
    end
end

# Test 4: FVM vs FVC Laplacian consistency
@testset "FVM vs FVC Laplacian Consistency" begin
    println("\n⚖️  Test 4: FVM vs FVC Laplacian Consistency")
    println("-" ^ 50)
    
    mesh = create_2d_cartesian_mesh(10, 10)
    
    # Test function: φ(x,y) = sin(πx)sin(πy)
    # Analytical Laplacian: ∇²φ = -2π²sin(πx)sin(πy)
    
    phi_data = [sin(π*cell.center[1]) * sin(π*cell.center[2]) for cell in mesh.cells]
    
    # Use Dirichlet BC with analytical values
    bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
        "left" => DirichletBC((x,y,z,t) -> sin(π*0) * sin(π*y)),
        "right" => DirichletBC((x,y,z,t) -> sin(π*1) * sin(π*y)),
        "bottom" => DirichletBC((x,y,z,t) -> sin(π*x) * sin(π*0)),
        "top" => DirichletBC((x,y,z,t) -> sin(π*x) * sin(π*1))
    )
    
    phi_field = ScalarField(:phi, mesh, phi_data, bc_dict, nothing, nothing)
    
    # FVC Laplacian
    fvc_laplacian = fvc.laplacian(1.0, phi_field)
    
    # FVM Laplacian
    fvm_matrix = fvm.laplacian(1.0, phi_field)
    fvm_result = -(fvm_matrix.A * phi_field.data + fvm_matrix.b)
    
    # Analytical Laplacian
    analytical = [-2*π^2 * sin(π*cell.center[1]) * sin(π*cell.center[2]) for cell in mesh.cells]
    
    # Compare errors
    fvc_error = norm(fvc_laplacian.data - analytical) / norm(analytical)
    fvm_error = norm(fvm_result - analytical) / norm(analytical)
    
    println("  FVC Laplacian error: $(round(fvc_error, digits=6))")
    println("  FVM Laplacian error: $(round(fvm_error, digits=6))")
    
    # Both should give similar accuracy
    @test fvc_error < 0.5
    @test fvm_error < 0.5
    @test abs(fvc_error - fvm_error) < 0.2  # Should be comparable
end

# Test 5: Basic arithmetic operations
@testset "Basic Field Arithmetic" begin
    println("\n➕ Test 5: Basic Field Arithmetic")
    println("-" ^ 50)
    
    mesh = create_2d_cartesian_mesh(5, 5)
    
    # Create test fields
    f1_data = [cell.center[1] for cell in mesh.cells]
    f2_data = [cell.center[2] for cell in mesh.cells]
    
    bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}()
    f1 = ScalarField(:f1, mesh, f1_data, bc_dict, nothing, nothing)
    f2 = ScalarField(:f2, mesh, f2_data, bc_dict, nothing, nothing)
    
    # Test field addition conceptually
    f_sum_data = f1.data .+ f2.data
    f_diff_data = f1.data .- f2.data
    f_prod_data = f1.data .* f2.data
    
    # Test that operations preserve field structure
    @test length(f_sum_data) == length(mesh.cells)
    @test length(f_diff_data) == length(mesh.cells)
    @test length(f_prod_data) == length(mesh.cells)
    
    # Test specific values
    for (i, cell) in enumerate(mesh.cells)
        x, y = cell.center[1], cell.center[2]
        @test f_sum_data[i] ≈ x + y
        @test f_diff_data[i] ≈ x - y
        @test f_prod_data[i] ≈ x * y
    end
    
    println("  ✓ Field arithmetic operations working correctly")
end

# Test 6: Matrix properties
@testset "FVM Matrix Properties" begin
    println("\n🔗 Test 6: FVM Matrix Properties")
    println("-" ^ 50)
    
    mesh = create_2d_cartesian_mesh(10, 10)
    
    # Create a simple field
    phi_data = ones(Float64, length(mesh.cells))
    bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
        "left" => NeumannBC((x,y,z,t) -> 0.0),
        "right" => NeumannBC((x,y,z,t) -> 0.0),
        "bottom" => NeumannBC((x,y,z,t) -> 0.0),
        "top" => NeumannBC((x,y,z,t) -> 0.0)
    )
    
    phi_field = ScalarField(:phi, mesh, phi_data, bc_dict, nothing, nothing)
    
    # Get Laplacian matrix
    lap_matrix = fvm.laplacian(1.0, phi_field)
    A = lap_matrix.A
    
    # Test matrix properties
    n = size(A, 1)
    
    # Test 1: Matrix should be square
    @test size(A, 1) == size(A, 2)
    @test size(A, 1) == length(mesh.cells)
    println("  ✓ Matrix is square with correct dimensions")
    
    # Test 2: Diagonal dominance (for well-posed problems)
    diagonal_elements = diag(A)
    @test all(diagonal_elements .> 0)
    println("  ✓ Diagonal elements are positive")
    
    # Test 3: Symmetry check (should be symmetric for Laplacian with Neumann BC)
    symmetry_error = norm(A - A') / norm(A)
    println("  Matrix symmetry error: $(round(symmetry_error, digits=8))")
    @test symmetry_error < 1e-12
    
    # Test 4: Sparsity pattern
    nnz_ratio = nnz(A) / (n^2)
    println("  Matrix sparsity: $(round(100*(1-nnz_ratio), digits=1))% ($(nnz(A)) non-zeros)")
    @test nnz_ratio < 0.1  # Should be sparse
end

println("\n✅ All comprehensive operator validation tests completed")