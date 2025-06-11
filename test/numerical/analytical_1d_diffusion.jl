# Comprehensive 1D Analytical Validation Tests
# Tests FVM/FVC operators against known analytical solutions

push!(LOAD_PATH, joinpath(@__DIR__, "..", "..", "src"))
using CFD
using LinearAlgebra
using StaticArrays
using SparseArrays
using CFD.CFDCore: ScalarField, Face, Cell, Node, UnstructuredMesh, DirichletBC, NeumannBC
import CFD.Numerics.fvm
import CFD.Numerics.fvc

println("🧮 Comprehensive 1D Analytical Validation")
println("=" ^ 60)

# =============================================================================
# TEST 1: 1D Steady Diffusion with Analytical Solution
# =============================================================================
println("\n📊 TEST 1: 1D Steady Diffusion")
println("-" ^ 40)

# Problem: -d²φ/dx² = S(x) on [0,1] with φ(0) = 0, φ(1) = 1
# Choose S(x) = 2 (constant source)
# Analytical solution: φ(x) = x² - x + x = x²
# Check: -d²φ/dx² = -d²(x²)/dx² = -2 ✓ (matches source)
# BCs: φ(0) = 0², φ(1) = 1² ✓

function create_1d_mesh(n_cells::Int, L::Float64 = 1.0)
    """Create uniform 1D mesh with n_cells cells on domain [0, L]"""
    
    # Nodes
    dx = L / n_cells
    nodes = [Node(i, SVector((i-1)*dx, 0.0, 0.0), false) for i in 1:(n_cells+1)]
    
    # Cells
    cells = Cell{Float64,3}[]
    for i in 1:n_cells
        node_ids = [i, i+1]
        face_ids = [i, i+1]  # Left and right faces
        center = SVector((i-0.5)*dx, 0.0, 0.0)
        volume = dx
        push!(cells, Cell(i, node_ids, face_ids, center, volume))
    end
    
    # Faces  
    faces = Face{Float64,3}[]
    # Left boundary face
    push!(faces, Face(1, [1], SVector(0.0, 0.0, 0.0), 1.0, SVector(-1.0, 0.0, 0.0), 1, -1, true))
    
    # Internal faces
    for i in 2:n_cells
        face_center = SVector((i-1)*dx, 0.0, 0.0)
        push!(faces, Face(i, [i], face_center, 1.0, SVector(1.0, 0.0, 0.0), i-1, i, false))
    end
    
    # Right boundary face
    push!(faces, Face(n_cells+1, [n_cells+1], SVector(L, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), n_cells, -1, true))
    
    # Boundaries
    boundaries = Dict{String, Vector{Int}}(
        "left" => [1],
        "right" => [n_cells+1]
    )
    
    # Connectivity
    cell_to_cell = Vector{Vector{Int}}()
    for i in 1:n_cells
        neighbors = Int[]
        if i > 1
            push!(neighbors, i-1)
        end
        if i < n_cells
            push!(neighbors, i+1)
        end
        push!(cell_to_cell, neighbors)
    end
    
    face_to_cell = Tuple{Int, Int}[]
    push!(face_to_cell, (1, -1))  # Left boundary
    for i in 2:n_cells
        push!(face_to_cell, (i-1, i))  # Internal faces
    end
    push!(face_to_cell, (n_cells, -1))  # Right boundary
    
    bbox = (SVector(0.0, 0.0, 0.0), SVector(L, 0.0, 0.0))
    
    return UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)
end

function test_1d_steady_diffusion()
    println("Problem: -∇²φ = 2 on [0,1], φ(0)=0, φ(1)=1")
    println("Analytical solution: φ(x) = x²")
    
    # Test different mesh resolutions
    for n_cells in [3, 5, 10, 20]
        println("\\nTesting with $n_cells cells:")
        
        mesh = create_1d_mesh(n_cells)
        
        # Analytical solution at cell centers
        phi_exact = [cell.center[1]^2 for cell in mesh.cells]
        
        # Create field with boundary conditions
        bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
            "left" => DirichletBC((x,y,z,t) -> 0.0),
            "right" => DirichletBC((x,y,z,t) -> 1.0)
        )
        
        phi_field = ScalarField(:phi, mesh, phi_exact, bc_dict, nothing, nothing)
        
        # Apply Laplacian operator
        laplacian_result = fvm.laplacian(1.0, phi_field)
        
        # The equation is: -∇²φ = 2
        # So: ∇²φ = -2
        # Our operator computes: A*φ + b (which should equal ∇²φ)
        numerical_laplacian = laplacian_result.A * phi_exact + laplacian_result.b
        expected_laplacian = fill(-2.0, n_cells)  # ∇²φ = -2 for φ = x²
        
        error = abs.(numerical_laplacian - expected_laplacian)
        max_error = maximum(error)
        
        println("  Cell centers: ", [round(cell.center[1], digits=3) for cell in mesh.cells])
        println("  φ_exact:      ", [round(x, digits=3) for x in phi_exact])
        println("  ∇²φ_numerical:", [round(x, digits=3) for x in numerical_laplacian])
        println("  ∇²φ_expected: ", [round(x, digits=3) for x in expected_laplacian])
        println("  Max error:    ", round(max_error, digits=6))
        
        if max_error < 1e-10
            println("  ✅ PASS: Perfect accuracy")
        elseif max_error < 1e-6
            println("  ✅ PASS: High accuracy")
        elseif max_error < 1e-3
            println("  ⚠️  WARN: Moderate accuracy")
        else
            println("  ❌ FAIL: Poor accuracy")
        end
    end
end

# =============================================================================
# TEST 2: 1D Poisson Equation with Different Source Terms
# =============================================================================
function test_1d_poisson_equation()
    println("\\n📊 TEST 2: 1D Poisson Equation with Various Sources")
    println("-" ^ 50)
    
    # Test case 1: φ(x) = sin(πx), -∇²φ = π²sin(πx)
    println("\\nCase 1: φ(x) = sin(πx)")
    println("Source: S(x) = π²sin(πx)")
    println("BCs: φ(0) = φ(1) = 0")
    
    n_cells = 20
    mesh = create_1d_mesh(n_cells)
    
    # Analytical solution
    phi_exact = [sin(π * cell.center[1]) for cell in mesh.cells]
    source_exact = [π^2 * sin(π * cell.center[1]) for cell in mesh.cells]
    
    bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
        "left" => DirichletBC((x,y,z,t) -> 0.0),
        "right" => DirichletBC((x,y,z,t) -> 0.0)
    )
    
    phi_field = ScalarField(:phi, mesh, phi_exact, bc_dict, nothing, nothing)
    laplacian_result = fvm.laplacian(1.0, phi_field)
    
    # The equation is: -∇²φ = S(x)
    # So: ∇²φ = -S(x)
    numerical_laplacian = laplacian_result.A * phi_exact + laplacian_result.b
    expected_laplacian = -source_exact
    
    error = abs.(numerical_laplacian - expected_laplacian)
    max_error = maximum(error)
    
    println("Max error: ", round(max_error, digits=6))
    if max_error < 1e-2
        println("✅ PASS: Good accuracy for smooth solution")
    else
        println("❌ FAIL: Poor accuracy")
    end
end

# =============================================================================
# TEST 3: Gradient Operator Accuracy
# =============================================================================
function test_gradient_operator()
    println("\\n📊 TEST 3: Gradient Operator Accuracy")
    println("-" ^ 40)
    
    # Test with φ(x) = x², dφ/dx = 2x
    n_cells = 10
    mesh = create_1d_mesh(n_cells)
    
    phi_exact = [cell.center[1]^2 for cell in mesh.cells]
    gradient_exact = [2 * cell.center[1] for cell in mesh.cells]
    
    bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
        "left" => DirichletBC((x,y,z,t) -> 0.0),
        "right" => DirichletBC((x,y,z,t) -> 1.0)
    )
    
    phi_field = ScalarField(:phi, mesh, phi_exact, bc_dict, nothing, nothing)
    
    # Test FVC gradient
    grad_result = fvc.grad(phi_field)
    
    # Extract x-component of gradient at cell centers
    numerical_gradient = [grad_result.data[i][1] for i in 1:length(grad_result.data)]
    
    error = abs.(numerical_gradient - gradient_exact)
    max_error = maximum(error)
    
    println("Function: φ(x) = x²")
    println("Expected gradient: dφ/dx = 2x")
    println("Max error: ", round(max_error, digits=6))
    
    if max_error < 1e-6
        println("✅ PASS: Excellent gradient accuracy")
    elseif max_error < 1e-3
        println("✅ PASS: Good gradient accuracy")
    else
        println("❌ FAIL: Poor gradient accuracy")
    end
end

# Run all tests
test_1d_steady_diffusion()
test_1d_poisson_equation()
test_gradient_operator()