# Comprehensive 1D Analytical Validation Tests
# Reference: Always check against XCALibre.jl implementation

push!(LOAD_PATH, joinpath(@__DIR__, "..", "..", "src"))
using CFD
using LinearAlgebra
using StaticArrays
using SparseArrays
using CFD.CFDCore: ScalarField, Face, Cell, Node, UnstructuredMesh, DirichletBC, NeumannBC
import CFD.Numerics.fvm
import CFD.Numerics.fvc

println("🧮 Comprehensive 1D Analytical Validation")
println("Referencing XCALibre.jl for correctness")
println("=" ^ 60)

function create_uniform_1d_mesh(n_cells::Int, L::Float64 = 1.0)
    """Create uniform 1D mesh following XCALibre conventions"""
    dx = L / n_cells
    
    # Nodes
    nodes = [Node(i, SVector((i-1)*dx, 0.0, 0.0), false) for i in 1:(n_cells+1)]
    
    # Cells (following XCALibre cell center calculation)
    cells = Cell{Float64,3}[]
    for i in 1:n_cells
        node_ids = [i, i+1]
        face_ids = [i, i+1]
        center = SVector((i-0.5)*dx, 0.0, 0.0)  # Cell center
        volume = dx
        push!(cells, Cell(i, node_ids, face_ids, center, volume))
    end
    
    # Faces (following XCALibre face conventions)
    faces = Face{Float64,3}[]
    
    # Left boundary face
    push!(faces, Face(1, [1], SVector(0.0, 0.0, 0.0), 1.0, SVector(-1.0, 0.0, 0.0), 1, -1, true))
    
    # Internal faces (between cells)
    for i in 2:n_cells
        face_center = SVector((i-1)*dx, 0.0, 0.0)
        push!(faces, Face(i, [i], face_center, 1.0, SVector(1.0, 0.0, 0.0), i-1, i, false))
    end
    
    # Right boundary face
    push!(faces, Face(n_cells+1, [n_cells+1], SVector(L, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), n_cells, -1, true))
    
    # Connectivity
    boundaries = Dict{String, Vector{Int}}("left" => [1], "right" => [n_cells+1])
    cell_to_cell = [Int[] for _ in 1:n_cells]
    for i in 1:n_cells
        if i > 1; push!(cell_to_cell[i], i-1); end
        if i < n_cells; push!(cell_to_cell[i], i+1); end
    end
    
    face_to_cell = [(1, -1)]
    for i in 2:n_cells
        push!(face_to_cell, (i-1, i))
    end
    push!(face_to_cell, (n_cells, -1))
    
    bbox = (SVector(0.0, 0.0, 0.0), SVector(L, 0.0, 0.0))
    return UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)
end

# =============================================================================
# TEST 1: 1D Steady Heat Conduction (Simple Linear Solution)
# =============================================================================
function test_1d_heat_conduction()
    println("\\n📊 TEST 1: 1D Steady Heat Conduction")
    println("-" ^ 50)
    println("Problem: -k∇²T = 0 on [0,1] with T(0)=0, T(1)=100")
    println("Analytical: T(x) = 100x (linear temperature profile)")
    println("Expected ∇²T = 0 everywhere")
    
    for n_cells in [5, 10, 20]
        println("\\nMesh: $n_cells cells")
        mesh = create_uniform_1d_mesh(n_cells)
        
        # Analytical solution: T(x) = 100x
        T_analytical = [100 * cell.center[1] for cell in mesh.cells]
        
        # Boundary conditions
        bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
            "left" => DirichletBC((x,y,z,t) -> 0.0),    # T(0) = 0
            "right" => DirichletBC((x,y,z,t) -> 100.0)  # T(1) = 100
        )
        
        T_field = ScalarField(:T, mesh, T_analytical, bc_dict, nothing, nothing)
        
        # Apply Laplacian (k=1.0 for simplicity)
        laplacian_result = fvm.laplacian(1.0, T_field)
        
        # For steady state with no source: ∇²T should be 0
        computed_laplacian = laplacian_result.A * T_analytical + laplacian_result.b
        expected_laplacian = zeros(n_cells)
        
        error = abs.(computed_laplacian)
        max_error = maximum(error)
        
        println("  T_analytical: ", [round(T, digits=2) for T in T_analytical[1:min(5,end)]], "...")
        println("  ∇²T computed: ", [round(L, digits=6) for L in computed_laplacian[1:min(5,end)]], "...")
        println("  Max |∇²T|:    ", round(max_error, digits=8))
        
        if max_error < 1e-12
            println("  ✅ PERFECT: Machine precision accuracy")
        elseif max_error < 1e-8
            println("  ✅ EXCELLENT: Very high accuracy")
        elseif max_error < 1e-4
            println("  ✅ GOOD: Acceptable accuracy")
        else
            println("  ❌ POOR: Unacceptable error")
        end
    end
end

# =============================================================================
# TEST 2: 1D Diffusion with Constant Source (Quadratic Solution)
# =============================================================================
function test_1d_diffusion_source()
    println("\\n📊 TEST 2: 1D Diffusion with Constant Source")
    println("-" ^ 50)
    println("Problem: -∇²φ = 2 on [0,1] with φ(0)=0, φ(1)=1")
    println("Analytical: φ(x) = x² (since -d²(x²)/dx² = -2)")
    println("Expected ∇²φ = -2 everywhere")
    
    for n_cells in [5, 10, 20]
        println("\\nMesh: $n_cells cells")
        mesh = create_uniform_1d_mesh(n_cells)
        
        # Analytical solution: φ(x) = x²
        phi_analytical = [cell.center[1]^2 for cell in mesh.cells]
        
        # Boundary conditions: φ(0) = 0², φ(1) = 1²
        bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
            "left" => DirichletBC((x,y,z,t) -> 0.0),
            "right" => DirichletBC((x,y,z,t) -> 1.0)
        )
        
        phi_field = ScalarField(:phi, mesh, phi_analytical, bc_dict, nothing, nothing)
        
        # Apply Laplacian
        laplacian_result = fvm.laplacian(1.0, phi_field)
        
        # For φ(x) = x²: ∇²φ = 2, but our equation is -∇²φ = 2, so ∇²φ = -2
        computed_laplacian = laplacian_result.A * phi_analytical + laplacian_result.b
        expected_laplacian = fill(-2.0, n_cells)
        
        error = abs.(computed_laplacian - expected_laplacian)
        max_error = maximum(error)
        
        println("  φ_analytical: ", [round(p, digits=3) for p in phi_analytical[1:min(5,end)]], "...")
        println("  ∇²φ computed: ", [round(L, digits=3) for L in computed_laplacian[1:min(5,end)]], "...")
        println("  ∇²φ expected: ", [round(L, digits=3) for L in expected_laplacian[1:min(5,end)]], "...")
        println("  Max error:    ", round(max_error, digits=6))
        
        if max_error < 1e-10
            println("  ✅ PERFECT: Near machine precision")
        elseif max_error < 1e-6
            println("  ✅ EXCELLENT: Very high accuracy")
        elseif max_error < 1e-3
            println("  ✅ GOOD: Acceptable accuracy")
        else
            println("  ❌ POOR: Unacceptable error - check boundary conditions")
        end
    end
end

# =============================================================================
# TEST 3: 1D Poisson with Sinusoidal Source
# =============================================================================
function test_1d_poisson_sinusoidal()
    println("\\n📊 TEST 3: 1D Poisson with Sinusoidal Source")
    println("-" ^ 50)
    println("Problem: -∇²φ = π²sin(πx) on [0,1] with φ(0)=φ(1)=0")
    println("Analytical: φ(x) = sin(πx)")
    println("Verification: -d²(sin(πx))/dx² = -(-π²sin(πx)) = π²sin(πx) ✓")
    
    n_cells = 50  # Need fine mesh for sinusoidal function
    println("\\nMesh: $n_cells cells")
    mesh = create_uniform_1d_mesh(n_cells)
    
    # Analytical solution: φ(x) = sin(πx)
    phi_analytical = [sin(π * cell.center[1]) for cell in mesh.cells]
    
    # Boundary conditions: φ(0) = sin(0) = 0, φ(1) = sin(π) = 0
    bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
        "left" => DirichletBC((x,y,z,t) -> 0.0),
        "right" => DirichletBC((x,y,z,t) -> 0.0)
    )
    
    phi_field = ScalarField(:phi, mesh, phi_analytical, bc_dict, nothing, nothing)
    
    # Apply Laplacian
    laplacian_result = fvm.laplacian(1.0, phi_field)
    
    # Expected: ∇²φ = -π²sin(πx)
    computed_laplacian = laplacian_result.A * phi_analytical + laplacian_result.b
    expected_laplacian = [-π^2 * sin(π * cell.center[1]) for cell in mesh.cells]
    
    error = abs.(computed_laplacian - expected_laplacian)
    max_error = maximum(error)
    
    println("  φ_analytical: ", [round(p, digits=3) for p in phi_analytical[1:5]], "...")
    println("  ∇²φ computed: ", [round(L, digits=3) for L in computed_laplacian[1:5]], "...")
    println("  ∇²φ expected: ", [round(L, digits=3) for L in expected_laplacian[1:5]], "...")
    println("  Max error:    ", round(max_error, digits=6))
    
    if max_error < 0.1
        println("  ✅ GOOD: Acceptable for smooth function")
    elseif max_error < 1.0
        println("  ⚠️  FAIR: Moderate accuracy")
    else
        println("  ❌ POOR: Insufficient accuracy for smooth function")
    end
end

# =============================================================================
# TEST 4: Conservation Test (Integral Properties)
# =============================================================================
function test_conservation_properties()
    println("\\n📊 TEST 4: Conservation Properties")
    println("-" ^ 50)
    println("Testing: ∫∇²φ dV = ∮∇φ·n dS (divergence theorem)")
    
    n_cells = 10
    mesh = create_uniform_1d_mesh(n_cells)
    
    # Test with φ(x) = x²
    phi_analytical = [cell.center[1]^2 for cell in mesh.cells]
    
    bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
        "left" => DirichletBC((x,y,z,t) -> 0.0),
        "right" => DirichletBC((x,y,z,t) -> 1.0)
    )
    
    phi_field = ScalarField(:phi, mesh, phi_analytical, bc_dict, nothing, nothing)
    
    # Compute volume integral of Laplacian
    laplacian_result = fvm.laplacian(1.0, phi_field)
    laplacian_values = laplacian_result.A * phi_analytical + laplacian_result.b
    
    volume_integral = sum(laplacian_values[i] * mesh.cells[i].volume for i in 1:n_cells)
    
    # Compute surface integral ∇φ·n = dφ/dx at boundaries
    # For φ(x) = x²: dφ/dx = 2x
    # At x=0: ∇φ·n = -2*0 = 0 (outward normal is -1)
    # At x=1: ∇φ·n = +2*1 = 2 (outward normal is +1)
    surface_integral = 2.0 - 0.0  # Right boundary - Left boundary
    
    conservation_error = abs(volume_integral - surface_integral)
    
    println("  Volume integral ∫∇²φ dV: ", round(volume_integral, digits=6))
    println("  Surface integral ∮∇φ·n dS: ", round(surface_integral, digits=6))
    println("  Conservation error: ", round(conservation_error, digits=8))
    
    if conservation_error < 1e-10
        println("  ✅ PERFECT: Conservation satisfied to machine precision")
    elseif conservation_error < 1e-6
        println("  ✅ EXCELLENT: Very good conservation")
    else
        println("  ❌ POOR: Conservation violated - check implementation")
    end
end

# Run all tests
println("\\n🚀 Starting Comprehensive 1D Validation")
println("Following XCALibre.jl methodology...")

test_1d_heat_conduction()
test_1d_diffusion_source()
test_1d_poisson_sinusoidal()
test_conservation_properties()

println("\\n" ^ 2)
println("🏁 Validation Complete")
println("=" ^ 60)
println("📋 Summary: Check each test for PASS/FAIL status")
println("🔧 If failures persist, compare boundary handling with XCALibre")
println("📖 Reference: XCALibre.jl/src/Discretise/")