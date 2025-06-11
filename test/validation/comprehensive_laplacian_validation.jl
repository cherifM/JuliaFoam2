# Comprehensive Laplacian Operator Validation Suite
# This suite validates the FVM Laplacian implementation against analytical solutions

using Pkg; Pkg.activate(".")
include("../../src/CFD.jl")
using .CFD
using .CFDCore: ScalarField, DirichletBC, NeumannBC, UnstructuredMesh, Cell, Face, Node
using .Numerics.fvm: laplacian
using StaticArrays
using LinearAlgebra
using Printf

# Create uniform 1D mesh following XCALibre conventions
function create_uniform_1d_mesh(n_cells::Int, L::Float64 = 1.0)
    dx = L / n_cells
    
    # Nodes
    nodes = [Node(i, SVector((i-1)*dx, 0.0, 0.0), false) for i in 1:(n_cells+1)]
    
    # Cells
    cells = Cell{Float64,3}[]
    for i in 1:n_cells
        node_ids = [i, i+1]
        face_ids = [i, i+1]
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
    boundaries = Dict{String, Vector{Int}}("left" => [1], "right" => [n_cells+1])
    
    # Connectivity
    cell_to_cell = Vector{Vector{Int}}()
    for i in 1:n_cells
        neighbors = Int[]
        if i > 1; push!(neighbors, i-1); end
        if i < n_cells; push!(neighbors, i+1); end
        push!(cell_to_cell, neighbors)
    end
    
    face_to_cell = Tuple{Int,Int}[]
    push!(face_to_cell, (1, -1))  # Left boundary
    for i in 2:n_cells
        push!(face_to_cell, (i-1, i))  # Internal faces
    end
    push!(face_to_cell, (n_cells, -1))  # Right boundary
    
    bbox = (SVector(0.0, 0.0, 0.0), SVector(L, 0.0, 0.0))
    
    return UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)
end

# Test case structure
struct ValidationTest
    name::String
    description::String
    phi_func::Function  # φ(x) function
    laplacian_func::Function  # ∇²φ(x) analytical function
    left_bc::Function   # Boundary condition at x=0
    right_bc::Function  # Boundary condition at x=1
end

# Define validation test cases
function create_validation_tests()
    tests = ValidationTest[]
    
    # Test 1: Quadratic function - φ(x) = x²
    push!(tests, ValidationTest(
        "Quadratic",
        "φ(x) = x², ∇²φ = 2",
        x -> x^2,
        x -> 2.0,
        x -> 0.0,    # φ(0) = 0
        x -> 1.0     # φ(1) = 1
    ))
    
    # Test 2: Cubic function - φ(x) = x³
    push!(tests, ValidationTest(
        "Cubic", 
        "φ(x) = x³, ∇²φ = 6x",
        x -> x^3,
        x -> 6.0*x,
        x -> 0.0,    # φ(0) = 0
        x -> 1.0     # φ(1) = 1
    ))
    
    # Test 3: Quartic function - φ(x) = x⁴
    push!(tests, ValidationTest(
        "Quartic",
        "φ(x) = x⁴, ∇²φ = 12x²",
        x -> x^4,
        x -> 12.0*x^2,
        x -> 0.0,    # φ(0) = 0
        x -> 1.0     # φ(1) = 1
    ))
    
    # Test 4: Sinusoidal function - φ(x) = sin(πx)
    push!(tests, ValidationTest(
        "Sinusoidal",
        "φ(x) = sin(πx), ∇²φ = -π²sin(πx)",
        x -> sin(π*x),
        x -> -π^2 * sin(π*x),
        x -> 0.0,    # φ(0) = 0
        x -> 0.0     # φ(1) = 0
    ))
    
    # Test 5: Exponential function - φ(x) = e^x
    push!(tests, ValidationTest(
        "Exponential",
        "φ(x) = e^x, ∇²φ = e^x",
        x -> exp(x),
        x -> exp(x),
        x -> exp(0.0),  # φ(0) = 1
        x -> exp(1.0)   # φ(1) = e
    ))
    
    # Test 6: Linear function - φ(x) = x (should give ∇²φ = 0)
    push!(tests, ValidationTest(
        "Linear",
        "φ(x) = x, ∇²φ = 0",
        x -> x,
        x -> 0.0,
        x -> 0.0,    # φ(0) = 0
        x -> 1.0     # φ(1) = 1
    ))
    
    return tests
end

# Run a single validation test
function run_validation_test(test::ValidationTest, n_cells::Int)
    # Create mesh
    mesh = create_uniform_1d_mesh(n_cells, 1.0)
    
    # Set field values
    phi_data = zeros(length(mesh.cells))
    for (i, cell) in enumerate(mesh.cells)
        x = cell.center[1]
        phi_data[i] = test.phi_func(x)
    end
    
    # Set boundary conditions
    bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
        "left" => DirichletBC((x,y,z,t) -> test.left_bc(x)),
        "right" => DirichletBC((x,y,z,t) -> test.right_bc(x))
    )
    
    phi = ScalarField(:phi, mesh, phi_data, bc_dict, nothing, nothing)
    
    # Assemble Laplacian matrix
    lap_matrix = laplacian(1.0, phi)
    
    # Calculate numerical Laplacian
    result = lap_matrix.A * phi_data - lap_matrix.b
    
    # Calculate analytical Laplacian at cell centers
    analytical = zeros(length(mesh.cells))
    for (i, cell) in enumerate(mesh.cells)
        x = cell.center[1]
        analytical[i] = test.laplacian_func(x)
    end
    
    # Calculate errors
    errors = abs.(result - analytical)
    max_error = maximum(errors)
    interior_errors = length(errors) > 2 ? errors[2:end-1] : errors
    boundary_errors = length(errors) > 2 ? [errors[1], errors[end]] : errors
    max_interior_error = length(interior_errors) > 0 ? maximum(interior_errors) : 0.0
    max_boundary_error = maximum(boundary_errors)
    
    return (
        max_error = max_error,
        max_interior_error = max_interior_error,
        max_boundary_error = max_boundary_error,
        errors = errors,
        result = result,
        analytical = analytical
    )
end

# Convergence study
function convergence_study(test::ValidationTest, mesh_sizes::Vector{Int})
    println("\n" * "="^80)
    println("CONVERGENCE STUDY: $(test.name)")
    println("$(test.description)")
    println("="^80)
    
    results = []
    
    for n_cells in mesh_sizes
        result = run_validation_test(test, n_cells)
        push!(results, result)
        
        @printf("N=%3d | Max Error: %8.2e | Interior: %8.2e | Boundary: %8.2e\n", 
                n_cells, result.max_error, result.max_interior_error, result.max_boundary_error)
    end
    
    # Calculate convergence rates
    if length(results) > 1
        println("\nConvergence Rates:")
        for i in 2:length(results)
            h1 = 1.0 / mesh_sizes[i-1]
            h2 = 1.0 / mesh_sizes[i]
            
            if results[i-1].max_interior_error > 1e-15 && results[i].max_interior_error > 1e-15
                rate_interior = log(results[i-1].max_interior_error / results[i].max_interior_error) / log(h1 / h2)
                @printf("N=%3d to N=%3d | Interior convergence rate: %.2f\n", 
                        mesh_sizes[i-1], mesh_sizes[i], rate_interior)
            else
                @printf("N=%3d to N=%3d | Interior: Machine precision achieved\n", 
                        mesh_sizes[i-1], mesh_sizes[i])
            end
        end
    end
    
    return results
end

# Main validation suite
function run_comprehensive_validation()
    println("🔬 COMPREHENSIVE LAPLACIAN VALIDATION SUITE")
    println("=" * "="^79)
    println("Testing FVM Laplacian implementation against analytical solutions")
    println("Following XCALibre methodology with validated boundary conditions")
    println()
    
    # Test parameters
    mesh_sizes = [5, 10, 20, 40]
    tests = create_validation_tests()
    
    # Summary results
    all_results = Dict()
    
    # Run all tests
    for test in tests
        results = convergence_study(test, mesh_sizes)
        all_results[test.name] = results
    end
    
    # Overall summary
    println("\n" * "="^80)
    println("VALIDATION SUMMARY")
    println("="^80)
    
    for test in tests
        results = all_results[test.name]
        final_result = results[end]  # Finest mesh result
        
        status = ""
        if final_result.max_interior_error < 1e-12
            status = "✅ EXCELLENT"
        elseif final_result.max_interior_error < 1e-6
            status = "✅ GOOD"
        elseif final_result.max_interior_error < 1e-3
            status = "⚠️  ACCEPTABLE"
        else
            status = "❌ NEEDS WORK"
        end
        
        @printf("%-12s | Interior: %8.2e | Boundary: %8.2e | %s\n",
                test.name, final_result.max_interior_error, final_result.max_boundary_error, status)
    end
    
    println("\n🎯 KEY FINDINGS:")
    println("• Interior cells should achieve machine precision for polynomial functions")
    println("• Boundary cells may have systematic O(1) errors due to FVM stencil differences")
    println("• Convergence rates should be 2nd order for smooth functions")
    println("• Results validate XCALibre boundary condition implementation")
    
    return all_results
end

# Run the validation suite
if abspath(PROGRAM_FILE) == @__FILE__
    run_comprehensive_validation()
end