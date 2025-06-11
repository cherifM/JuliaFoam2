# Test the corrected laplacian implementation
# This test validates the sign convention fixes

push!(LOAD_PATH, joinpath(@__DIR__, "src"))
using CFD
using LinearAlgebra
using SparseArrays  # Add this for rowvals
using StaticArrays
using CFD.CFDCore: ScalarField, Face, Cell, Node, UnstructuredMesh

# Include the corrected module
include("src/Numerics/fvm_corrected.jl")
using .fvm_corrected

# Create a simple 1D mesh with 4 cells
function create_1d_mesh()
    # Create nodes at x = 0, 0.25, 0.5, 0.75, 1.0
    nodes = [
        Node(1, SVector(0.0, 0.0, 0.0), true),
        Node(2, SVector(0.25, 0.0, 0.0), false),
        Node(3, SVector(0.5, 0.0, 0.0), false),
        Node(4, SVector(0.75, 0.0, 0.0), false),
        Node(5, SVector(1.0, 0.0, 0.0), true)
    ]
    
    # Create cells
    cells = [
        Cell(1, [1,2], [1,2], SVector(0.125, 0.0, 0.0), 0.25),
        Cell(2, [2,3], [2,3], SVector(0.375, 0.0, 0.0), 0.25),
        Cell(3, [3,4], [3,4], SVector(0.625, 0.0, 0.0), 0.25),
        Cell(4, [4,5], [4,5], SVector(0.875, 0.0, 0.0), 0.25)
    ]
    
    # Create faces
    faces = [
        Face(1, [1,2], SVector(0.0, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 1, -1, true),    # Left boundary
        Face(2, [1,2], SVector(0.25, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 1, 2, false),  # Between cell 1 and 2
        Face(3, [2,3], SVector(0.5, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 2, 3, false),   # Between cell 2 and 3
        Face(4, [3,4], SVector(0.75, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 3, 4, false),  # Between cell 3 and 4
        Face(5, [4,5], SVector(1.0, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 4, -1, true)    # Right boundary
    ]
    
    # Create boundaries
    boundaries = Dict{String, Vector{Int}}(
        "left" => [1],
        "right" => [5]
    )
    
    # Create connectivity
    cell_to_cell = [[2], [1,3], [2,4], [3]]
    face_to_cell = [(1,-1), (1,2), (2,3), (3,4), (4,-1)]
    bbox = (SVector(0.0, 0.0, 0.0), SVector(1.0, 0.0, 0.0))
    
    return UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)
end

println("Testing Corrected FVM Laplacian Implementation")
println("=" ^ 50)

# Create mesh
mesh = create_1d_mesh()

# Test 1: Check matrix signs for simple problem
println("\nTest 1: Matrix Sign Convention")
println("-" ^ 30)

# Create a simple field
phi_data = [1.0, 2.0, 3.0, 4.0]  # Linear field

# Create boundary conditions (Dirichlet at both ends)
bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
    "left" => CFDCore.DirichletBC((x,y,z,t) -> 0.0),   # φ = 0 at x = 0
    "right" => CFDCore.DirichletBC((x,y,z,t) -> 5.0)   # φ = 5 at x = 1
)

phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)

# Apply corrected laplacian operator
laplacian_matrix = fvm_corrected.laplacian(1.0, phi_field)

println("Matrix A (corrected):")
display(Array(laplacian_matrix.A))
println("\nSource vector b:")
display(laplacian_matrix.b)

# Verify matrix properties
println("\nMatrix Properties Verification:")
is_valid = fvm_corrected.verify_laplacian_matrix(laplacian_matrix.A, laplacian_matrix.b, "Corrected Laplacian")
println("Matrix passes verification: $is_valid")

# Check diagonal elements are positive
diag_elements = diag(laplacian_matrix.A)
println("Diagonal elements: $diag_elements")
all_positive_diag = all(d > 0 for d in diag_elements)
println("All diagonal elements positive: $all_positive_diag")

# Check off-diagonal elements are negative
off_diag_count = 0
all_negative_off_diag = true
rows = rowvals(laplacian_matrix.A)
vals = nonzeros(laplacian_matrix.A)
for col in 1:size(laplacian_matrix.A, 2)
    for idx in nzrange(laplacian_matrix.A, col)
        row = rows[idx]
        if row != col
            off_diag_count += 1
            if vals[idx] > 1e-12
                all_negative_off_diag = false
                println("Positive off-diagonal found at ($row,$col): $(vals[idx])")
            end
        end
    end
end
println("All off-diagonal elements negative: $all_negative_off_diag")

# Test 2: Analytical verification
println("\nTest 2: Analytical Solution Verification")
println("-" ^ 40)

# For 1D diffusion: d²φ/dx² = -2 with φ(0) = 0, φ(1) = 1
# Analytical solution: φ = x² - x + x = x²
# So at cell centers: φ = [0.125², 0.375², 0.625², 0.875²]

analytical_solution = [cell.center[1]^2 for cell in mesh.cells]
source_term = -2.0 * ones(length(mesh.cells))

# Create RHS with source term
rhs = source_term

# Adjust RHS for matrix equation: A*φ = rhs + b
rhs_adjusted = rhs + laplacian_matrix.b

# Solve
solution = laplacian_matrix.A \ rhs_adjusted

println("Analytical solution: $analytical_solution")
println("Numerical solution:  $solution")
println("Error: $(norm(solution - analytical_solution))")

relative_error = norm(solution - analytical_solution) / norm(analytical_solution)
println("Relative error: $relative_error")

# Test 3: Conservation check
println("\nTest 3: Conservation Properties")
println("-" ^ 30)

# Check row sums (should be close to zero for pure diffusion with no source)
row_sums = [sum(laplacian_matrix.A[i,:]) for i in 1:size(laplacian_matrix.A,1)]
println("Row sums: $row_sums")
max_row_sum = maximum(abs.(row_sums))
println("Maximum row sum magnitude: $max_row_sum")

conservation_ok = max_row_sum < 1e-10
println("Conservation satisfied: $conservation_ok")

# Summary
println("\nSUMMARY")
println("=" ^ 50)
println("✓ Matrix sign convention correct: $all_positive_diag && $all_negative_off_diag")
println("✓ Matrix verification passed: $is_valid")
println("✓ Analytical solution accuracy: $(relative_error < 0.1)")
println("✓ Conservation properties: $conservation_ok")

overall_success = all_positive_diag && all_negative_off_diag && is_valid && (relative_error < 0.1) && conservation_ok
println("\n🎯 OVERALL TEST RESULT: $(overall_success ? "PASSED" : "FAILED")")

if overall_success
    println("The corrected FVM implementation successfully fixes the mathematical issues!")
else
    println("Some issues remain in the implementation.")
end