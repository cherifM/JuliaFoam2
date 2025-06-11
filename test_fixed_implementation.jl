# Test the fixed implementation

push!(LOAD_PATH, joinpath(@__DIR__, "src"))
using CFD
using LinearAlgebra
using SparseArrays
using StaticArrays
using CFD.CFDCore: ScalarField, Face, Cell, Node, UnstructuredMesh

# Include the fixed module
include("src/Numerics/fvm_fixed.jl")
using .fvm_fixed

# Create the same 1D mesh
function create_1d_mesh()
    nodes = [
        Node(1, SVector(0.0, 0.0, 0.0), true),
        Node(2, SVector(0.25, 0.0, 0.0), false),
        Node(3, SVector(0.5, 0.0, 0.0), false),
        Node(4, SVector(0.75, 0.0, 0.0), false),
        Node(5, SVector(1.0, 0.0, 0.0), true)
    ]
    
    cells = [
        Cell(1, [1,2], [1,2], SVector(0.125, 0.0, 0.0), 0.25),
        Cell(2, [2,3], [2,3], SVector(0.375, 0.0, 0.0), 0.25),
        Cell(3, [3,4], [3,4], SVector(0.625, 0.0, 0.0), 0.25),
        Cell(4, [4,5], [4,5], SVector(0.875, 0.0, 0.0), 0.25)
    ]
    
    faces = [
        Face(1, [1,2], SVector(0.0, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 1, -1, true),
        Face(2, [1,2], SVector(0.25, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 1, 2, false),
        Face(3, [2,3], SVector(0.5, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 2, 3, false),
        Face(4, [3,4], SVector(0.75, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 3, 4, false),
        Face(5, [4,5], SVector(1.0, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 4, -1, true)
    ]
    
    boundaries = Dict{String, Vector{Int}}(
        "left" => [1],
        "right" => [5]
    )
    
    cell_to_cell = [[2], [1,3], [2,4], [3]]
    face_to_cell = [(1,-1), (1,2), (2,3), (3,4), (4,-1)]
    bbox = (SVector(0.0, 0.0, 0.0), SVector(1.0, 0.0, 0.0))
    
    return UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)
end

println("Testing FIXED FVM Implementation")
println("=" ^ 40)

mesh = create_1d_mesh()
phi_data = zeros(4)

bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
    "left" => CFDCore.DirichletBC((x,y,z,t) -> 0.0),
    "right" => CFDCore.DirichletBC((x,y,z,t) -> 1.0)
)

phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)

# Test the fixed laplacian
lap_matrix = fvm_fixed.laplacian(1.0, phi_field)

println("Fixed Matrix A:")
A = Array(lap_matrix.A)
for i in 1:4
    println("  $(A[i,:])")
end
println("Fixed RHS b: $(lap_matrix.b)")

# Check signs
diag_elements = [A[i,i] for i in 1:size(A,1)]
all_positive_diag = all(d > 0 for d in diag_elements)
println("✓ Positive diagonals: $all_positive_diag")

all_negative_off_diag = true
for i in 1:size(A,1), j in 1:size(A,2)
    if i != j && abs(A[i,j]) > 1e-12 && A[i,j] > 0
        all_negative_off_diag = false
        break
    end
end
println("✓ Negative off-diagonals: $all_negative_off_diag")

# Now let's think about what equation we're actually solving
println("\nEquation analysis:")
println("We want to solve: ∇²φ = -2")
println("With BCs: φ(0) = 0, φ(1) = 1")
println("Analytical: φ = -x² + 2x")

# For the finite volume method, we're discretizing:
# ∫_V ∇²φ dV = ∫_V (-2) dV
# Using divergence theorem: ∫_∂V ∇φ·n dS = -2V
# For each cell: Σ_faces (∇φ)_f · S_f = -2 * V_cell

# The matrix equation A*φ = rhs should represent this
# So rhs should be -2 * V_cell for each cell

cell_volumes = [mesh.cells[i].volume for i in 1:4]
rhs_correct = -2.0 * cell_volumes
println("Cell volumes: $cell_volumes")
println("Correct RHS (no boundary): $rhs_correct")

# Add boundary contributions
rhs_with_bc = rhs_correct + lap_matrix.b
println("RHS with boundary: $rhs_with_bc")

# Solve
solution = A \ rhs_with_bc

println("\nSolution comparison:")
# Analytical solution at cell centers
dx = 0.25
analytical = Float64[]
for i in 1:4
    x = (i - 0.5) * dx
    phi_x = -x^2 + 2*x
    push!(analytical, phi_x)
end

println("Analytical: $analytical")
println("Numerical:  $solution")
println("Error: $(norm(solution - analytical))")

# Check if our matrix actually represents ∇²
# Apply matrix to analytical solution
laplacian_of_analytical = A * analytical
println("\nMatrix verification:")
println("A * φ_analytical = $laplacian_of_analytical")
println("Should be close to: $rhs_correct")
println("Difference: $(norm(laplacian_of_analytical - rhs_correct))")

success = norm(solution - analytical) < 0.01
println("\n🎯 FIXED TEST RESULT: $(success ? "PASSED ✅" : "FAILED ❌")")

if !success
    println("Error is still: $(norm(solution - analytical))")
    println("Let's check the matrix coefficients...")
    
    # For 1D FV, with dx=0.25, area=1, the coefficients should be:
    # D_f = gamma * area / distance = 1 * 1 / 0.25 = 4
    
    expected_diag = [8.0, 8.0, 8.0, 8.0]  # Two faces per internal cell, one per boundary
    expected_offdiag = -4.0
    
    println("Expected diagonal: $expected_diag")
    println("Actual diagonal: $diag_elements")
    println("Expected off-diagonal: $expected_offdiag")
    
    # Check one off-diagonal
    actual_offdiag = A[1,2]
    println("Actual off-diagonal [1,2]: $actual_offdiag")
end