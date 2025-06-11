# Test Poisson equation solve

push!(LOAD_PATH, joinpath(@__DIR__, "src"))
using CFD
using LinearAlgebra
using StaticArrays
using SparseArrays
using CFD.CFDCore: ScalarField, Face, Cell, Node, UnstructuredMesh, DirichletBC, NeumannBC
import CFD.Numerics.fvm

println("🧪 Test Poisson Equation Solve")
println("=" ^ 40)

# Create 3-cell mesh 
dx = 1/3
nodes = [
    Node(1, SVector(0.0, 0.0, 0.0), false),
    Node(2, SVector(dx, 0.0, 0.0), false),
    Node(3, SVector(2*dx, 0.0, 0.0), false),
    Node(4, SVector(1.0, 0.0, 0.0), false)
]

cells = [
    Cell(1, [1,2], [1,2], SVector(dx/2, 0.0, 0.0), dx),
    Cell(2, [2,3], [2,3], SVector(3*dx/2, 0.0, 0.0), dx),
    Cell(3, [3,4], [3,4], SVector(5*dx/2, 0.0, 0.0), dx)
]

faces = [
    Face(1, [1], SVector(0.0, 0.0, 0.0), 1.0, SVector(-1.0, 0.0, 0.0), 1, -1, true),
    Face(2, [2], SVector(dx, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 1, 2, false),
    Face(3, [3], SVector(2*dx, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 2, 3, false),
    Face(4, [4], SVector(1.0, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 3, -1, true)
]

boundaries = Dict{String, Vector{Int}}("left" => [1], "right" => [4])
cell_to_cell = [[2], [1, 3], [2]]
face_to_cell = [(1, -1), (1, 2), (2, 3), (3, -1)]
bbox = (SVector(0.0, 0.0, 0.0), SVector(1.0, 0.0, 0.0))

mesh = UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)

# Problem: -∇²φ = 2 with φ(0)=0, φ(1)=1
# Analytical solution: φ(x) = x² (since -d²(x²)/dx² = -2)

bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
    "left" => DirichletBC((x,y,z,t) -> 0.0),
    "right" => DirichletBC((x,y,z,t) -> 1.0)
)

# Start with arbitrary field values
phi_initial = [0.1, 0.2, 0.3]
phi_field = ScalarField(:phi, mesh, phi_initial, bc_dict, nothing, nothing)

# Get Laplacian matrix
laplacian_result = fvm.laplacian(1.0, phi_field)
A = laplacian_result.A
b = laplacian_result.b

println("Laplacian matrix A:")
A_dense = Array(A)
for i in 1:3
    println("  [", join([round(A_dense[i,j], digits=3) for j in 1:3], ", "), "]")
end
println("Source vector b: ", [round(x, digits=3) for x in b])

# The equation -∇²φ = 2 becomes A*φ = -2 + boundary terms
# For our matrix, we need to solve: A*φ = RHS
# where RHS accounts for the source -2 and boundary conditions

# Source term: -2 everywhere (from -∇²φ = 2)
source_term = fill(2.0, 3)  # Note: positive 2 because our A represents ∇²

# Solve the system
rhs = source_term + b  # Include boundary contributions
println("\\nRHS = source + boundary: ", [round(x, digits=3) for x in rhs])

phi_solution = A \ rhs
println("\\nSolved φ: ", [round(x, digits=3) for x in phi_solution])

# Analytical solution at cell centers
phi_analytical = [cells[i].center[1]^2 for i in 1:3]
println("Analytical φ: ", [round(x, digits=3) for x in phi_analytical])

error = abs.(phi_solution - phi_analytical)
println("Error: ", [round(x, digits=6) for x in error])
println("Max error: ", round(maximum(error), digits=6))

if maximum(error) < 1e-10
    println("✅ PERFECT: Solution matches analytical")
elseif maximum(error) < 1e-6
    println("✅ EXCELLENT: Very good accuracy")
elseif maximum(error) < 1e-3
    println("⚠️  GOOD: Acceptable accuracy")
else
    println("❌ POOR: Unacceptable error")
end

# Verify the Laplacian of the solution
println("\\nVerification - Laplacian of solution:")
computed_laplacian = A * phi_solution + b
expected_laplacian = fill(2.0, 3)  # ∇²φ should be 2 everywhere
println("Computed ∇²φ: ", [round(x, digits=3) for x in computed_laplacian])
println("Expected ∇²φ: ", [round(x, digits=3) for x in expected_laplacian])
laplacian_error = abs.(computed_laplacian - expected_laplacian)
println("Laplacian error: ", [round(x, digits=6) for x in laplacian_error])