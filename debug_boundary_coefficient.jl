# Debug boundary coefficient calculation

push!(LOAD_PATH, joinpath(@__DIR__, "src"))
using CFD
using LinearAlgebra
using StaticArrays
using SparseArrays
using CFD.CFDCore: ScalarField, Face, Cell, Node, UnstructuredMesh, DirichletBC, NeumannBC
import CFD.Numerics.fvm

println("🔍 Debug Boundary Coefficient Calculation")
println("=" ^ 50)

# Simple 1-cell test with boundaries on both sides
# Cell 1: [0, 1], center at 0.5, volume = 1

# Nodes
nodes = [
    Node(1, SVector(0.0, 0.0, 0.0), false),    # x = 0
    Node(2, SVector(1.0, 0.0, 0.0), false)     # x = 1
]

# Cell
cells = [
    Cell(1, [1,2], [1,2], SVector(0.5, 0.0, 0.0), 1.0)     # Cell 1: center=0.5, volume=1
]

# Faces
faces = [
    Face(1, [1], SVector(0.0, 0.0, 0.0), 1.0, SVector(-1.0, 0.0, 0.0), 1, -1, true),     # Left boundary
    Face(2, [2], SVector(1.0, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 1, -1, true)       # Right boundary
]

# Boundaries
boundaries = Dict{String, Vector{Int}}(
    "left" => [1],
    "right" => [2]
)

# Connectivity
cell_to_cell = [Int[]]   # Cell 1 has no internal neighbors
face_to_cell = [(1, -1), (1, -1)]   # Both faces are boundaries

bbox = (SVector(0.0, 0.0, 0.0), SVector(1.0, 0.0, 0.0))
mesh = UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)

# Boundary conditions: φ(0) = 0, φ(1) = 1
bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
    "left" => DirichletBC((x,y,z,t) -> 0.0),
    "right" => DirichletBC((x,y,z,t) -> 1.0)
)

phi_field = ScalarField(:phi, mesh, [0.5], bc_dict, nothing, nothing)

# Apply FVM Laplacian
println("Applying FVM Laplacian to 1-cell problem...")
laplacian_matrix = fvm.laplacian(1.0, phi_field)

A = laplacian_matrix.A
b = laplacian_matrix.b

println("\nMatrix A:")
println(Array(A))
println("\nSource vector b: ", b)

# Manual calculation
println("\nManual calculation:")
println("Cell center: ", cells[1].center[1])
println("Left face at: ", faces[1].center[1])
println("Right face at: ", faces[2].center[1])

d_left = norm(faces[1].center - cells[1].center)
d_right = norm(faces[2].center - cells[1].center)
println("Distance to left boundary: ", d_left)
println("Distance to right boundary: ", d_right)

ap_left = 1.0 * 1.0 / d_left   # gamma * area / distance
ap_right = 1.0 * 1.0 / d_right
println("Left boundary coefficient: ", ap_left)
println("Right boundary coefficient: ", ap_right)
println("Total diagonal: ", ap_left + ap_right)

b_left = ap_left * 0.0   # left BC value
b_right = ap_right * 1.0  # right BC value
println("Source from left BC: ", b_left)
println("Source from right BC: ", b_right)
println("Total source: ", b_left + b_right)

# After volume normalization
cell_volume = cells[1].volume
println("\nAfter volume normalization:")
println("Diagonal coefficient: ", (ap_left + ap_right) / cell_volume)
println("Source term: ", (b_left + b_right) / cell_volume)

# For finite difference, we expect:
# d²φ/dx² ≈ (φ(1) - 2φ(0.5) + φ(0)) / (0.5)²
# With φ(0)=0, φ(1)=1, this gives:
# ∇²φ = (1 - 2*0.5 + 0) / 0.25 = 0 / 0.25 = 0
# But φ(x) = x² gives ∇²φ = 2, so we should test with that function
println("\nFor test function φ(x) = x²:")
println("φ at cell center (0.5): ", 0.5^2)
println("Expected ∇²φ = 2")

# Test the discretization
phi_test = [0.5^2]  # φ = x² at cell center
result = A * phi_test + b
println("A*φ + b = ", result[1])
println("Expected 2, got: ", result[1])