# Simple FVM Debug - basic 3-cell test

push!(LOAD_PATH, joinpath(@__DIR__, "..", "..", "src"))
using CFD
using LinearAlgebra
using StaticArrays
using SparseArrays
using CFD.CFDCore: ScalarField, Face, Cell, Node, UnstructuredMesh, DirichletBC, NeumannBC
import CFD.Numerics.fvm

println("🔍 Simple FVM Debug - 3 Cell Test")
println("=" ^ 50)

# Create minimal 3-cell 1D mesh manually
# Cell 1: [0, 1/3], Cell 2: [1/3, 2/3], Cell 3: [2/3, 1]

# Nodes
nodes = [
    Node(1, SVector(0.0, 0.0, 0.0), false),    # x = 0
    Node(2, SVector(1/3, 0.0, 0.0), false),    # x = 1/3  
    Node(3, SVector(2/3, 0.0, 0.0), false),    # x = 2/3
    Node(4, SVector(1.0, 0.0, 0.0), false)     # x = 1
]

# Cells
cells = [
    Cell(1, [1,2], [1,2], SVector(1/6, 0.0, 0.0), 1/3),     # Cell 1: center=1/6, volume=1/3
    Cell(2, [2,3], [2,3], SVector(0.5, 0.0, 0.0), 1/3),     # Cell 2: center=1/2, volume=1/3  
    Cell(3, [3,4], [3,4], SVector(5/6, 0.0, 0.0), 1/3)      # Cell 3: center=5/6, volume=1/3
]

# Faces
faces = [
    Face(1, [1], SVector(0.0, 0.0, 0.0), 1.0, SVector(-1.0, 0.0, 0.0), 1, -1, true),     # Left boundary
    Face(2, [2], SVector(1/3, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 1, 2, false),      # Interface 1-2
    Face(3, [3], SVector(2/3, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 2, 3, false),      # Interface 2-3
    Face(4, [4], SVector(1.0, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 3, -1, true)       # Right boundary
]

# Boundaries
boundaries = Dict{String, Vector{Int}}(
    "left" => [1],
    "right" => [4]
)

# Connectivity
cell_to_cell = [
    [2],      # Cell 1 connects to Cell 2
    [1, 3],   # Cell 2 connects to Cells 1 and 3
    [2]       # Cell 3 connects to Cell 2
]

face_to_cell = [
    (1, -1),  # Face 1: boundary (cell 1)
    (1, 2),   # Face 2: internal (cells 1-2)
    (2, 3),   # Face 3: internal (cells 2-3)  
    (3, -1)   # Face 4: boundary (cell 3)
]

bbox = (SVector(0.0, 0.0, 0.0), SVector(1.0, 0.0, 0.0))

mesh = UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)

println("Created 3-cell mesh:")
println("  Cell centers: ", [cell.center[1] for cell in mesh.cells])
println("  Cell volumes: ", [cell.volume for cell in mesh.cells])
println("  Face centers: ", [face.center[1] for face in mesh.faces])

# Test function φ(x) = x²  
# Analytical ∇²φ = 2 everywhere
phi_data = [cell.center[1]^2 for cell in mesh.cells]
println("\\nField values φ = x²: ", phi_data)

# Boundary conditions: φ(0) = 0, φ(1) = 1
bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
    "left" => DirichletBC((x,y,z,t) -> 0.0),
    "right" => DirichletBC((x,y,z,t) -> 1.0)
)

phi_field = ScalarField(:phi, mesh, phi_data, bc_dict, nothing, nothing)

# Apply FVM Laplacian
println("\\nApplying FVM Laplacian...")
laplacian_matrix = fvm.laplacian(1.0, phi_field)

A = laplacian_matrix.A
b = laplacian_matrix.b

println("\\nMatrix A:")
A_dense = Array(A)
for i in 1:3
    println("  Row $i: [$(A_dense[i,1]), $(A_dense[i,2]), $(A_dense[i,3])]")
end

println("\\nSource vector b: ", b)

# Manual calculation of what matrix should be
println("\\nExpected matrix calculation:")
dx = 1/3  # Cell spacing

# For interior cell (cell 2):
# ∇²φ ≈ (φ₃ - φ₂)/dx - (φ₂ - φ₁)/dx divided by dx
# = (φ₃ - 2φ₂ + φ₁) / dx²
# So coefficient should be 1/dx² = 9

expected_coeff = 1 / (dx^2)
println("Expected coefficient magnitude: $expected_coeff")

# Expected matrix for standard 1D finite difference:
# [ 9  -9   0 ] [φ₁]   [9*0]   (left BC: φ₀ = 0)
# [-9  18  -9 ] [φ₂] = [ 0 ]   (interior)  
# [ 0  -9   9 ] [φ₃]   [9*1]   (right BC: φ₄ = 1)

A_expected = [
    9.0  -9.0   0.0;
   -9.0  18.0  -9.0;
    0.0  -9.0   9.0
]

b_expected = [9.0, 0.0, 9.0]

println("\\nExpected A:")
for i in 1:3
    println("  Row $i: [$(A_expected[i,1]), $(A_expected[i,2]), $(A_expected[i,3])]")
end
println("Expected b: ", b_expected)

println("\\nDifferences:")
println("Matrix diff:")
println(A_dense - A_expected)
println("Source diff: ", b - b_expected)

# Test matrix-vector multiplication
numerical_result = A * phi_data + b
println("\\nA*φ + b = ", numerical_result)
println("Expected ∇²φ = 2: ", [2.0, 2.0, 2.0])
println("Error: ", numerical_result - [2.0, 2.0, 2.0])

# Check if negation gives correct result
println("\\n-(A*φ + b) = ", -numerical_result)
println("Error with negation: ", -numerical_result - [2.0, 2.0, 2.0])