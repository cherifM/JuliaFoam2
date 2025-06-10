# Simple test to verify the sign convention of the laplacian operator

push!(LOAD_PATH, joinpath(@__DIR__, "..", "..", "src"))
using CFD
using LinearAlgebra
using StaticArrays
using CFD.CFDCore: ScalarField, Face, Cell, Node, UnstructuredMesh
import CFD.Numerics.fvm

# Create a simple 1D mesh with 3 cells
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

# Create mesh
mesh = create_1d_mesh()

# Create a field φ = x² (so ∇²φ = 2)
phi_data = [cell.center[1]^2 for cell in mesh.cells]

# Create boundary conditions
bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
    "left" => CFDCore.DirichletBC((x,y,z,t) -> 0.0),   # φ = 0 at x = 0
    "right" => CFDCore.DirichletBC((x,y,z,t) -> 1.0)   # φ = 1 at x = 1
)

phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)

# Apply laplacian operator
laplacian_matrix = fvm.laplacian(1.0, phi_field)

println("Matrix A:")
display(Array(laplacian_matrix.A))
println("\nSource vector b:")
display(laplacian_matrix.b)

# Apply the operator
result = laplacian_matrix.A * phi_field.data + laplacian_matrix.b

println("\nField values (φ = x²):")
display(phi_field.data)

println("\nA*φ + b (should be -2 if operator is -∇²):")
display(result)

# Check what happens if we solve -∇²φ = -2
rhs = -2 * ones(length(mesh.cells))
solution = laplacian_matrix.A \ (rhs - laplacian_matrix.b)

println("\nSolution of A*φ = rhs - b where rhs = -2:")
display(solution)

println("\nExpected values [x² for x in cell centers]:")
display([cell.center[1]^2 for cell in mesh.cells])