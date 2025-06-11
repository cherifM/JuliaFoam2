# Debug the matrix equation setup

push!(LOAD_PATH, joinpath(@__DIR__, "src"))
using CFD
using LinearAlgebra
using SparseArrays
using StaticArrays
using CFD.CFDCore: ScalarField, Face, Cell, Node, UnstructuredMesh
import CFD.Numerics.fvm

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

println("Matrix Equation Analysis")
println("=" ^ 40)

mesh = create_1d_mesh()
phi_data = zeros(4)  # Start with zeros

bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
    "left" => CFDCore.DirichletBC((x,y,z,t) -> 0.0),
    "right" => CFDCore.DirichletBC((x,y,z,t) -> 1.0)
)

phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)

# Get the laplacian matrix
lap_matrix = fvm.laplacian(1.0, phi_field)

println("Matrix A:")
display(Array(lap_matrix.A))
println("\nRHS vector b:")
display(lap_matrix.b)

# The equation we're solving is: A*φ = rhs
# where rhs = source + b
# For d²φ/dx² = -2, source = -2 everywhere

source = -2.0 * ones(4)
rhs = source + lap_matrix.b

println("\nSource term: $source")
println("Combined RHS (source + b): $rhs")

# Solve the system
solution = lap_matrix.A \ rhs

println("\nNumerical solution: $solution")

# Correct analytical solution: φ = -x² + 2x
dx = 0.25
analytical = []
for i in 1:4
    x = (i - 0.5) * dx
    phi_x = -x^2 + 2*x
    push!(analytical, phi_x)
end

println("Analytical solution: $analytical")
println("Error: $(norm(solution - analytical))")

# Let's check what the matrix represents
println("\nMatrix equation analysis:")
println("If A represents ∇²φ, then A*φ should equal ∇²φ = -2")

# Apply the matrix to the analytical solution
laplacian_of_analytical = lap_matrix.A * analytical
println("A * φ_analytical = $laplacian_of_analytical")
println("This should be close to $source if our matrix is correct")

# Check row by row what's happening
println("\nDetailed matrix analysis:")
A = Array(lap_matrix.A)
for i in 1:4
    println("Row $i: $(A[i,:]) * φ + b[$i] = $(A[i,:]' * analytical + lap_matrix.b[i])")
end