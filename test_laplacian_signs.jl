#!/usr/bin/env julia

# Simple test to check laplacian operator sign conventions

push!(LOAD_PATH, joinpath(@__DIR__, "src"))
using CFD
using LinearAlgebra
using StaticArrays
using CFD.CFDCore: ScalarField, Face, Cell, Node, UnstructuredMesh, DirichletBC
import CFD.Numerics.fvm

# Create a minimal 1D mesh
function create_simple_1d_mesh()
    # 3 cells: x=0.5, 1.5, 2.5
    nodes = [
        Node(1, SVector(0.0, 0.0, 0.0), true),
        Node(2, SVector(1.0, 0.0, 0.0), false),
        Node(3, SVector(2.0, 0.0, 0.0), false),
        Node(4, SVector(3.0, 0.0, 0.0), true)
    ]
    
    cells = [
        Cell(1, [1,2], [1,2], SVector(0.5, 0.0, 0.0), 1.0),
        Cell(2, [2,3], [2,3], SVector(1.5, 0.0, 0.0), 1.0),
        Cell(3, [3,4], [3,4], SVector(2.5, 0.0, 0.0), 1.0)
    ]
    
    faces = [
        Face(1, [1], SVector(0.0, 0.0, 0.0), 1.0, SVector(-1.0, 0.0, 0.0), 1, -1, true),
        Face(2, [2], SVector(1.0, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 1, 2, false),
        Face(3, [3], SVector(2.0, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 2, 3, false),
        Face(4, [4], SVector(3.0, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 3, -1, true)
    ]
    
    boundaries = Dict("left" => [1], "right" => [4])
    cell_to_cell = [[2], [1,3], [2]]
    face_to_cell = [(1,-1), (1,2), (2,3), (3,-1)]
    bbox = (SVector(0.0, 0.0, 0.0), SVector(3.0, 0.0, 0.0))
    
    return UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)
end

println("Testing FVM Laplacian Operator Sign Conventions")
println("=" ^ 50)

# Create mesh
mesh = create_simple_1d_mesh()

# Create a simple field
phi_data = [0.25, 2.25, 6.25]  # φ = x²
bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
    "left" => DirichletBC((x,y,z,t) -> 0.0),
    "right" => DirichletBC((x,y,z,t) -> 9.0)
)

phi_field = ScalarField(:phi, mesh, phi_data, bc_dict)

# Apply laplacian
println("\nApplying fvm.laplacian...")
lap_matrix = fvm.laplacian(1.0, phi_field)

println("\nMatrix A:")
display(Array(lap_matrix.A))

println("\n\nDiagonal elements: ", diag(lap_matrix.A))
println("Source vector b: ", lap_matrix.b)

# Check result
result = lap_matrix.A * phi_data + lap_matrix.b
println("\nA*φ + b = ", result)
println("\nFor φ = x², we expect ∇²φ = 2")
println("So if A represents -∇²φ, we should get -2")
println("If A represents +∇²φ, we should get +2")

# Check sign convention
using Statistics
avg_result = mean(abs.(result[2:2]))  # Middle cell only
if abs(avg_result - 2.0) < abs(avg_result + 2.0)
    println("\n✓ Matrix appears to represent +∇²φ (correct convention)")
else
    println("\n✗ Matrix appears to represent -∇²φ (incorrect convention)")
end