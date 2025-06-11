# Test with the corrected RHS sign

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

println("Testing with CORRECTED RHS Sign")
println("=" ^ 40)

mesh = create_1d_mesh()
phi_data = zeros(4)

bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
    "left" => CFDCore.DirichletBC((x,y,z,t) -> 0.0),
    "right" => CFDCore.DirichletBC((x,y,z,t) -> 1.0)
)

phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)

# Get the matrix
lap_matrix = fvm_fixed.laplacian(1.0, phi_field)
A = Array(lap_matrix.A)
b = lap_matrix.b

println("Matrix A:")
for i in 1:4
    println("  $(A[i,:])")
end
println("Matrix RHS b: $b")

# The KEY insight: we need to use the CORRECT sign for the source term
# Our matrix A represents the discrete Laplacian with positive diagonal convention
# For ∇²φ = -2, the equation becomes: A*φ = -(-2) * V = +2 * V

cell_volumes = [mesh.cells[i].volume for i in 1:4]
println("\nCell volumes: $cell_volumes")

# CORRECTED source term sign!
source_corrected = +2.0 * cell_volumes  # POSITIVE, not negative!
println("Corrected source (positive): $source_corrected")

# Add boundary contributions
rhs_final = source_corrected + b
println("Final RHS: $rhs_final")

# Solve
solution = A \ rhs_final

println("\nSolution comparison:")
# Analytical solution: φ = -x² + 2x
dx = 0.25
analytical = Float64[]
for i in 1:4
    x = (i - 0.5) * dx
    phi_x = -x^2 + 2*x
    push!(analytical, phi_x)
end

println("Analytical: $analytical")
println("Numerical:  $solution")
error = norm(solution - analytical)
println("Error: $error")

# Verify that our matrix times analytical gives the correct RHS
verification = A * analytical
println("\nVerification:")
println("A * φ_analytical = $verification")
println("Should equal:      $rhs_final")
println("Verification error: $(norm(verification - rhs_final))")

success = error < 0.01
println("\n🎯 CORRECTED RHS TEST: $(success ? "PASSED ✅" : "FAILED ❌")")

if success
    println("\n🎉 SUCCESS! The issue was the source term sign!")
    println("Key insight: When rearranging ∇²φ = source to get positive diagonals,")
    println("the source term sign must also be flipped in the RHS.")
else
    println("\nStill not working. Error: $error")
end