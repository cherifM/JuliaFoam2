# Test the main corrected fvm.jl implementation

push!(LOAD_PATH, joinpath(@__DIR__, "src"))
using CFD
using LinearAlgebra
using SparseArrays
using StaticArrays
using CFD.CFDCore: ScalarField, Face, Cell, Node, UnstructuredMesh
import CFD.Numerics.fvm

# Create the same test mesh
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

println("Testing MAIN Corrected FVM Implementation")
println("=" ^ 50)

# Create mesh and field
mesh = create_1d_mesh()
phi_data = [1.0, 2.0, 3.0, 4.0]

bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
    "left" => CFDCore.DirichletBC((x,y,z,t) -> 0.0),
    "right" => CFDCore.DirichletBC((x,y,z,t) -> 5.0)
)

phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)

# Test the corrected main laplacian
println("Testing the main fvm.laplacian function...")
laplacian_matrix = fvm.laplacian(1.0, phi_field)

println("\nMatrix A (main corrected):")
display(Array(laplacian_matrix.A))
println("\nSource vector b:")
display(laplacian_matrix.b)

# Check diagonal elements
diag_elements = [laplacian_matrix.A[i,i] for i in 1:size(laplacian_matrix.A,1)]
println("\nDiagonal elements: $diag_elements")
all_positive_diag = all(d > 0 for d in diag_elements)
println("All diagonal elements positive: $all_positive_diag")

# Check off-diagonal elements
A = laplacian_matrix.A
println("\nOff-diagonal check:")
all_negative_off_diag = true
for i in 1:size(A,1)
    for j in 1:size(A,2)
        if i != j && abs(A[i,j]) > 1e-12
            if A[i,j] > 0
                println("Positive off-diagonal at ($i,$j): $(A[i,j])")
                all_negative_off_diag = false
            end
        end
    end
end
println("All off-diagonal elements negative: $all_negative_off_diag")

# Compare with before and after
println("\n" * "="^50)
println("MAIN IMPLEMENTATION TEST RESULTS:")
println("✓ Positive diagonals: $all_positive_diag")
println("✓ Negative off-diagonals: $all_negative_off_diag")

success = all_positive_diag && all_negative_off_diag
println("\n🎯 MAIN TEST RESULT: $(success ? "PASSED ✅" : "FAILED ❌")")

if success
    println("\nThe main fvm.jl implementation has been successfully corrected!")
    println("The sign convention issues have been fixed.")
else
    println("\nThe main implementation still has sign issues.")
end