# Test with the correct PyFVTool pattern: SUBTRACT the diffusion matrix

push!(LOAD_PATH, joinpath(@__DIR__, "src"))
using CFD
using LinearAlgebra
using SparseArrays
using StaticArrays
using CFD.CFDCore: ScalarField, Face, Cell, Node, UnstructuredMesh

# Include the final correct module
include("src/Numerics/fvm_final_correct.jl")
using .fvm_final_correct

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

println("Testing CORRECT PyFVTool Pattern: SUBTRACT Diffusion Matrix")
println("=" ^ 70)

mesh = create_1d_mesh()
phi_data = zeros(4)

bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
    "left" => CFDCore.DirichletBC((x,y,z,t) -> 0.0),
    "right" => CFDCore.DirichletBC((x,y,z,t) -> 1.0)
)

phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)

# Get diffusion matrix (has negative diagonal, positive off-diagonal like PyFVTool)
diff_matrix = fvm_final_correct.laplacian(1.0, phi_field)

println("Diffusion Matrix A (negative diagonal, positive off-diagonal):")
A_diff = Array(diff_matrix.A)
for i in 1:4
    println("  $(A_diff[i,:])")
end
println("Diffusion RHS b: $(diff_matrix.b)")

# Following PyFVTool pattern exactly: equation is -diffusion_matrix = 0
# For steady diffusion: ∇·(-D∇φ) = 0  =>  -diffusion_matrix * φ = boundary_contributions
# Rearranged: diffusion_matrix * φ = -boundary_contributions

# Since we want to solve: ∇·(-D∇φ) = source
# The equation becomes: -diffusion_matrix * φ = source
# Rearranged: diffusion_matrix * φ = -source

# For our test case: ∇²φ = -2, so ∇·(-∇φ) = +2
# Therefore: source = +2

source = 2.0 * ones(4)
println("\nSource term: $source")

# The RHS is: -source + boundary terms from diffusion matrix
rhs = -source + diff_matrix.b
println("Final RHS: $rhs")

# Solve: A_diff * φ = rhs  
solution = A_diff \ rhs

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

# Verify that our diffusion matrix actually represents -∇²
verification = A_diff * analytical
expected_laplacian = +2.0 * ones(4) + diff_matrix.b  # The +2 because ∇²φ = -2 for our analytical solution
println("\nVerification:")
println("A_diff * φ_analytical = $verification")
println("Expected (for ∇²φ = -2): $expected_laplacian")
println("Verification error: $(norm(verification - expected_laplacian))")

success = error < 0.05
println("\n🎯 PYFVTOOL PATTERN TEST: $(success ? "PASSED ✅" : "FAILED ❌")")

if success
    println("\n🎉 SUCCESS! Proper PyFVTool/XCALibre pattern implemented!")
    println("Key insights from external tools:")
    println("- Diffusion matrix has NEGATIVE diagonal, POSITIVE off-diagonal")
    println("- Equation solved as: -diffusion_matrix * φ = source")
    println("- Equivalent to: diffusion_matrix * φ = -source + boundary_terms")
    println("- This gives physically correct finite volume discretization")
else
    println("\nStill debugging... Error: $error")
    
    # Let's manually check what ∇²φ should be for our analytical solution
    println("\nManual verification:")
    println("For φ = -x² + 2x:")
    println("dφ/dx = -2x + 2")
    println("d²φ/dx² = -2")
    println("So ∇²φ = -2 everywhere, which matches our source term")
end