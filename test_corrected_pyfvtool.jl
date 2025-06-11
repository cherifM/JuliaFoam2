# Test with the EXACT PyFVTool pattern based on 1d_diffusion.py example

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

println("Testing EXACT PyFVTool Pattern: Mt - Mdiff + Mbc")
println("=" ^ 70)

mesh = create_1d_mesh()
phi_data = zeros(4)

bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
    "left" => CFDCore.DirichletBC((x,y,z,t) -> 0.0),
    "right" => CFDCore.DirichletBC((x,y,z,t) -> 1.0)
)

phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)

# Get diffusion matrix (Mdiff in PyFVTool terms)
Mdiff = fvm_final_correct.laplacian(1.0, phi_field)

println("Diffusion Matrix Mdiff (PyFVTool's diffusion term):")
A_diff = Array(Mdiff.A)
for i in 1:4
    println("  $(A_diff[i,:])")
end
println("Diffusion RHS (boundary contributions): $(Mdiff.b)")

# Following the EXACT PyFVTool pattern from 1d_diffusion.py line 38:
# Mt - Mdiff + Mbc
# For steady state: Mt = 0 (no time derivative)
# So we have: -Mdiff + source_term

# For our problem: ∇²φ = -2
# This becomes: -(-∇²φ) = -(-2) = 2
# So the equation is: -Mdiff * φ = source where source = +2

source = 2.0 * ones(4)
println("\nSource term (steady diffusion): $source")

# Following PyFVTool exactly: equation is (-Mdiff) * φ = source + boundary_terms
# This means: -A_diff * φ = source + Mdiff.b
# Rearranged: A_diff * φ = -(source + Mdiff.b)

rhs = -(source + Mdiff.b)
println("Final RHS: $rhs")

# Solve: A_diff * φ = rhs  
solution = A_diff \ rhs

println("\nSolution comparison:")
# Analytical solution: φ = -x² + 2x for ∇²φ = -2 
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

# Verify the matrix equation
verification = A_diff * analytical
expected_rhs = -(source + Mdiff.b)
println("\nVerification:")
println("A_diff * φ_analytical = $verification") 
println("Expected RHS = $expected_rhs")
println("Verification error: $(norm(verification - expected_rhs))")

# Check that -A_diff * φ gives the correct diffusion term
neg_A_times_phi = -A_diff * analytical
expected_diffusion = source + Mdiff.b  # This should be ∇²φ + boundary terms
println("\nDiffusion verification:")
println("-A_diff * φ_analytical = $neg_A_times_phi")
println("Expected (∇²φ + boundary): $expected_diffusion")
println("Diffusion error: $(norm(neg_A_times_phi - expected_diffusion))")

success = error < 0.05
println("\n🎯 EXACT PYFVTOOL PATTERN TEST: $(success ? "PASSED ✅" : "FAILED ❌")")

if success
    println("\n🎉 SUCCESS! Exact PyFVTool pattern implemented correctly!")
    println("Key insights:")
    println("- PyFVTool builds diffusion matrix Mdiff with negative diagonal")
    println("- Equation is solved as: (-Mdiff) * φ = source + boundary_terms")
    println("- Equivalent to: Mdiff * φ = -(source + boundary_terms)")
    println("- This matches the standard finite volume approach")
else
    println("\nStill debugging... Error: $error")
    
    # Debug the boundary conditions
    println("\nBoundary analysis:")
    println("Left BC: φ = 0 at x = 0")
    println("Right BC: φ = 1 at x = 1") 
    println("For φ = -x² + 2x: φ(0) = 0 ✓, φ(1) = 1 ✓")
    println("So analytical solution satisfies BCs correctly")
    
    # Let's check what the right RHS should be
    println("\nRHS analysis:")
    println("For ∇²φ = -2, source term should be -2")
    println("PyFVTool equation: -Mdiff * φ = source")
    println("So we need: source = -2")
    
    # Try with corrected source
    corrected_source = -2.0 * ones(4)
    corrected_rhs = -(corrected_source + Mdiff.b)
    corrected_solution = A_diff \ corrected_rhs
    corrected_error = norm(corrected_solution - analytical)
    println("\nWith corrected source = -2:")
    println("Corrected solution: $corrected_solution")
    println("Corrected error: $corrected_error")
end