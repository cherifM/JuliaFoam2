# Script to validate current FVM implementation and identify specific issues
# This will help pinpoint exactly what needs to be fixed

push!(LOAD_PATH, joinpath(@__DIR__, "..", "..", "src"))
using CFD
using LinearAlgebra
using SparseArrays
using StaticArrays
using CFD.CFDCore: ScalarField, VectorField, Face, Cell, Node, UnstructuredMesh
import CFD.Numerics.fvm
import CFD.Numerics.fvc

println("🔍 Validating Current FVM Implementation")
println("=" ^ 70)

# Simple test mesh creation
function create_test_mesh_2x2()
    # 2x2 mesh for easy manual verification
    # 4 cells, 12 faces (4 boundary on each side)
    
    nodes = [
        Node(1, SVector(0.0, 0.0, 0.0), true),
        Node(2, SVector(0.5, 0.0, 0.0), true),
        Node(3, SVector(1.0, 0.0, 0.0), true),
        Node(4, SVector(0.0, 0.5, 0.0), true),
        Node(5, SVector(0.5, 0.5, 0.0), false),
        Node(6, SVector(1.0, 0.5, 0.0), true),
        Node(7, SVector(0.0, 1.0, 0.0), true),
        Node(8, SVector(0.5, 1.0, 0.0), true),
        Node(9, SVector(1.0, 1.0, 0.0), true)
    ]
    
    cells = [
        Cell(1, [1,2,5,4], [1,2,3,4], SVector(0.25, 0.25, 0.0), 0.25),
        Cell(2, [2,3,6,5], [5,6,7,2], SVector(0.75, 0.25, 0.0), 0.25),
        Cell(3, [4,5,8,7], [4,8,9,10], SVector(0.25, 0.75, 0.0), 0.25),
        Cell(4, [5,6,9,8], [7,11,12,8], SVector(0.75, 0.75, 0.0), 0.25)
    ]
    
    faces = Face{Float64,3}[]
    face_id = 1
    
    # Bottom boundary faces
    push!(faces, Face(face_id, [1,2], SVector(0.25, 0.0, 0.0), 0.5, SVector(0.0, -1.0, 0.0), 1, -1, true)); face_id += 1
    push!(faces, Face(face_id, [2,3], SVector(0.75, 0.0, 0.0), 0.5, SVector(0.0, -1.0, 0.0), 2, -1, true)); face_id += 1
    
    # Internal horizontal face between cells 1 and 2
    push!(faces, Face(face_id, [2,5], SVector(0.5, 0.25, 0.0), 0.5, SVector(1.0, 0.0, 0.0), 1, 2, false)); face_id += 1
    
    # Left boundary faces
    push!(faces, Face(face_id, [1,4], SVector(0.0, 0.25, 0.0), 0.5, SVector(-1.0, 0.0, 0.0), 1, -1, true)); face_id += 1
    push!(faces, Face(face_id, [4,7], SVector(0.0, 0.75, 0.0), 0.5, SVector(-1.0, 0.0, 0.0), 3, -1, true)); face_id += 1
    
    # Right boundary faces
    push!(faces, Face(face_id, [3,6], SVector(1.0, 0.25, 0.0), 0.5, SVector(1.0, 0.0, 0.0), 2, -1, true)); face_id += 1
    push!(faces, Face(face_id, [6,9], SVector(1.0, 0.75, 0.0), 0.5, SVector(1.0, 0.0, 0.0), 4, -1, true)); face_id += 1
    
    # Internal vertical face between cells 1 and 3
    push!(faces, Face(face_id, [4,5], SVector(0.25, 0.5, 0.0), 0.5, SVector(0.0, 1.0, 0.0), 1, 3, false)); face_id += 1
    
    # Internal vertical face between cells 2 and 4
    push!(faces, Face(face_id, [5,6], SVector(0.75, 0.5, 0.0), 0.5, SVector(0.0, 1.0, 0.0), 2, 4, false)); face_id += 1
    
    # Internal horizontal face between cells 3 and 4
    push!(faces, Face(face_id, [5,8], SVector(0.5, 0.75, 0.0), 0.5, SVector(1.0, 0.0, 0.0), 3, 4, false)); face_id += 1
    
    # Top boundary faces
    push!(faces, Face(face_id, [7,8], SVector(0.25, 1.0, 0.0), 0.5, SVector(0.0, 1.0, 0.0), 3, -1, true)); face_id += 1
    push!(faces, Face(face_id, [8,9], SVector(0.75, 1.0, 0.0), 0.5, SVector(0.0, 1.0, 0.0), 4, -1, true)); face_id += 1
    
    boundaries = Dict(
        "bottom" => [1, 2],
        "right" => [6, 7],
        "top" => [11, 12],
        "left" => [4, 5]
    )
    
    cell_to_cell = [[2,3], [1,4], [1,4], [2,3]]
    face_to_cell = [(1,-1), (2,-1), (1,2), (1,-1), (3,-1), (2,-1), (4,-1), (1,3), (2,4), (3,4), (3,-1), (4,-1)]
    bbox = (SVector(0.0, 0.0, 0.0), SVector(1.0, 1.0, 0.0))
    
    return UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)
end

# Test 1: Check Laplacian matrix signs
println("\n📊 Test 1: Checking Laplacian Matrix Signs")
println("-" ^ 50)

mesh = create_test_mesh_2x2()

# Create uniform field
phi_data = ones(4)
bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
    "left" => CFDCore.NeumannBC((x,y,z,t) -> 0.0),
    "right" => CFDCore.NeumannBC((x,y,z,t) -> 0.0),
    "bottom" => CFDCore.NeumannBC((x,y,z,t) -> 0.0),
    "top" => CFDCore.NeumannBC((x,y,z,t) -> 0.0)
)
phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)

# Get laplacian matrix
lap = fvm.laplacian(1.0, phi_field, non_orthogonal_correction=false)
A = Matrix(lap.A)

println("\nLaplacian matrix A:")
display(A)

# Check diagonal signs
println("\nDiagonal entries: ", diag(A))
diagonal_positive = all(diag(A) .> 0)
println("All diagonal entries positive? ", diagonal_positive ? "✅ YES" : "❌ NO")

# Check off-diagonal signs
off_diag_negative = true
for i in 1:size(A,1)
    for j in 1:size(A,2)
        if i != j && abs(A[i,j]) > 1e-12 && A[i,j] > 0
            off_diag_negative = false
            println("Found positive off-diagonal at ($i,$j): $(A[i,j])")
        end
    end
end
println("All off-diagonal entries non-positive? ", off_diag_negative ? "✅ YES" : "❌ NO")

# Check row sums (should be near zero for Neumann BC)
row_sums = sum(A, dims=2)
println("\nRow sums: ", vec(row_sums))
println("Row sums near zero? ", all(abs.(row_sums) .< 1e-10) ? "✅ YES" : "❌ NO")

# Test 2: Check gradient calculation
println("\n\n🔺 Test 2: Checking Gradient Operator")
println("-" ^ 50)

# Linear field φ = x + 2y
phi_data = [0.25 + 2*0.25, 0.75 + 2*0.25, 0.25 + 2*0.75, 0.75 + 2*0.75]
phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)

# Calculate gradient
try
    grad_phi = fvc.grad(phi_field, CFD.Numerics.GaussGradient())
    println("Gradient calculation successful")
    
    # Expected gradient: [1, 2, 0]
    println("\nCalculated gradients:")
    for i in 1:4
        println("Cell $i: ", grad_phi.data[i])
    end
    
    # Check if close to expected
    expected = SVector(1.0, 2.0, 0.0)
    max_error = maximum(norm(grad_phi.data[i] - expected) for i in 1:4)
    println("\nMax error from expected [1,2,0]: $max_error")
    println("Gradient accurate? ", max_error < 0.1 ? "✅ YES" : "❌ NO")
catch e
    println("❌ Gradient calculation failed: $e")
end

# Test 3: Check divergence operator
println("\n\n🌊 Test 3: Checking Divergence Operator")
println("-" ^ 50)

# Uniform velocity field
U_data = [SVector(1.0, 0.0, 0.0) for _ in 1:4]
bc_dict_U = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
    "left" => CFDCore.DirichletBC((x,y,z,t) -> SVector(1.0, 0.0, 0.0)),
    "right" => CFDCore.DirichletBC((x,y,z,t) -> SVector(1.0, 0.0, 0.0)),
    "bottom" => CFDCore.DirichletBC((x,y,z,t) -> SVector(1.0, 0.0, 0.0)),
    "top" => CFDCore.DirichletBC((x,y,z,t) -> SVector(1.0, 0.0, 0.0))
)
U_field = CFDCore.VectorField(:U, mesh, U_data, bc_dict_U)

try
    divU = fvc.div(U_field, CFD.Numerics.CentralDifferencing())
    println("Divergence calculation successful")
    
    println("\nDivergence values:")
    for i in 1:4
        println("Cell $i: ", divU.data[i])
    end
    
    # Should be zero for uniform field
    max_div = maximum(abs.(divU.data))
    println("\nMax divergence: $max_div")
    println("Divergence near zero? ", max_div < 0.1 ? "✅ YES" : "❌ NO")
    
    # Check conservation
    total_div = sum(divU.data .* [cell.volume for cell in mesh.cells])
    println("Total divergence (conservation): $total_div")
    println("Global conservation? ", abs(total_div) < 1e-10 ? "✅ YES" : "❌ NO")
catch e
    println("❌ Divergence calculation failed: $e")
end

# Test 4: Simple diffusion problem
println("\n\n🎯 Test 4: Solving Simple Diffusion")
println("-" ^ 50)

# Solve -∇²φ = 0 with φ=0 on left, φ=1 on right
bc_dict_diff = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
    "left" => CFDCore.DirichletBC((x,y,z,t) -> 0.0),
    "right" => CFDCore.DirichletBC((x,y,z,t) -> 1.0),
    "bottom" => CFDCore.NeumannBC((x,y,z,t) -> 0.0),
    "top" => CFDCore.NeumannBC((x,y,z,t) -> 0.0)
)

phi_data = zeros(4)
phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict_diff)

try
    lap = fvm.laplacian(1.0, phi_field)
    
    # Since we're solving -∇²φ = 0, and lap.A represents -∇², we solve A*φ = -b
    solution = lap.A \ (-lap.b)
    
    println("Solution: ", solution)
    
    # Expected: linear variation from 0 to 1
    # Cells 1,3 should be ~0.25, cells 2,4 should be ~0.75
    expected = [0.25, 0.75, 0.25, 0.75]
    error = norm(solution - expected)
    println("Expected: ", expected)
    println("Error: $error")
    println("Solution reasonable? ", error < 0.1 ? "✅ YES" : "❌ NO")
catch e
    println("❌ Diffusion solve failed: $e")
end

# Summary
println("\n\n📋 VALIDATION SUMMARY")
println("=" ^ 70)

issues = String[]

if !diagonal_positive
    push!(issues, "❌ Laplacian diagonal entries are not all positive")
end

if !off_diag_negative
    push!(issues, "❌ Laplacian off-diagonal entries are not all non-positive")
end

if length(issues) == 0
    println("✅ All basic tests passed - implementation appears correct!")
else
    println("⚠️ Issues found:")
    for issue in issues
        println("  - $issue")
    end
    println("\nThese issues need to be fixed according to the Mathematical Corrections Guide.")
end

println("\n💡 Next steps:")
println("1. If issues found, apply fixes from MATHEMATICAL_CORRECTIONS_GUIDE.md")
println("2. Run test/numerical/test_corrected_operators.jl to verify fixes")
println("3. Run comprehensive validation suite on realistic problems")