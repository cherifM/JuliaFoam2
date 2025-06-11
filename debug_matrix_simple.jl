# Simple debug of the matrix equation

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

println("Debugging Matrix Equation")
println("=" ^ 30)

mesh = create_1d_mesh()
phi_data = zeros(4)

bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
    "left" => CFDCore.DirichletBC((x,y,z,t) -> 0.0),
    "right" => CFDCore.DirichletBC((x,y,z,t) -> 1.0)
)

phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)
lap_matrix = fvm.laplacian(1.0, phi_field)

A = Array(lap_matrix.A)
b = lap_matrix.b

println("Matrix A:")
for i in 1:4
    println("  $(A[i,:])")
end
println("Vector b: $b")

# The boundary condition values
bc_left = 0.0
bc_right = 1.0

println("\nBoundary conditions:")
println("  Left (x=0): φ = $bc_left")
println("  Right (x=1): φ = $bc_right")

# For 1D finite differences, the standard discretization is:
# (φ[i+1] - 2φ[i] + φ[i-1]) / dx² = source[i]
# With dx = 0.25, dx² = 0.0625

dx = 0.25
dx2 = dx^2

println("\nExpected finite difference stencil:")
println("  (φ[i+1] - 2φ[i] + φ[i-1]) / dx² = -2")
println("  dx = $dx, dx² = $dx2")
println("  So: φ[i+1] - 2φ[i] + φ[i-1] = -2 * $dx2 = $(-2 * dx2)")

# Let's manually set up the correct system
println("\nManual finite difference setup:")

# For cell 1 (i=1): φ[0] - 2φ[1] + φ[2] = -2*dx²
# where φ[0] = bc_left = 0
# So: 0 - 2φ[1] + φ[2] = -0.125
# Rearranged: -2φ[1] + φ[2] = -0.125

# For cell 2 (i=2): φ[1] - 2φ[2] + φ[3] = -0.125
# For cell 3 (i=3): φ[2] - 2φ[3] + φ[4] = -0.125
# For cell 4 (i=4): φ[3] - 2φ[4] + φ[5] = -0.125
# where φ[5] = bc_right = 1
# So: φ[3] - 2φ[4] + 1 = -0.125
# Rearranged: φ[3] - 2φ[4] = -1.125

A_manual = [
    -2.0  1.0  0.0  0.0;
     1.0 -2.0  1.0  0.0;
     0.0  1.0 -2.0  1.0;
     0.0  0.0  1.0 -2.0
]

b_manual = [-0.125, -0.125, -0.125, -1.125]

println("Manual matrix A:")
for i in 1:4
    println("  $(A_manual[i,:])")
end
println("Manual RHS: $b_manual")

# Solve the manual system
sol_manual = A_manual \ b_manual
println("Manual solution: $sol_manual")

# Analytical solution at cell centers
dx = 0.25
analytical = Float64[]
for i in 1:4
    x = (i - 0.5) * dx
    phi_x = -x^2 + 2*x
    push!(analytical, phi_x)
end
println("Analytical solution: $analytical")
println("Manual vs Analytical error: $(norm(sol_manual - analytical))")

# Now let's see what our current matrix gives
source = -2.0 * ones(4)
rhs_current = source + b
sol_current = A \ rhs_current
println("\nCurrent implementation:")
println("  RHS: $rhs_current")
println("  Solution: $sol_current")
println("  vs Analytical error: $(norm(sol_current - analytical))")

# The issue is likely in the scaling/normalization