#!/usr/bin/env julia

"""
Debug Least Squares Matrix Construction

Step-by-step analysis of the least squares gradient calculation.
"""

println("🔍 Debugging Least Squares Matrix Construction")
println("=" ^ 49)

# Load modules
include("src/Core/CFDCore.jl")
using .CFDCore

include("src/Utilities/UnstructuredMeshIO.jl")
using .UnstructuredMeshIO

include("src/Utilities/UnstructuredNumerics.jl")
using .UnstructuredNumerics

using LinearAlgebra

# Create simple 2x2 triangular mesh
test_msh_content = """
\$MeshFormat
2.2 0 8
\$EndMeshFormat
\$Nodes
9
1 0.0 0.0 0.0
2 0.5 0.0 0.0
3 1.0 0.0 0.0
4 0.0 0.5 0.0
5 0.5 0.5 0.0
6 1.0 0.5 0.0
7 0.0 1.0 0.0
8 0.5 1.0 0.0
9 1.0 1.0 0.0
\$EndNodes
\$Elements
12
1 1 2 1 1 1 2
2 1 2 1 1 2 3
3 1 2 1 1 3 6
4 1 2 1 1 6 9
5 1 2 1 1 9 8
6 1 2 1 1 8 7
7 1 2 1 1 7 4
8 1 2 1 1 4 1
9 2 2 0 1 1 2 5
10 2 2 0 1 2 3 5
11 2 2 0 1 3 6 5
12 2 2 0 1 1 5 4
\$EndElements
"""

test_file = "debug_matrix.msh"
open(test_file, "w") do f
    write(f, test_msh_content)
end

mesh = read_gmsh(test_file)
rm(test_file)

println("   ✅ Mesh loaded: $(length(mesh.cells)) cells")

# Create linear field f = 2x + 3y + 1 (expected gradient: [2, 3])
field = ScalarField("linear", mesh; init_value=0.0)
for (i, cell) in enumerate(mesh.cells)
    x, y = cell.center[1], cell.center[2]
    field.data[i] = 2.0 * x + 3.0 * y + 1.0
    println("   Cell $i: center = [$x, $y], field = $(field.data[i])")
end

println("\n🔍 Manual Least Squares Construction for Cell 1:")

# Get first cell info
cell_idx = 1
cell = mesh.cells[cell_idx]
cell_center = cell.center

println("   Cell center: $cell_center")
println("   Cell faces: $(cell.faces)")

# Find neighbors manually
neighbors = Int[]
distances = []
weights = []

println("\n🔍 Finding neighbors:")
for face_idx in cell.faces
    face = mesh.faces[face_idx]
    println("   Face $face_idx: owner=$(face.owner), neighbor=$(face.neighbor), boundary=$(face.boundary)")
    
    if face.owner == cell_idx && face.neighbor > 0
        neighbor_idx = face.neighbor
        neighbor_center = mesh.cells[neighbor_idx].center
        dr = neighbor_center - cell_center
        distance = norm(dr)
        
        push!(neighbors, neighbor_idx)
        push!(distances, dr)
        push!(weights, 1.0 / distance)
        
        println("      → Internal neighbor $neighbor_idx at $neighbor_center")
        println("        Distance vector: $dr, distance: $distance")
        
    elseif face.neighbor == cell_idx && face.owner > 0
        neighbor_idx = face.owner
        neighbor_center = mesh.cells[neighbor_idx].center
        dr = neighbor_center - cell_center
        distance = norm(dr)
        
        push!(neighbors, neighbor_idx)
        push!(distances, dr) 
        push!(weights, 1.0 / distance)
        
        println("      → Internal neighbor $neighbor_idx at $neighbor_center")
        println("        Distance vector: $dr, distance: $distance")
        
    elseif face.boundary
        # Use face center as virtual neighbor
        dr = face.center - cell_center
        distance = norm(dr)
        
        push!(neighbors, -face_idx)
        push!(distances, dr)
        push!(weights, 0.5 / distance)
        
        println("      → Boundary face $face_idx at $(face.center)")
        println("        Distance vector: $dr, distance: $distance")
    end
end

println("\n📊 Least Squares Matrix Construction:")
println("   Number of neighbors: $(length(neighbors))")
println("   Neighbors: $neighbors")

# Build the least squares matrix manually
N = 2  # 2D
num_neighbors = length(distances)

# Step 1: Build the A matrix
A = zeros(Float64, num_neighbors, N)
for (i, dr) in enumerate(distances)
    weight_sqrt = sqrt(weights[i])
    A[i, 1] = weight_sqrt * dr[1]  # dx component
    A[i, 2] = weight_sqrt * dr[2]  # dy component
    println("   Row $i: weight_sqrt = $weight_sqrt, dr = $dr")
    println("           A[$i, :] = [$(A[i, 1]), $(A[i, 2])]")
end

println("\n   A matrix ($(size(A))):")
display(A)

# Step 2: Compute (A^T A)^{-1} A^T
AtA = A' * A
println("\n   A^T A:")
display(AtA)

# Add regularization
for i in 1:N
    AtA[i, i] += 1e-12
end

ls_matrix = inv(AtA) * A'
println("\n   Least squares matrix (A^T A)^{-1} A^T ($(size(ls_matrix))):")
display(ls_matrix)

# Step 3: Build right-hand side vector
println("\n🔍 Building right-hand side vector:")
b = zeros(Float64, num_neighbors)
cell_value = field.data[cell_idx]
println("   Cell value: $cell_value")

for (i, neighbor_idx) in enumerate(neighbors)
    if neighbor_idx > 0
        neighbor_value = field.data[neighbor_idx]
        weight_sqrt = sqrt(weights[i])
        b[i] = weight_sqrt * (neighbor_value - cell_value)
        println("   Neighbor $neighbor_idx: value = $neighbor_value, diff = $(neighbor_value - cell_value)")
        println("                         weighted = $(b[i])")
    else
        # Boundary - for now use zero (incorrect for linear field)
        b[i] = 0.0
        println("   Boundary face: using 0.0 (should be improved)")
    end
end

println("\n   Right-hand side vector b:")
display(b)

# Step 4: Solve for gradient
grad_vec = ls_matrix * b
println("\n📊 Results:")
println("   Computed gradient: $grad_vec")
println("   Expected gradient: [2.0, 3.0]")
println("   Error: $(norm(grad_vec - [2.0, 3.0]))")

# Compare with automatic implementation
println("\n🔍 Comparing with automatic implementation:")
ls_grad = LeastSquaresGradient(mesh)
auto_grad = calculate_gradient(ls_grad, field)

println("   Automatic gradient for cell 1: $(auto_grad.data[1])")
println("   Manual gradient for cell 1: $grad_vec")

println("\n🎯 Debug Complete!")