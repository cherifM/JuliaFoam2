# Debug right boundary issue

push!(LOAD_PATH, joinpath(@__DIR__, "src"))
using CFD
using LinearAlgebra
using StaticArrays
using SparseArrays
using CFD.CFDCore: ScalarField, Face, Cell, Node, UnstructuredMesh, DirichletBC, NeumannBC
import CFD.Numerics.fvm

println("🔍 Debug Right Boundary Issue")
println("=" ^ 40)

# Create simple 3-cell mesh
dx = 1/3
nodes = [
    Node(1, SVector(0.0, 0.0, 0.0), false),     # x=0
    Node(2, SVector(dx, 0.0, 0.0), false),      # x=1/3
    Node(3, SVector(2*dx, 0.0, 0.0), false),    # x=2/3
    Node(4, SVector(1.0, 0.0, 0.0), false)      # x=1
]

cells = [
    Cell(1, [1,2], [1,2], SVector(dx/2, 0.0, 0.0), dx),        # Cell 1: center=1/6
    Cell(2, [2,3], [2,3], SVector(3*dx/2, 0.0, 0.0), dx),      # Cell 2: center=1/2
    Cell(3, [3,4], [3,4], SVector(5*dx/2, 0.0, 0.0), dx)       # Cell 3: center=5/6
]

faces = [
    Face(1, [1], SVector(0.0, 0.0, 0.0), 1.0, SVector(-1.0, 0.0, 0.0), 1, -1, true),     # Left boundary
    Face(2, [2], SVector(dx, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 1, 2, false),        # Interface 1-2
    Face(3, [3], SVector(2*dx, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 2, 3, false),      # Interface 2-3
    Face(4, [4], SVector(1.0, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 3, -1, true)        # Right boundary
]

boundaries = Dict{String, Vector{Int}}(
    "left" => [1],
    "right" => [4]
)

cell_to_cell = [[2], [1, 3], [2]]
face_to_cell = [(1, -1), (1, 2), (2, 3), (3, -1)]
bbox = (SVector(0.0, 0.0, 0.0), SVector(1.0, 0.0, 0.0))

mesh = UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)

# Test with φ(x) = x²
phi_data = [cells[i].center[1]^2 for i in 1:3]
println("φ values: ", phi_data)
println("Expected ∇²φ = -2 everywhere")

# Boundary conditions
bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
    "left" => DirichletBC((x,y,z,t) -> 0.0),    # φ(0) = 0
    "right" => DirichletBC((x,y,z,t) -> 1.0)    # φ(1) = 1
)

phi_field = ScalarField(:phi, mesh, phi_data, bc_dict, nothing, nothing)

# Apply Laplacian
println("\\nApplying Laplacian...")
result = fvm.laplacian(1.0, phi_field)

A = Array(result.A)
b = result.b

println("\\nMatrix A:")
for i in 1:3
    println("  Row $i: ", A[i,:])
end
println("\\nSource b: ", b)

# Check each face contribution individually
println("\\nDetailed face analysis:")

for face_idx in 1:length(faces)
    face = faces[face_idx]
    println("\\nFace $face_idx:")
    println("  Center: ", face.center)
    println("  Owner: ", face.owner)
    println("  Neighbor: ", face.neighbor)
    println("  Boundary: ", face.boundary)
    
    if face.boundary
        owner_idx = face.owner
        bc = fvm.get_boundary_condition(phi_field, face_idx)
        
        if bc isa DirichletBC
            # Use current implementation from fvm.jl
            delta = norm(face.center - cells[owner_idx].center)
            delta = max(delta, 1e-12)
            
            flux = 1.0 * 1.0 / delta
            ap = flux  # Current implementation uses positive flux
            boundary_value = bc.value(face.center..., 0.0)
            source_contrib = ap * boundary_value
            
            println("  Delta (geometric distance): ", delta)
            println("  Coefficient ap: ", ap)
            println("  Boundary value: ", boundary_value)
            println("  Source contribution: ", source_contrib)
            println("  After volume normalization: ", source_contrib / dx)
        end
    end
end

# Manual calculation of what result should be
laplacian_numerical = A * phi_data + b
println("\\nResults:")
println("Numerical ∇²φ: ", laplacian_numerical)
println("Expected ∇²φ:  ", [-2.0, -2.0, -2.0])
println("Error: ", laplacian_numerical - [-2.0, -2.0, -2.0])