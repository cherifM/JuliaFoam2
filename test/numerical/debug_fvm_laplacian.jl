# Debug FVM Laplacian Implementation
# Detailed analysis of why errors are increasing with mesh refinement

push!(LOAD_PATH, joinpath(@__DIR__, "..", "..", "src"))
using CFD
using Test
using LinearAlgebra
using StaticArrays
using SparseArrays
using CFD.CFDCore: ScalarField, VectorField, Face, Cell, Node, UnstructuredMesh, DirichletBC, NeumannBC
import CFD.Numerics.fvm

println("🔍 Debugging FVM Laplacian Implementation")
println("=" ^ 70)

# Simple 1D mesh for debugging
function create_simple_1d_mesh(n::Int)
    """Create a very simple 1D mesh with n cells"""
    dx = 1.0 / n
    
    # Create nodes (n+1 nodes for n cells)
    nodes = Node{Float64,3}[]
    for i in 0:n
        x = i * dx
        push!(nodes, Node(i+1, SVector(x, 0.0, 0.0), false))
    end
    
    # Create cells
    cells = Cell{Float64,3}[]
    for i in 1:n
        cell_center = SVector((i-0.5)*dx, 0.0, 0.0)
        cell_volume = dx
        cell_nodes = [i, i+1]
        cell_faces = [i, i+1]  # Face indices
        
        push!(cells, Cell(i, cell_nodes, cell_faces, cell_center, cell_volume))
    end
    
    # Create faces
    faces = Face{Float64,3}[]
    
    # Left boundary face
    push!(faces, Face(1, [1], SVector(0.0, 0.0, 0.0), 1.0, SVector(-1.0, 0.0, 0.0), 1, -1, true))
    
    # Internal faces
    for i in 2:n
        face_center = SVector((i-1)*dx, 0.0, 0.0)
        face_normal = SVector(1.0, 0.0, 0.0)
        face_area = 1.0
        owner = i-1
        neighbor = i
        
        push!(faces, Face(i, [i], face_center, face_area, face_normal, owner, neighbor, false))
    end
    
    # Right boundary face
    push!(faces, Face(n+1, [n+1], SVector(1.0, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), n, -1, true))
    
    # Boundaries
    boundaries = Dict{String, Vector{Int}}()
    boundaries["left"] = [1]
    boundaries["right"] = [n+1]
    
    # Connectivity
    cell_to_cell = [Int[] for _ in 1:n]
    face_to_cell = Tuple{Int,Int}[]
    
    for i in 1:n
        if i > 1
            push!(cell_to_cell[i], i-1)
        end
        if i < n
            push!(cell_to_cell[i], i+1)
        end
    end
    
    for face in faces
        if face.boundary
            push!(face_to_cell, (face.owner, -1))
        else
            push!(face_to_cell, (face.owner, face.neighbor))
        end
    end
    
    bbox = (SVector(0.0, 0.0, 0.0), SVector(1.0, 0.0, 0.0))
    
    return UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)
end

# Test on a very simple case
println("\\n📊 Testing 1D Laplacian: φ(x) = x², ∇²φ = 2")
println("-" ^ 50)

for n in [4, 8]
    println("\\nMesh with $n cells:")
    mesh = create_simple_1d_mesh(n)
    dx = 1.0 / n
    
    # Create field φ = x²
    phi_data = [cell.center[1]^2 for cell in mesh.cells]
    
    # Debug: print mesh info
    println("  Cell centers: ", [round(cell.center[1], digits=3) for cell in mesh.cells])
    println("  Field values: ", round.(phi_data, digits=3))
    
    # Boundary conditions: φ(0) = 0, φ(1) = 1 (exact values for φ = x²)
    bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
        "left" => DirichletBC((x,y,z,t) -> 0.0),
        "right" => DirichletBC((x,y,z,t) -> 1.0)
    )
    
    phi_field = ScalarField(:phi, mesh, phi_data, bc_dict, nothing, nothing)
    
    # Apply FVM Laplacian
    laplacian_matrix = fvm.laplacian(1.0, phi_field)
    
    println("  Matrix A:")
    A_dense = Array(laplacian_matrix.A)
    for i in 1:size(A_dense, 1)
        println("    Row $i: ", round.(A_dense[i, :], digits=6))
    end
    
    println("  Source vector b: ", round.(laplacian_matrix.b, digits=6))
    
    # Calculate result
    numerical = -(laplacian_matrix.A * phi_field.data + laplacian_matrix.b)
    analytical = fill(2.0, length(mesh.cells))
    
    println("  Numerical ∇²φ: ", round.(numerical, digits=6))
    println("  Analytical ∇²φ: ", round.(analytical, digits=6))
    println("  Error: ", round.(abs.(numerical - analytical), digits=6))
    
    # Check individual face contributions
    println("\\n  Face analysis:")
    for (face_idx, face) in enumerate(mesh.faces)
        println("    Face $face_idx: center=$(round.(face.center, digits=3)), " *
                "owner=$(face.owner), neighbor=$(face.neighbor), boundary=$(face.boundary)")
        
        if face.boundary
            if face_idx in mesh.boundaries["left"]
                bc = phi_field.boundary_conditions["left"]
                println("      Left BC: φ = $(bc.value(face.center..., 0.0))")
            elseif face_idx in mesh.boundaries["right"]
                bc = phi_field.boundary_conditions["right"]
                println("      Right BC: φ = $(bc.value(face.center..., 0.0))")
            end
        else
            owner_val = phi_field.data[face.owner]
            neighbor_val = phi_field.data[face.neighbor]
            d_PN = norm(mesh.cells[face.neighbor].center - mesh.cells[face.owner].center)
            D_f = face.area / d_PN
            println("      φ_owner = $owner_val, φ_neighbor = $neighbor_val")
            println("      Distance = $d_PN, D_f = $D_f")
        end
    end
end

# Let's manually calculate what the matrix should be for n=4 case
println("\\n🔍 Manual Matrix Construction for n=4")
println("-" ^ 50)

n = 4
dx = 1.0 / n  # = 0.25
println("dx = $dx")

# For interior cells (i=2,3), the FVM discretization should be:
# -1/dx² * φ_{i-1} + 2/dx² * φ_i - 1/dx² * φ_{i+1} = 2

expected_coeff = 1.0 / (dx^2)  # = 16
println("Expected coefficient magnitude: $expected_coeff")

# For cell 1 (with left Dirichlet BC φ=0):
# 2/dx² * φ_1 - 1/dx² * φ_2 = 2 + 1/dx² * 0

# For cell 4 (with right Dirichlet BC φ=1):
# -1/dx² * φ_3 + 2/dx² * φ_4 = 2 + 1/dx² * 1

println("\\nExpected matrix structure:")
A_expected = zeros(4, 4)
A_expected[1, 1] = 2 * expected_coeff
A_expected[1, 2] = -expected_coeff
A_expected[2, 1] = -expected_coeff
A_expected[2, 2] = 2 * expected_coeff
A_expected[2, 3] = -expected_coeff
A_expected[3, 2] = -expected_coeff
A_expected[3, 3] = 2 * expected_coeff
A_expected[3, 4] = -expected_coeff
A_expected[4, 3] = -expected_coeff
A_expected[4, 4] = 2 * expected_coeff

for i in 1:4
    println("Row $i: ", A_expected[i, :])
end

b_expected = [2.0 + expected_coeff * 0.0,  # Cell 1
              2.0,                          # Cell 2
              2.0,                          # Cell 3
              2.0 + expected_coeff * 1.0]   # Cell 4

println("\\nExpected source vector: ", b_expected)

# Now test what our implementation gives
mesh = create_simple_1d_mesh(4)
phi_data = [cell.center[1]^2 for cell in mesh.cells]
bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
    "left" => DirichletBC((x,y,z,t) -> 0.0),
    "right" => DirichletBC((x,y,z,t) -> 1.0)
)
phi_field = ScalarField(:phi, mesh, phi_data, bc_dict, nothing, nothing)
laplacian_matrix = fvm.laplacian(1.0, phi_field)

println("\\nActual matrix from implementation:")
A_actual = Array(laplacian_matrix.A)
for i in 1:4
    println("Row $i: ", round.(A_actual[i, :], digits=6))
end

println("\\nActual source vector: ", round.(laplacian_matrix.b, digits=6))

println("\\nMatrix difference:")
println(round.(A_actual - A_expected, digits=6))

println("\\nSource difference:")
println(round.(laplacian_matrix.b - b_expected, digits=6))