#!/usr/bin/env julia

# Comprehensive test for FVM/FVC operator sign conventions

push!(LOAD_PATH, joinpath(@__DIR__, "src"))
using CFD
using LinearAlgebra
using StaticArrays
using Statistics
using CFD.CFDCore: ScalarField, VectorField, Face, Cell, Node, UnstructuredMesh, DirichletBC, NeumannBC
import CFD.Numerics.fvm
import CFD.Numerics.fvc

# Create a simple 2D cartesian mesh
function create_2d_mesh(nx=5, ny=5)
    dx = 1.0 / nx
    dy = 1.0 / ny
    
    nodes = Node{Float64,3}[]
    node_id = 1
    for j in 0:ny
        for i in 0:nx
            push!(nodes, Node(node_id, SVector(i*dx, j*dy, 0.0), false))
            node_id += 1
        end
    end
    
    cells = Cell{Float64,3}[]
    faces = Face{Float64,3}[]
    boundaries = Dict("left" => Int[], "right" => Int[], "bottom" => Int[], "top" => Int[])
    
    cell_id = 1
    face_id = 1
    
    # Create cells
    for j in 1:ny
        for i in 1:nx
            n1 = (j-1)*(nx+1) + i
            n2 = n1 + 1
            n3 = j*(nx+1) + i + 1
            n4 = n3 - 1
            
            cell_nodes = [n1, n2, n3, n4]
            cell_center = SVector((i-0.5)*dx, (j-0.5)*dy, 0.0)
            cell_volume = dx * dy
            
            # Create faces (simplified - only essential ones)
            cell_faces = Int[]
            
            # Left face
            if i == 1
                push!(faces, Face(face_id, [n1, n4], SVector(0.0, (j-0.5)*dy, 0.0), dy, 
                                 SVector(-1.0, 0.0, 0.0), cell_id, -1, true))
                push!(boundaries["left"], face_id)
                push!(cell_faces, face_id)
                face_id += 1
            end
            
            # Right face  
            if i == nx
                push!(faces, Face(face_id, [n2, n3], SVector(1.0, (j-0.5)*dy, 0.0), dy,
                                 SVector(1.0, 0.0, 0.0), cell_id, -1, true))
                push!(boundaries["right"], face_id)
                push!(cell_faces, face_id)
                face_id += 1
            else
                # Internal face to right
                push!(faces, Face(face_id, [n2, n3], SVector(i*dx, (j-0.5)*dy, 0.0), dy,
                                 SVector(1.0, 0.0, 0.0), cell_id, cell_id+1, false))
                push!(cell_faces, face_id)
                face_id += 1
            end
            
            # Bottom face
            if j == 1
                push!(faces, Face(face_id, [n1, n2], SVector((i-0.5)*dx, 0.0, 0.0), dx,
                                 SVector(0.0, -1.0, 0.0), cell_id, -1, true))
                push!(boundaries["bottom"], face_id)
                push!(cell_faces, face_id)
                face_id += 1
            end
            
            # Top face
            if j == ny
                push!(faces, Face(face_id, [n4, n3], SVector((i-0.5)*dx, 1.0, 0.0), dx,
                                 SVector(0.0, 1.0, 0.0), cell_id, -1, true))
                push!(boundaries["top"], face_id)
                push!(cell_faces, face_id)
                face_id += 1
            else
                # Internal face to top
                push!(faces, Face(face_id, [n4, n3], SVector((i-0.5)*dx, j*dy, 0.0), dx,
                                 SVector(0.0, 1.0, 0.0), cell_id, cell_id+nx, false))
                push!(cell_faces, face_id)
                face_id += 1
            end
            
            push!(cells, Cell(cell_id, cell_nodes, cell_faces, cell_center, cell_volume))
            cell_id += 1
        end
    end
    
    # Build connectivity
    cell_to_cell = [Int[] for _ in 1:length(cells)]
    face_to_cell = Tuple{Int,Int}[]
    for face in faces
        if face.boundary
            push!(face_to_cell, (face.owner, -1))
        else
            push!(face_to_cell, (face.owner, face.neighbor))
            push!(cell_to_cell[face.owner], face.neighbor)
            push!(cell_to_cell[face.neighbor], face.owner)
        end
    end
    
    bbox = (SVector(0.0, 0.0, 0.0), SVector(1.0, 1.0, 0.0))
    
    return UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)
end

println("Comprehensive FVM/FVC Operator Sign Convention Tests")
println("=" ^ 70)

# Create mesh
mesh = create_2d_mesh(4, 4)

println("\n1. Testing FVM Laplacian Operator")
println("-" ^ 50)

# Test function: φ = x² + y²
# Analytical Laplacian: ∇²φ = 2 + 2 = 4
phi_data = [cell.center[1]^2 + cell.center[2]^2 for cell in mesh.cells]

bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
    "left" => DirichletBC((x,y,z,t) -> y^2),
    "right" => DirichletBC((x,y,z,t) -> 1 + y^2),
    "bottom" => DirichletBC((x,y,z,t) -> x^2),
    "top" => DirichletBC((x,y,z,t) -> x^2 + 1)
)

phi_field = ScalarField(:phi, mesh, phi_data, bc_dict)

# Apply FVM laplacian
lap_matrix = fvm.laplacian(1.0, phi_field)

println("Matrix properties:")
println("  - Diagonal elements sign: ", all(diag(lap_matrix.A) .< 0) ? "negative" : "positive")
println("  - First diagonal element: ", diag(lap_matrix.A)[1])

# Apply to field
result_fvm = lap_matrix.A * phi_data + lap_matrix.b

println("\nFor φ = x² + y², analytical ∇²φ = 4")
println("FVM result (center cells): ", round.(result_fvm[6:7], digits=2))
println("Expected: ±4 depending on sign convention")

# Check sign
if mean(result_fvm[6:7]) > 0
    println("✗ FVM Laplacian has incorrect sign (represents -∇²φ)")
else
    println("✓ FVM Laplacian has correct sign (represents +∇²φ)")
end

println("\n2. Testing FVC Laplacian Operator")
println("-" ^ 50)

# Apply FVC laplacian
lap_fvc = fvc.laplacian(1.0, phi_field)

println("FVC result (center cells): ", round.(lap_fvc.data[6:7], digits=2))
println("Expected: +4 for standard convention")

if mean(lap_fvc.data[6:7]) > 2
    println("✓ FVC Laplacian has correct sign")
else
    println("✗ FVC Laplacian has incorrect sign")
end

println("\n3. Testing FVC Gradient Operator")
println("-" ^ 50)

# Test gradient of φ = x² + y²
# Analytical: ∇φ = (2x, 2y)
grad_phi = fvc.grad(phi_field)

# Check a center cell
center_idx = 6
center_cell = mesh.cells[center_idx]
x, y = center_cell.center[1], center_cell.center[2]
analytical_grad = SVector(2*x, 2*y, 0.0)
numerical_grad = grad_phi.data[center_idx]

println("At cell center (", round(x, digits=2), ", ", round(y, digits=2), "):")
println("  Analytical gradient: ", round.(analytical_grad[1:2], digits=3))
println("  Numerical gradient: ", round.(numerical_grad[1:2], digits=3))
println("  Error: ", round(norm(numerical_grad - analytical_grad), digits=4))

println("\n4. Testing FVC Divergence Operator")
println("-" ^ 50)

# Create vector field U = (x, y, 0)
# Analytical divergence: ∇·U = ∂x/∂x + ∂y/∂y = 1 + 1 = 2
U_data = [SVector(cell.center[1], cell.center[2], 0.0) for cell in mesh.cells]
U_field = VectorField(:U, mesh, U_data, Dict())

div_U = fvc.div(U_field)

println("For U = (x, y, 0), analytical ∇·U = 2")
println("FVC divergence (center cells): ", round.(div_U.data[6:7], digits=2))
println("Expected: +2")

if mean(div_U.data[6:7]) > 1
    println("✓ FVC Divergence has correct sign")
else
    println("✗ FVC Divergence has incorrect sign")
end

println("\n5. Summary of Sign Convention Issues")
println("-" ^ 50)

# Final summary
issues = String[]

if all(diag(lap_matrix.A) .< 0)
    push!(issues, "FVM Laplacian has negative diagonal (should be positive)")
end

if mean(result_fvm[6:7]) > 0
    push!(issues, "FVM Laplacian result has wrong sign")
end

if length(issues) > 0
    println("\n⚠️  Found sign convention issues:")
    for issue in issues
        println("  - ", issue)
    end
else
    println("\n✅ All operators have correct sign conventions")
end