#!/usr/bin/env julia
# Operator Accuracy Tests - Gradient and Divergence Validation

push!(LOAD_PATH, joinpath(@__DIR__, "..", "..", "src"))
using CFD
using Test
using LinearAlgebra
using StaticArrays
using Printf
using CFD.CFDCore: ScalarField, VectorField, Face, Cell, Node, UnstructuredMesh, DirichletBC, NeumannBC
import CFD.Numerics.fvc

println("📐 Operator Accuracy Tests - Gradient and Divergence Validation")
println("=" ^ 80)

"""
    create_2d_cartesian_mesh(nx::Int, ny::Int; Lx::Float64=1.0, Ly::Float64=1.0)

Create a uniform 2D cartesian mesh.
"""
function create_2d_cartesian_mesh(nx::Int, ny::Int; Lx::Float64=1.0, Ly::Float64=1.0)
    dx = Lx / nx
    dy = Ly / ny
    
    # Create nodes
    nodes = Node{Float64,3}[]
    node_id = 1
    for j in 0:ny
        for i in 0:nx
            x = i * dx
            y = j * dy
            push!(nodes, Node(node_id, SVector(x, y, 0.0), false))
            node_id += 1
        end
    end
    
    # Create cells and faces
    cells = Cell{Float64,3}[]
    faces = Face{Float64,3}[]
    boundaries = Dict{String, Vector{Int}}()
    boundaries["left"] = Int[]
    boundaries["right"] = Int[]
    boundaries["bottom"] = Int[]
    boundaries["top"] = Int[]
    
    face_id = 1
    cell_id = 1
    
    # Create cells
    for j in 1:ny
        for i in 1:nx
            cell_center = SVector((i-0.5)*dx, (j-0.5)*dy, 0.0)
            cell_volume = dx * dy
            
            # Node indices for this cell (counter-clockwise from SW)
            n1 = (j-1)*(nx+1) + i      # SW
            n2 = (j-1)*(nx+1) + i+1    # SE  
            n3 = j*(nx+1) + i+1        # NE
            n4 = j*(nx+1) + i          # NW
            cell_nodes = [n1, n2, n3, n4]
            
            # Cell faces will be added as we create them
            cell_faces = Int[]
            
            push!(cells, Cell(cell_id, cell_nodes, cell_faces, cell_center, cell_volume))
            cell_id += 1
        end
    end
    
    # Create internal faces (horizontal)
    for j in 1:ny
        for i in 1:(nx-1)
            owner_id = (j-1)*nx + i
            neighbor_id = (j-1)*nx + i + 1
            
            face_center = SVector(i*dx, (j-0.5)*dy, 0.0)
            face_normal = SVector(1.0, 0.0, 0.0)
            face_area = dy
            
            n2 = (j-1)*(nx+1) + i+1    # SE of owner
            n3 = j*(nx+1) + i+1        # NE of owner
            
            push!(faces, Face(face_id, [n2, n3], face_center, face_area, face_normal, owner_id, neighbor_id, false))
            
            # Add face to both cells
            push!(cells[owner_id].faces, face_id)
            push!(cells[neighbor_id].faces, face_id)
            
            face_id += 1
        end
    end
    
    # Create internal faces (vertical)
    for j in 1:(ny-1)
        for i in 1:nx
            owner_id = (j-1)*nx + i
            neighbor_id = j*nx + i
            
            face_center = SVector((i-0.5)*dx, j*dy, 0.0)
            face_normal = SVector(0.0, 1.0, 0.0)
            face_area = dx
            
            n3 = j*(nx+1) + i+1        # NE of owner
            n4 = j*(nx+1) + i          # NW of owner
            
            push!(faces, Face(face_id, [n3, n4], face_center, face_area, face_normal, owner_id, neighbor_id, false))
            
            # Add face to both cells
            push!(cells[owner_id].faces, face_id)
            push!(cells[neighbor_id].faces, face_id)
            
            face_id += 1
        end
    end
    
    # Create boundary faces
    # Bottom boundary
    for i in 1:nx
        owner_id = i
        face_center = SVector((i-0.5)*dx, 0.0, 0.0)
        face_normal = SVector(0.0, -1.0, 0.0)
        face_area = dx
        
        n1 = i      # SW
        n2 = i+1    # SE
        
        push!(faces, Face(face_id, [n1, n2], face_center, face_area, face_normal, owner_id, -1, true))
        push!(boundaries["bottom"], face_id)
        push!(cells[owner_id].faces, face_id)
        face_id += 1
    end
    
    # Top boundary
    for i in 1:nx
        owner_id = (ny-1)*nx + i
        face_center = SVector((i-0.5)*dx, Ly, 0.0)
        face_normal = SVector(0.0, 1.0, 0.0)
        face_area = dx
        
        n3 = ny*(nx+1) + i+1    # NE
        n4 = ny*(nx+1) + i      # NW
        
        push!(faces, Face(face_id, [n3, n4], face_center, face_area, face_normal, owner_id, -1, true))
        push!(boundaries["top"], face_id)
        push!(cells[owner_id].faces, face_id)
        face_id += 1
    end
    
    # Left boundary
    for j in 1:ny
        owner_id = (j-1)*nx + 1
        face_center = SVector(0.0, (j-0.5)*dy, 0.0)
        face_normal = SVector(-1.0, 0.0, 0.0)
        face_area = dy
        
        n4 = j*(nx+1) + 1      # NW
        n1 = (j-1)*(nx+1) + 1  # SW
        
        push!(faces, Face(face_id, [n4, n1], face_center, face_area, face_normal, owner_id, -1, true))
        push!(boundaries["left"], face_id)
        push!(cells[owner_id].faces, face_id)
        face_id += 1
    end
    
    # Right boundary
    for j in 1:ny
        owner_id = (j-1)*nx + nx
        face_center = SVector(Lx, (j-0.5)*dy, 0.0)
        face_normal = SVector(1.0, 0.0, 0.0)
        face_area = dy
        
        n2 = (j-1)*(nx+1) + nx+1  # SE
        n3 = j*(nx+1) + nx+1      # NE
        
        push!(faces, Face(face_id, [n2, n3], face_center, face_area, face_normal, owner_id, -1, true))
        push!(boundaries["right"], face_id)
        push!(cells[owner_id].faces, face_id)
        face_id += 1
    end
    
    # Create connectivity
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
    
    # Bounding box
    bbox = (SVector(0.0, 0.0, 0.0), SVector(Lx, Ly, 0.0))
    
    return UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)
end

"""
Test 1: Gradient Operator Accuracy
Test function: φ(x,y) = x² + 2y²
Analytical gradient: ∇φ = (2x, 4y)
"""
@testset "Gradient Operator Accuracy" begin
    println("\n📈 Test 1: Gradient Operator Accuracy")
    println("-" ^ 50)
    
    mesh_sizes = [5, 10, 20]
    errors = Float64[]
    
    for n in mesh_sizes
        mesh = create_2d_cartesian_mesh(n, n)
        
        # Create field φ = x² + 2y²
        phi_data = [cell.center[1]^2 + 2*cell.center[2]^2 for cell in mesh.cells]
        
        bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
            "left" => NeumannBC((x,y,z,t) -> 0.0),
            "right" => NeumannBC((x,y,z,t) -> 0.0),
            "bottom" => NeumannBC((x,y,z,t) -> 0.0),
            "top" => NeumannBC((x,y,z,t) -> 0.0)
        )
        
        phi_field = ScalarField(:phi, mesh, phi_data, bc_dict, nothing, nothing)
        
        # Calculate FVC gradient
        grad_phi = fvc.grad(phi_field)
        
        # Compare with analytical gradient
        max_error = 0.0
        for (i, cell) in enumerate(mesh.cells)
            x, y = cell.center[1], cell.center[2]
            analytical_grad = SVector(2*x, 4*y, 0.0)
            numerical_grad = grad_phi.data[i]
            
            error = norm(numerical_grad - analytical_grad) / (norm(analytical_grad) + 1e-12)
            max_error = max(max_error, error)
        end
        
        push!(errors, max_error)
        @printf("  n=%d: Max gradient error = %.6f\n", n, max_error)
    end
    
    # Check that error decreases with refinement
    if length(errors) >= 2
        @test errors[end] < errors[1]
        println("  ✓ Gradient error decreases with mesh refinement")
    end
    
    @test all(errors .< 0.5)  # Should be reasonably accurate
end

"""
Test 2: Divergence Operator Accuracy
"""
@testset "Divergence Operator Accuracy" begin
    println("\n📉 Test 2: Divergence Operator Accuracy")
    println("-" ^ 50)
    
    mesh_sizes = [5, 10, 20]
    
    for n in mesh_sizes
        mesh = create_2d_cartesian_mesh(n, n)
        
        # Test 1: Divergence-free field U = (y, -x, 0)
        # Analytical: ∇·U = ∂y/∂x + ∂(-x)/∂y = 0 + 0 = 0
        U_data = [SVector(cell.center[2], -cell.center[1], 0.0) for cell in mesh.cells]
        
        bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}()
        U_field = VectorField(:U, mesh, U_data, bc_dict, nothing, nothing)
        
        # Calculate divergence
        div_U = fvc.div(U_field)
        
        max_div = maximum(abs.(div_U.data))
        @printf("  n=%d: Divergence-free field max(|∇·U|) = %.8f\n", n, max_div)
        
        # Should be numerically zero (within discretization error)
        @test max_div < 0.1
        
        # Test 2: Linear field U = (x, y, 0)
        # Analytical: ∇·U = ∂x/∂x + ∂y/∂y = 1 + 1 = 2
        U_linear_data = [SVector(cell.center[1], cell.center[2], 0.0) for cell in mesh.cells]
        U_linear = VectorField(:U_linear, mesh, U_linear_data, bc_dict, nothing, nothing)
        
        div_U_linear = fvc.div(U_linear)
        max_error = maximum(abs.(div_U_linear.data .- 2.0))
        @printf("  n=%d: Linear field max(|∇·U - 2|) = %.6f\n", n, max_error)
        
        # Should converge to 2
        @test max_error < 1.0
    end
    
    println("  ✓ Divergence operator working correctly")
end

println("\n✅ Operator Accuracy Tests Completed")
