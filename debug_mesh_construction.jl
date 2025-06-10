#!/usr/bin/env julia

"""
Debug mesh construction and face normal calculations
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using Printf

function debug_simple_2x2_mesh()
    println("="^60)
    println("DEBUGGING 2x2 MESH CONSTRUCTION")
    println("="^60)
    
    # Create a very simple 2x2 orthogonal mesh
    dx = 0.5
    dy = 0.5
    
    # Create nodes (3x3 grid of nodes for 2x2 cells)
    nodes = CFD.CFDCore.Node{Float64,2}[]
    node_id = 0
    for j in 0:2, i in 0:2
        node_id += 1
        x, y = i*dx, j*dy
        push!(nodes, CFD.CFDCore.Node(node_id, SVector(x, y), false))
        println("Node $node_id: ($x, $y)")
    end
    
    # Create cells (4 cells in 2x2 grid)
    cells = CFD.CFDCore.Cell{Float64,2}[]
    println("\nCells:")
    for j in 1:2, i in 1:2
        cell_id = (j-1)*2 + i
        cell_center = SVector((i-0.5)*dx, (j-0.5)*dy)
        cell_volume = dx * dy
        push!(cells, CFD.CFDCore.Cell(cell_id, Int[], Int[], cell_center, cell_volume))
        println("Cell $cell_id: center = $(cell_center), volume = $cell_volume")
    end
    
    # Create faces - VERY CAREFULLY
    faces = CFD.CFDCore.Face{Float64,2}[]
    boundaries = Dict{String,Vector{Int}}("walls" => Int[])
    face_id = 0
    
    println("\nInternal faces:")
    
    # Horizontal internal face (between cells 1↔3 and 2↔4)
    face_id += 1
    face_center = SVector(0.25, 0.5)  # Between y=0.25 and y=0.75
    owner = 1     # Bottom cell
    neighbor = 3  # Top cell
    face_normal = SVector(0.0, 1.0)  # Points upward (from owner to neighbor)
    face_area = dx
    
    push!(faces, CFD.CFDCore.Face(
        face_id, Int[], face_center, face_area, face_normal,
        owner, neighbor, false
    ))
    push!(cells[owner].faces, face_id)
    push!(cells[neighbor].faces, face_id)
    println("Face $face_id: center=$face_center, normal=$face_normal, area=$face_area, owner=$owner, neighbor=$neighbor")
    
    # Second horizontal internal face (between cells 2↔4)
    face_id += 1
    face_center = SVector(0.75, 0.5)  # Between y=0.25 and y=0.75
    owner = 2     # Bottom cell  
    neighbor = 4  # Top cell
    face_normal = SVector(0.0, 1.0)  # Points upward
    face_area = dx
    
    push!(faces, CFD.CFDCore.Face(
        face_id, Int[], face_center, face_area, face_normal,
        owner, neighbor, false
    ))
    push!(cells[owner].faces, face_id)
    push!(cells[neighbor].faces, face_id)
    println("Face $face_id: center=$face_center, normal=$face_normal, area=$face_area, owner=$owner, neighbor=$neighbor")
    
    # Vertical internal face (between cells 1↔2)
    face_id += 1
    face_center = SVector(0.5, 0.25)  # Between x=0.25 and x=0.75
    owner = 1     # Left cell
    neighbor = 2  # Right cell
    face_normal = SVector(1.0, 0.0)  # Points rightward
    face_area = dy
    
    push!(faces, CFD.CFDCore.Face(
        face_id, Int[], face_center, face_area, face_normal,
        owner, neighbor, false
    ))
    push!(cells[owner].faces, face_id)
    push!(cells[neighbor].faces, face_id)
    println("Face $face_id: center=$face_center, normal=$face_normal, area=$face_area, owner=$owner, neighbor=$neighbor")
    
    # Second vertical internal face (between cells 3↔4)
    face_id += 1
    face_center = SVector(0.5, 0.75)  # Between x=0.25 and x=0.75  
    owner = 3     # Left cell
    neighbor = 4  # Right cell
    face_normal = SVector(1.0, 0.0)  # Points rightward
    face_area = dy
    
    push!(faces, CFD.CFDCore.Face(
        face_id, Int[], face_center, face_area, face_normal,
        owner, neighbor, false
    ))
    push!(cells[owner].faces, face_id)
    push!(cells[neighbor].faces, face_id)
    println("Face $face_id: center=$face_center, normal=$face_normal, area=$face_area, owner=$owner, neighbor=$neighbor")
    
    println("\nBoundary faces:")
    
    # Bottom boundary faces
    for i in 1:2
        face_id += 1
        face_center = SVector((i-0.5)*dx, 0.0)
        owner = i
        face_normal = SVector(0.0, -1.0)  # Points outward (downward)
        face_area = dx
        
        push!(faces, CFD.CFDCore.Face(
            face_id, Int[], face_center, face_area, face_normal,
            owner, -1, true
        ))
        push!(cells[owner].faces, face_id)
        push!(boundaries["walls"], face_id)
        println("Face $face_id: center=$face_center, normal=$face_normal, area=$face_area, owner=$owner (bottom boundary)")
    end
    
    # Top boundary faces
    for i in 1:2
        face_id += 1
        face_center = SVector((i-0.5)*dx, 1.0)
        owner = 2 + i
        face_normal = SVector(0.0, 1.0)  # Points outward (upward)
        face_area = dx
        
        push!(faces, CFD.CFDCore.Face(
            face_id, Int[], face_center, face_area, face_normal,
            owner, -1, true
        ))
        push!(cells[owner].faces, face_id)
        push!(boundaries["walls"], face_id)
        println("Face $face_id: center=$face_center, normal=$face_normal, area=$face_area, owner=$owner (top boundary)")
    end
    
    # Left boundary faces
    for j in 1:2
        face_id += 1
        face_center = SVector(0.0, (j-0.5)*dy)
        owner = (j-1)*2 + 1
        face_normal = SVector(-1.0, 0.0)  # Points outward (leftward)
        face_area = dy
        
        push!(faces, CFD.CFDCore.Face(
            face_id, Int[], face_center, face_area, face_normal,
            owner, -1, true
        ))
        push!(cells[owner].faces, face_id)
        push!(boundaries["walls"], face_id)
        println("Face $face_id: center=$face_center, normal=$face_normal, area=$face_area, owner=$owner (left boundary)")
    end
    
    # Right boundary faces
    for j in 1:2
        face_id += 1
        face_center = SVector(1.0, (j-0.5)*dy)
        owner = (j-1)*2 + 2
        face_normal = SVector(1.0, 0.0)  # Points outward (rightward)
        face_area = dy
        
        push!(faces, CFD.CFDCore.Face(
            face_id, Int[], face_center, face_area, face_normal,
            owner, -1, true
        ))
        push!(cells[owner].faces, face_id)
        push!(boundaries["walls"], face_id)
        println("Face $face_id: center=$face_center, normal=$face_normal, area=$face_area, owner=$owner (right boundary)")
    end
    
    # Create mesh
    cell_to_cell = [Int[] for _ in cells]
    face_to_cell = [(f.owner, f.boundary ? -1 : f.neighbor) for f in faces]
    bbox = (SVector(0.0, 0.0), SVector(1.0, 1.0))
    
    mesh = CFD.CFDCore.UnstructuredMesh(
        nodes, faces, cells, boundaries,
        cell_to_cell, face_to_cell, bbox
    )
    
    println("\nMesh summary:")
    println("  Cells: $(length(cells))")
    println("  Internal faces: $(length(faces) - length(boundaries["walls"]))")
    println("  Boundary faces: $(length(boundaries["walls"]))")
    
    # Now test the Laplacian computation with careful debugging
    println("\n" * "="^60)
    println("LAPLACIAN COMPUTATION DEBUG")
    println("="^60)
    
    # Test function u(x,y) = x² + y²
    u_data = [sum(cell.center .^ 2) for cell in mesh.cells]
    u_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    u_bc["walls"] = CFD.CFDCore.DirichletBC((args...) -> sum(args[1:2] .^ 2))
    
    u = CFD.CFDCore.ScalarField(:u, mesh, u_data, u_bc, nothing, nothing)
    
    println("\nField values:")
    for i in 1:length(cells)
        x, y = cells[i].center
        println("Cell $i: center=($x, $y), u = $(u_data[i])")
    end
    
    # Manually compute what the laplacian should give us
    println("\nExpected -∇²u for u(x,y) = x² + y²:")
    println("∇²u = ∂²u/∂x² + ∂²u/∂y² = 2 + 2 = 4")
    println("So -∇²u = -4 everywhere")
    
    # Apply the Laplacian operator
    fvm_result = CFD.Numerics.fvm.laplacian(1.0, u)
    result = fvm_result.A * u_data + fvm_result.b
    
    println("\nLaplacian matrix A:")
    display(Matrix(fvm_result.A))
    println("\nSource vector b:")
    println(fvm_result.b)
    println("\nField values u:")
    println(u_data)
    println("\nA*u + b result:")
    println(result)
    
    println("\nDetailed analysis:")
    for i in 1:length(cells)
        x, y = cells[i].center
        expected = -4.0
        actual = result[i]
        error = abs(actual - expected)
        println("Cell $i: ($(x), $(y)) → -∇²u = $(actual), expected = $(expected), error = $(error)")
    end
    
    return mesh, fvm_result, result
end

# Run the debug
if abspath(PROGRAM_FILE) == @__FILE__
    debug_simple_2x2_mesh()
end