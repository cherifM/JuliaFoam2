#!/usr/bin/env julia

"""
Test the Laplacian operator on a simple orthogonal 2D mesh
to verify it's working correctly before debugging 1D edge cases
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using Printf

function test_orthogonal_2d_laplacian()
    println("="^60)
    println("TESTING 2D ORTHOGONAL LAPLACIAN")
    println("="^60)
    
    # Create a simple 2x2 orthogonal mesh
    dx = 0.5
    dy = 0.5
    
    # Create nodes
    nodes = CFD.CFDCore.Node{Float64,2}[]
    node_id = 0
    for j in 0:2, i in 0:2
        node_id += 1
        push!(nodes, CFD.CFDCore.Node(node_id, SVector(i*dx, j*dy), false))
    end
    
    # Create cells (4 cells in 2x2 grid)
    cells = CFD.CFDCore.Cell{Float64,2}[]
    for j in 1:2, i in 1:2
        cell_id = (j-1)*2 + i
        cell_center = SVector((i-0.5)*dx, (j-0.5)*dy)
        cell_volume = dx * dy
        push!(cells, CFD.CFDCore.Cell(cell_id, Int[], Int[], cell_center, cell_volume))
    end
    
    # Create faces
    faces = CFD.CFDCore.Face{Float64,2}[]
    boundaries = Dict{String,Vector{Int}}("walls" => Int[])
    face_id = 0
    
    # Horizontal internal faces (between cells vertically)
    for j in 1:1, i in 1:2  # Only one row of horizontal internal faces
        face_id += 1
        face_center = SVector((i-0.5)*dx, j*dy)  # At y = 0.5 (between cells)
        owner = (j-1)*2 + i     # Lower cell
        neighbor = j*2 + i      # Upper cell
        
        push!(faces, CFD.CFDCore.Face(
            face_id, Int[], face_center, dx, SVector(0.0, 1.0), 
            owner, neighbor, false
        ))
        push!(cells[owner].faces, face_id)
        push!(cells[neighbor].faces, face_id)
    end
    
    # Vertical internal faces (between cells horizontally)  
    for j in 1:2, i in 1:1  # Only one column of vertical internal faces
        face_id += 1
        face_center = SVector(i*dx, (j-0.5)*dy)  # At x = 0.5 (between cells)
        owner = (j-1)*2 + i     # Left cell
        neighbor = (j-1)*2 + i + 1  # Right cell
        
        push!(faces, CFD.CFDCore.Face(
            face_id, Int[], face_center, dy, SVector(1.0, 0.0),
            owner, neighbor, false
        ))
        push!(cells[owner].faces, face_id)
        push!(cells[neighbor].faces, face_id)
    end
    
    # Boundary faces (simplified - just mark all external faces)
    # Bottom boundary
    for i in 1:2
        face_id += 1
        face_center = SVector((i-0.5)*dx, 0.0)
        owner = i
        push!(faces, CFD.CFDCore.Face(
            face_id, Int[], face_center, dx, SVector(0.0, -1.0),
            owner, -1, true
        ))
        push!(cells[owner].faces, face_id)
        push!(boundaries["walls"], face_id)
    end
    
    # Top boundary  
    for i in 1:2
        face_id += 1
        face_center = SVector((i-0.5)*dx, 1.0)
        owner = 2 + i
        push!(faces, CFD.CFDCore.Face(
            face_id, Int[], face_center, dx, SVector(0.0, 1.0),
            owner, -1, true
        ))
        push!(cells[owner].faces, face_id)
        push!(boundaries["walls"], face_id)
    end
    
    # Left boundary
    for j in 1:2
        face_id += 1
        face_center = SVector(0.0, (j-0.5)*dy)
        owner = (j-1)*2 + 1
        push!(faces, CFD.CFDCore.Face(
            face_id, Int[], face_center, dy, SVector(-1.0, 0.0),
            owner, -1, true
        ))
        push!(cells[owner].faces, face_id)
        push!(boundaries["walls"], face_id)
    end
    
    # Right boundary
    for j in 1:2  
        face_id += 1
        face_center = SVector(1.0, (j-0.5)*dy)
        owner = (j-1)*2 + 2
        push!(faces, CFD.CFDCore.Face(
            face_id, Int[], face_center, dy, SVector(1.0, 0.0),
            owner, -1, true
        ))
        push!(cells[owner].faces, face_id)
        push!(boundaries["walls"], face_id)
    end
    
    # Create mesh
    cell_to_cell = [Int[] for _ in cells]
    face_to_cell = [(f.owner, f.boundary ? -1 : f.neighbor) for f in faces]
    bbox = (SVector(0.0, 0.0), SVector(1.0, 1.0))
    
    mesh = CFD.CFDCore.UnstructuredMesh(
        nodes, faces, cells, boundaries, 
        cell_to_cell, face_to_cell, bbox
    )
    
    println("Mesh created:")
    println("  Cells: $(length(cells))")
    println("  Faces: $(length(faces)) ($(length(faces) - length(boundaries["walls"])) internal)")
    println("  Boundary faces: $(length(boundaries["walls"]))")
    
    # Test the Laplacian on a simple quadratic function
    # For u(x,y) = x² + y², we have ∇²u = 2 + 2 = 4
    println("\nTesting on u(x,y) = x² + y²")
    println("Expected ∇²u = 4 everywhere")
    println("Expected -∇²u = -4 everywhere")
    
    u_data = [sum(cell.center .^ 2) for cell in mesh.cells]
    u_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    u_bc["walls"] = CFD.CFDCore.DirichletBC((args...) -> sum(args[1:2] .^ 2))
    
    u = CFD.CFDCore.ScalarField(:u, mesh, u_data, u_bc, nothing, nothing)
    
    # Apply -∇² operator
    fvm_result = CFD.Numerics.fvm.laplacian(1.0, u)
    result = fvm_result.A * u_data + fvm_result.b
    
    println("\nResults:")
    for i in 1:length(cells)
        x, y = cells[i].center
        expected = -4.0  # -∇²u for u = x² + y²
        println(@sprintf("Cell %d: (%.2f, %.2f) → -∇²u = %+.6f, expected = %+.6f, error = %.2e", 
                        i, x, y, result[i], expected, abs(result[i] - expected)))
    end
    
    error = norm(result .- (-4.0)) / norm(-4.0 * ones(length(cells)))
    println(@sprintf("\nRelative L2 error: %.2e", error))
    
    return error < 0.1
end

# Run test
if abspath(PROGRAM_FILE) == @__FILE__
    success = test_orthogonal_2d_laplacian()
    
    println("\n" * "="^60)
    if success
        println("✅ SUCCESS: 2D orthogonal Laplacian works correctly!")
    else
        println("❌ FAILURE: Issues with 2D orthogonal Laplacian")
    end
    println("="^60)
end