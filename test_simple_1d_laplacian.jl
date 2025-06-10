#!/usr/bin/env julia

"""
Test 1D Laplacian operator on a very simple 1D mesh to isolate issues
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using Printf

function test_1d_laplacian_simple()
    println("="^60)
    println("SIMPLE 1D LAPLACIAN TEST")
    println("="^60)
    
    # Create a simple 1D mesh with 4 cells
    # Domain: [0, 1], dx = 0.25
    # Test function: u(x) = x², so ∇²u = 2, -∇²u = -2
    
    n = 4
    L = 1.0
    dx = L / n
    
    # Create nodes
    nodes = CFD.CFDCore.Node{Float64,1}[]
    for i in 0:n
        x = i * dx
        push!(nodes, CFD.CFDCore.Node(i+1, SVector(x), false))
    end
    println("Nodes:")
    for (i, node) in enumerate(nodes)
        println("  Node $i: x = $(node.coords[1])")
    end
    
    # Create cells
    cells = CFD.CFDCore.Cell{Float64,1}[]
    for i in 1:n
        cell_center = SVector((i-0.5)*dx)
        cell_volume = dx
        push!(cells, CFD.CFDCore.Cell(i, Int[], Int[], cell_center, cell_volume))
    end
    println("\nCells:")
    for (i, cell) in enumerate(cells)
        println("  Cell $i: center = $(cell.center[1]), volume = $(cell.volume)")
    end
    
    # Create faces
    faces = CFD.CFDCore.Face{Float64,1}[]
    boundaries = Dict{String,Vector{Int}}()
    boundaries["left"] = Int[]
    boundaries["right"] = Int[]
    face_id = 0
    
    # Internal faces
    println("\nInternal faces:")
    for i in 1:(n-1)
        face_id += 1
        face_center = SVector(i*dx)
        face_area = 1.0
        face_normal = SVector(1.0)
        owner = i
        neighbor = i + 1
        
        push!(faces, CFD.CFDCore.Face(
            face_id, Int[], face_center, face_area, face_normal,
            owner, neighbor, false
        ))
        push!(cells[owner].faces, face_id)
        push!(cells[neighbor].faces, face_id)
        
        println("  Face $face_id: x = $(face_center[1]), owner = $owner, neighbor = $neighbor")
    end
    
    # Boundary faces
    println("\nBoundary faces:")
    
    # Left boundary
    face_id += 1
    push!(faces, CFD.CFDCore.Face(
        face_id, Int[], SVector(0.0), 1.0, SVector(-1.0),
        1, -1, true
    ))
    push!(cells[1].faces, face_id)
    push!(boundaries["left"], face_id)
    println("  Face $face_id: x = 0.0 (left boundary)")
    
    # Right boundary
    face_id += 1
    push!(faces, CFD.CFDCore.Face(
        face_id, Int[], SVector(L), 1.0, SVector(1.0),
        n, -1, true
    ))
    push!(cells[n].faces, face_id)
    push!(boundaries["right"], face_id)
    println("  Face $face_id: x = $(L) (right boundary)")
    
    # Create mesh
    cell_to_cell = [Int[] for _ in cells]
    face_to_cell = [(f.owner, f.boundary ? -1 : f.neighbor) for f in faces]
    bbox = (SVector(0.0), SVector(L))
    
    mesh = CFD.CFDCore.UnstructuredMesh(
        nodes, faces, cells, boundaries,
        cell_to_cell, face_to_cell, bbox
    )
    
    # Test function u(x) = x²
    println("\n" * "="^60)
    println("TESTING u(x) = x²")
    println("="^60)
    
    u_data = [cell.center[1]^2 for cell in mesh.cells]
    u_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    u_bc["left"] = CFD.CFDCore.DirichletBC((x,args...) -> x^2)
    u_bc["right"] = CFD.CFDCore.DirichletBC((x,args...) -> x^2)
    
    u = CFD.CFDCore.ScalarField(:u, mesh, u_data, u_bc, nothing, nothing)
    
    println("Field values:")
    for i in 1:n
        x = mesh.cells[i].center[1]
        println("  Cell $i: x = $(@sprintf("%.3f", x)), u = $(@sprintf("%.6f", u_data[i]))")
    end
    
    # Apply Laplacian
    fvm_result = CFD.Numerics.fvm.laplacian(1.0, u)
    result = fvm_result.A * u_data + fvm_result.b
    
    println("\nLaplacian matrix A:")
    display(Matrix(fvm_result.A))
    println("\nSource vector b:")
    println(fvm_result.b)
    println("\nResult (A*u + b):")
    println(result)
    
    # Expected result: for u(x) = x², ∇²u = 2, so -∇²u = -2
    expected = -2.0 * ones(n)
    
    println("\nComparison:")
    println("  Cell | x     | u     | -∇²u   | Expected | Error")
    println("  " * "-"^50)
    total_error = 0.0
    for i in 1:n
        x = mesh.cells[i].center[1]
        error = abs(result[i] - expected[i])
        total_error += error^2
        println("  $(@sprintf("%2d", i))   | $(@sprintf("%.3f", x)) | $(@sprintf("%.3f", u_data[i])) | $(@sprintf("%6.3f", result[i])) | $(@sprintf("%8.3f", expected[i])) | $(@sprintf("%.3f", error))")
    end
    
    rms_error = sqrt(total_error / n)
    println("\nRMS error: $(@sprintf("%.3f", rms_error))")
    
    # Manual finite difference check
    println("\n" * "="^60)
    println("MANUAL FINITE DIFFERENCE CHECK")
    println("="^60)
    
    println("For u(x) = x², the second derivative is:")
    println("  d²u/dx² = 2")
    println("  So -∇²u = -2 everywhere")
    println("")
    
    # Check finite difference approximation
    println("Finite difference check for interior cells:")
    for i in 2:(n-1)  # Interior cells only
        x = mesh.cells[i].center[1]
        u_left = mesh.cells[i-1].center[1]^2
        u_center = mesh.cells[i].center[1]^2
        u_right = mesh.cells[i+1].center[1]^2
        
        fd_laplacian = (u_right - 2*u_center + u_left) / dx^2
        
        println("  Cell $i: x=$(@sprintf("%.3f", x))")
        println("    FD: ($(u_right) - 2*$(u_center) + $(u_left)) / $(dx^2) = $fd_laplacian")
        println("    Expected: 2.0, Error: $(abs(fd_laplacian - 2.0))")
    end
    
    return result, expected, rms_error
end

# Run the test
if abspath(PROGRAM_FILE) == @__FILE__
    result, expected, error = test_1d_laplacian_simple()
    
    println("\n" * "="^60)
    if error < 0.1
        println("✅ 1D Laplacian test PASSED!")
    else
        println("❌ 1D Laplacian test FAILED!")
        println("This indicates a fundamental issue with the Laplacian implementation.")
    end
    println("="^60)
end