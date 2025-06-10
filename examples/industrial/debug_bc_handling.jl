#!/usr/bin/env julia

"""
Debug boundary condition handling in the Laplacian operator
Following DEVELOPMENT_RULES.md - complete transparency
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using Printf

function debug_bc_handling()
    """Debug how boundary conditions are applied in the Laplacian"""
    
    println("="^60)
    println("DEBUGGING BOUNDARY CONDITION HANDLING")
    println("="^60)
    
    # Create minimal 1D mesh (3 cells)
    n = 3
    L = 1.0
    dx = L / n
    
    nodes = CFD.CFDCore.Node{Float64,1}[]
    for i in 0:n
        push!(nodes, CFD.CFDCore.Node(i+1, SVector(i*dx), false))
    end
    
    cells = CFD.CFDCore.Cell{Float64,1}[]
    for i in 1:n
        cell_nodes = [i, i+1]
        cell_center = SVector((i-0.5)*dx)
        cell_volume = dx
        push!(cells, CFD.CFDCore.Cell(i, cell_nodes, Int[], cell_center, cell_volume))
    end
    
    faces = CFD.CFDCore.Face{Float64,1}[]
    boundaries = Dict{String,Vector{Int}}()
    boundaries["left"] = Int[]
    boundaries["right"] = Int[]
    
    face_id = 0
    
    # Internal faces
    for i in 1:n-1
        face_id += 1
        push!(faces, CFD.CFDCore.Face(
            face_id, [i+1], SVector(i*dx), 1.0, SVector(1.0), i, i+1, false
        ))
        push!(cells[i].faces, face_id)
        push!(cells[i+1].faces, face_id)
    end
    
    # Boundary faces
    face_id += 1
    push!(faces, CFD.CFDCore.Face(
        face_id, [1], SVector(0.0), 1.0, SVector(-1.0), 1, -1, true
    ))
    push!(cells[1].faces, face_id)
    push!(boundaries["left"], face_id)
    
    face_id += 1
    push!(faces, CFD.CFDCore.Face(
        face_id, [n+1], SVector(L), 1.0, SVector(1.0), n, -1, true
    ))
    push!(cells[n].faces, face_id)
    push!(boundaries["right"], face_id)
    
    cell_to_cell = [Int[] for _ in cells]
    face_to_cell = [(f.owner, f.boundary ? -1 : f.neighbor) for f in faces]
    
    bbox = (SVector(0.0), SVector(L))
    
    mesh = CFD.CFDCore.UnstructuredMesh(
        nodes, faces, cells, boundaries, 
        cell_to_cell, face_to_cell, bbox
    )
    
    # Set up field with specific boundary conditions
    T_data = [cell.center[1]^2 for cell in mesh.cells]
    T_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    T_bc["left"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    T_bc["right"] = CFD.CFDCore.DirichletBC((args...) -> 1.0)
    
    T = CFD.CFDCore.ScalarField(:T, mesh, T_data, T_bc, nothing, nothing)
    
    println("\nMesh details:")
    println("-" ^ 40)
    println("Cell centers: ", [cell.center[1] for cell in mesh.cells])
    println("T values: ", T_data)
    println("Number of faces: ", length(mesh.faces))
    println("Boundary faces: left=$(boundaries["left"]), right=$(boundaries["right"])")
    
    # Get Laplacian and examine components
    fvm_laplacian = CFD.Numerics.fvm.laplacian(1.0, T)
    
    println("\n\nMatrix A:")
    display(Array(fvm_laplacian.A))
    
    println("\n\nSource vector b:")
    println(fvm_laplacian.b)
    
    # Manual calculation for boundary conditions
    println("\n\nManual BC calculation:")
    println("-" ^ 40)
    
    # Left boundary (face 3)
    left_face = faces[3]
    dist_to_left = norm(left_face.center - cells[1].center)
    coeff_left = 1.0 * left_face.area / dist_to_left
    println("Left BC:")
    println("  Face center: ", left_face.center[1])
    println("  Cell center: ", cells[1].center[1])
    println("  Distance: ", dist_to_left)
    println("  Coefficient: ", coeff_left)
    println("  BC value: 0.0")
    println("  Contribution to b[1]: ", coeff_left * 0.0)
    
    # Right boundary (face 4)
    right_face = faces[4]
    dist_to_right = norm(right_face.center - cells[3].center)
    coeff_right = 1.0 * right_face.area / dist_to_right
    println("\nRight BC:")
    println("  Face center: ", right_face.center[1])
    println("  Cell center: ", cells[3].center[1])
    println("  Distance: ", dist_to_right)
    println("  Coefficient: ", coeff_right)
    println("  BC value: 1.0")
    println("  Contribution to b[3]: ", coeff_right * 1.0)
    
    # Test the full operation
    println("\n\nTest operation:")
    println("-" ^ 40)
    result = fvm_laplacian.A * T_data + fvm_laplacian.b
    println("A * T + b = ", result)
    
    # Manual calculation
    println("\nManual calculation:")
    println("Cell 1: 9*$(T_data[1]) - 3*$(T_data[2]) + $(fvm_laplacian.b[1]) = $(9*T_data[1] - 3*T_data[2] + fvm_laplacian.b[1])")
    println("Cell 2: -3*$(T_data[1]) + 6*$(T_data[2]) - 3*$(T_data[3]) + $(fvm_laplacian.b[2]) = $(-3*T_data[1] + 6*T_data[2] - 3*T_data[3] + fvm_laplacian.b[2])")
    println("Cell 3: -3*$(T_data[2]) + 9*$(T_data[3]) + $(fvm_laplacian.b[3]) = $(-3*T_data[2] + 9*T_data[3] + fvm_laplacian.b[3])")
    
    # Test on uniform field
    println("\n\nTest on uniform field T = 1:")
    println("-" ^ 40)
    T_uniform = ones(n)
    result_uniform = fvm_laplacian.A * T_uniform + fvm_laplacian.b
    println("A * [1,1,1] + b = ", result_uniform)
    println("Expected: [0, 0, 0] (no change for uniform field)")
    
    # Test solving Laplace equation
    println("\n\nSolving Laplace equation ∇²T = 0:")
    println("-" ^ 40)
    # For ∇²T = 0 with T(0)=0, T(1)=1, solution is T(x) = x
    solution = fvm_laplacian.A \ (-fvm_laplacian.b)
    analytical = [cell.center[1] for cell in mesh.cells]
    
    println("Numerical solution: ", solution)
    println("Analytical T(x)=x: ", analytical)
    error = norm(solution - analytical) / norm(analytical)
    println(@sprintf("Relative error: %.1f%%", 100*error))
end

# Run debug
if abspath(PROGRAM_FILE) == @__FILE__
    debug_bc_handling()
end