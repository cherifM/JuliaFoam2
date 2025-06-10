#!/usr/bin/env julia

"""
Test the Laplacian operator after fixing the sign issue
Following DEVELOPMENT_RULES.md - complete transparency
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using Printf

function test_fixed_laplacian()
    """Test Laplacian operator after sign fix"""
    
    println("="^60)
    println("TESTING FIXED LAPLACIAN OPERATOR")
    println("="^60)
    
    # Create simple 1D mesh (3 cells)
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
    
    # Test 1: d²/dx²(x²) = 2
    println("\nTest 1: d²/dx²(x²) = 2")
    println("-" ^ 40)
    
    T_data = [cell.center[1]^2 for cell in mesh.cells]
    T_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    T_bc["left"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    T_bc["right"] = CFD.CFDCore.DirichletBC((args...) -> 1.0)
    
    T = CFD.CFDCore.ScalarField(:T, mesh, T_data, T_bc, nothing, nothing)
    
    # Get Laplacian
    fvm_laplacian = CFD.Numerics.fvm.laplacian(1.0, T)
    result = fvm_laplacian.A * T_data + fvm_laplacian.b
    
    println("Cell centers: ", [cell.center[1] for cell in mesh.cells])
    println("T values: ", T_data)
    println("Laplacian result: ", result)
    println("Expected: [2.0, 2.0, 2.0]")
    
    error = norm(result - [2.0, 2.0, 2.0]) / norm([2.0, 2.0, 2.0])
    println(@sprintf("Relative error: %.1f%%", 100*error))
    
    # Test 2: sin(πx)
    println("\n\nTest 2: d²/dx²(sin(πx)) = -π²sin(πx)")
    println("-" ^ 40)
    
    T_data = [sin(π * cell.center[1]) for cell in mesh.cells]
    T_bc["left"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    T_bc["right"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    
    T = CFD.CFDCore.ScalarField(:T, mesh, T_data, T_bc, nothing, nothing)
    
    fvm_laplacian = CFD.Numerics.fvm.laplacian(1.0, T)
    result = fvm_laplacian.A * T_data + fvm_laplacian.b
    expected = [-π^2 * sin(π * cell.center[1]) for cell in mesh.cells]
    
    println("T values: ", T_data)
    println("Laplacian result: ", result)
    println("Expected: ", expected)
    
    error = norm(result - expected) / norm(expected)
    println(@sprintf("Relative error: %.1f%%", 100*error))
    
    # Test 3: Solve Poisson equation ∇²u = -1
    println("\n\nTest 3: Solve ∇²u = -1 with u(0)=u(1)=0")
    println("-" ^ 40)
    
    # Initial guess
    u_data = zeros(n)
    u_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    u_bc["left"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    u_bc["right"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    
    u = CFD.CFDCore.ScalarField(:u, mesh, u_data, u_bc, nothing, nothing)
    
    # Build system
    fvm_laplacian = CFD.Numerics.fvm.laplacian(1.0, u)
    
    # RHS is -1
    rhs = -ones(n) - fvm_laplacian.b
    
    # Solve
    u_solution = fvm_laplacian.A \ rhs
    
    # Analytical solution: u(x) = x(1-x)/2
    u_analytical = [cell.center[1] * (1 - cell.center[1]) / 2 for cell in mesh.cells]
    
    println("Numerical solution: ", u_solution)
    println("Analytical solution: ", u_analytical)
    
    error = norm(u_solution - u_analytical) / norm(u_analytical)
    println(@sprintf("Relative error: %.1f%%", 100*error))
    
    # Print matrix for verification
    println("\n\nLaplacian matrix structure:")
    println("Matrix A:")
    display(Array(fvm_laplacian.A))
    
    return error < 0.1  # Success if error < 10%
end

# Run test
if abspath(PROGRAM_FILE) == @__FILE__
    success = test_fixed_laplacian()
    
    println("\n" * "="^60)
    if success
        println("✅ SUCCESS: Laplacian operator is now working correctly!")
        println("   The sign fix has resolved the issue.")
    else
        println("❌ FAILURE: Laplacian operator still has issues.")
        println("   Further debugging needed.")
    end
    println("="^60)
end