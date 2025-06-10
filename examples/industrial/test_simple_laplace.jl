#!/usr/bin/env julia

"""
Test simple Laplace equation to verify the corrected operator
Following DEVELOPMENT_RULES.md - complete transparency
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using Printf

function test_laplace_equation()
    """Test solving Laplace equation ∇²T = 0 with T(0)=0, T(1)=1"""
    
    println("="^60)
    println("TEST LAPLACE EQUATION ∇²T = 0")
    println("="^60)
    
    # Create 1D mesh
    n = 10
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
    
    # Setup field with linear initial guess
    T_data = [cell.center[1] for cell in mesh.cells]  # Initial guess T = x
    T_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    T_bc["left"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    T_bc["right"] = CFD.CFDCore.DirichletBC((args...) -> 1.0)
    
    T = CFD.CFDCore.ScalarField(:T, mesh, T_data, T_bc, nothing, nothing)
    
    # Build Laplacian system
    fvm_laplacian = CFD.Numerics.fvm.laplacian(1.0, T)
    
    # Solve ∇²T = 0 => A*T = -b
    T_solution = fvm_laplacian.A \ (-fvm_laplacian.b)
    
    # Analytical solution is T(x) = x
    T_analytical = [cell.center[1] for cell in mesh.cells]
    
    # Calculate error
    error = norm(T_solution - T_analytical) / norm(T_analytical)
    
    println("\nNumerical solution vs analytical:")
    println("-" ^ 40)
    println("   x        Numerical    Analytical   Error")
    for i in [1, 3, 5, 7, 10]
        x = mesh.cells[i].center[1]
        println(@sprintf("%.3f      %.6f     %.6f    %.6f", 
                        x, T_solution[i], T_analytical[i], abs(T_solution[i] - T_analytical[i])))
    end
    
    println(@sprintf("\nRelative L2 error: %.2e", error))
    
    # Test 2: Poisson equation
    println("\n\nTest 2: Poisson equation ∇²u = -2")
    println("-" ^ 40)
    
    # Source term
    source = -2.0 * ones(n)
    
    # Solve ∇²u = -2 with u(0)=u(1)=0
    rhs = source - fvm_laplacian.b
    u_solution = fvm_laplacian.A \ rhs
    
    # Analytical solution: u(x) = x(1-x)
    u_analytical = [cell.center[1] * (1 - cell.center[1]) for cell in mesh.cells]
    
    error2 = norm(u_solution - u_analytical) / norm(u_analytical)
    
    println("   x        Numerical    Analytical   Error")
    for i in [1, 3, 5, 7, 10]
        x = mesh.cells[i].center[1]
        println(@sprintf("%.3f      %.6f     %.6f    %.6f", 
                        x, u_solution[i], u_analytical[i], abs(u_solution[i] - u_analytical[i])))
    end
    
    println(@sprintf("\nRelative L2 error: %.2e", error2))
    
    # Test 3: Check matrix properties
    println("\n\nMatrix properties:")
    println("-" ^ 40)
    A = fvm_laplacian.A
    println("Matrix size: ", size(A))
    println("Diagonal dominance: ", all(abs.(diag(A)) .>= sum(abs.(A), dims=2)[:] - abs.(diag(A))))
    println("Symmetry check: ", norm(A - A') < 1e-10)
    eigvals_A = eigvals(Matrix(A))
    println("Min eigenvalue: ", minimum(real.(eigvals_A)))
    println("Max eigenvalue: ", maximum(real.(eigvals_A)))
    println("Condition number: ", maximum(abs.(eigvals_A)) / minimum(abs.(eigvals_A)))
    
    return error < 1e-10 && error2 < 0.01
end

# Run test
if abspath(PROGRAM_FILE) == @__FILE__
    success = test_laplace_equation()
    
    println("\n" * "="^60)
    if success
        println("✅ SUCCESS: Laplacian operator is working correctly!")
        println("   Both Laplace and Poisson equations solved accurately.")
    else
        println("❌ FAILURE: Laplacian operator still has accuracy issues.")
    end
    println("="^60)
end