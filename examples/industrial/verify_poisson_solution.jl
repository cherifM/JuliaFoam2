#!/usr/bin/env julia

"""
Verify the correct way to solve Poisson equation
Following DEVELOPMENT_RULES.md - complete transparency
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using Printf

function verify_poisson()
    """Verify correct solution of Poisson equation"""
    
    println("="^60)
    println("VERIFYING POISSON EQUATION SOLUTION")
    println("="^60)
    
    # Create simple 1D mesh (5 cells for clarity)
    n = 5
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
    
    println("\nProblem: Solve ∇²u = -2 with u(0)=0, u(1)=0")
    println("Analytical solution: u(x) = x(1-x)")
    println("\ndx = ", dx)
    
    # Set up field
    u_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    u_bc["left"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    u_bc["right"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    
    u_data = zeros(n)
    u = CFD.CFDCore.ScalarField(:u, mesh, u_data, u_bc, nothing, nothing)
    
    # Get Laplacian matrix
    M = CFD.Numerics.fvm.laplacian(1.0, u)
    
    println("\nMatrix M (represents -∇²):")
    display(Array(M.A))
    
    println("\nRHS from BC (M.b):")
    println(M.b)
    
    # Method 1: Direct (WRONG)
    println("\n\nMethod 1: Solve M*u = -2 (WRONG)")
    println("-" ^ 40)
    source1 = -2.0 * ones(n)
    u1 = M.A \ (source1 + M.b)
    
    println("Solution u1: ", u1)
    u_analytical = [cell.center[1] * (1 - cell.center[1]) for cell in mesh.cells]
    println("Analytical:  ", u_analytical)
    println("Error: ", norm(u1 - u_analytical))
    
    # Method 2: Negate source (CORRECT)
    println("\n\nMethod 2: Solve M*u = 2 (CORRECT)")
    println("-" ^ 40)
    println("Since M represents -∇², and we want ∇²u = -2,")
    println("we need -∇²u = 2, so M*u = 2")
    
    source2 = 2.0 * ones(n)
    u2 = M.A \ (source2 + M.b)
    
    println("Solution u2: ", u2)
    println("Analytical:  ", u_analytical)
    println("Error: ", norm(u2 - u_analytical))
    
    # Verification
    println("\n\nVerification:")
    println("-" ^ 40)
    
    # Check that M*u2 = 2
    residual = M.A * u2 + M.b - source2
    println("M*u2 + b - 2 = ", residual)
    println("Max residual: ", maximum(abs.(residual)))
    
    # Compute numerical ∇²u using finite differences
    println("\nNumerical ∇²u at interior points:")
    for i in 2:n-1
        d2u_dx2 = (u2[i-1] - 2*u2[i] + u2[i+1]) / dx^2
        println("  At x = ", mesh.cells[i].center[1], ": ∇²u = ", d2u_dx2)
    end
    println("Expected: -2.0")
    
    println("\n\nCONCLUSION:")
    println("To solve ∇²φ = f using fvm.laplacian:")
    println("  1. Get M from fvm.laplacian (M represents -∇²)")
    println("  2. Solve: M*φ = -f + M.b")
    println("  3. Or equivalently: -M*φ = f - M.b")
end

# Run verification
if abspath(PROGRAM_FILE) == @__FILE__
    verify_poisson()
end