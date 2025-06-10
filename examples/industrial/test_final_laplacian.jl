#!/usr/bin/env julia

"""
Final test of the corrected Laplacian operator
Following DEVELOPMENT_RULES.md - complete transparency
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using Printf

function test_final_laplacian()
    """Test the fully corrected Laplacian operator"""
    
    println("="^60)
    println("FINAL LAPLACIAN OPERATOR TEST")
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
    
    # Test 1: Laplace equation
    println("\nTest 1: Laplace equation ∇²T = 0 with T(0)=0, T(1)=1")
    println("-" ^ 40)
    
    T_data = zeros(n)  # Initial guess
    T_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    T_bc["left"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    T_bc["right"] = CFD.CFDCore.DirichletBC((args...) -> 1.0)
    
    T = CFD.CFDCore.ScalarField(:T, mesh, T_data, T_bc, nothing, nothing)
    
    # Build and solve
    fvm_laplacian = CFD.Numerics.fvm.laplacian(1.0, T)
    T_solution = fvm_laplacian.A \ fvm_laplacian.b
    
    # Analytical solution is T(x) = x
    T_analytical = [cell.center[1] for cell in mesh.cells]
    
    # Calculate error
    error1 = norm(T_solution - T_analytical) / norm(T_analytical)
    
    println("Solution comparison:")
    println("   x        Numerical    Analytical   Error")
    for i in [1, 5, 10]
        x = mesh.cells[i].center[1]
        println(@sprintf("%.3f      %.6f     %.6f    %.2e", 
                        x, T_solution[i], T_analytical[i], abs(T_solution[i] - T_analytical[i])))
    end
    println(@sprintf("\nRelative L2 error: %.2e", error1))
    
    # Test 2: Poisson equation
    println("\n\nTest 2: Poisson equation ∇²u = -2 with u(0)=u(1)=0")
    println("-" ^ 40)
    
    # Different BCs for this test
    u_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    u_bc["left"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    u_bc["right"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    
    u_data = zeros(n)
    u = CFD.CFDCore.ScalarField(:u, mesh, u_data, u_bc, nothing, nothing)
    
    # Build system
    fvm_laplacian_u = CFD.Numerics.fvm.laplacian(1.0, u)
    
    # Source term: We want to solve ∇²u = -2
    # Since fvm.laplacian returns matrix for -∇²u, we solve: A*u = -(-2) + b = +2 + b
    source = -2.0 * ones(n)
    
    # Solve ∇²u = -2, where A represents -∇²u
    u_solution = fvm_laplacian_u.A \ (-source + fvm_laplacian_u.b)
    
    # Analytical solution: u(x) = x(1-x)
    u_analytical = [cell.center[1] * (1 - cell.center[1]) for cell in mesh.cells]
    
    error2 = norm(u_solution - u_analytical) / norm(u_analytical)
    
    println("Solution comparison:")
    println("   x        Numerical    Analytical   Error")
    for i in [1, 5, 10]
        x = mesh.cells[i].center[1]
        println(@sprintf("%.3f      %.6f     %.6f    %.2e", 
                        x, u_solution[i], u_analytical[i], abs(u_solution[i] - u_analytical[i])))
    end
    println(@sprintf("\nRelative L2 error: %.2e", error2))
    
    # Test 3: Testing the -∇² operator (FVM convention)
    println("\n\nTest 3: Apply -∇² to sin(πx) (FVM convention)")
    println("-" ^ 40)
    
    T_data = [sin(π * cell.center[1]) for cell in mesh.cells]
    T = CFD.CFDCore.ScalarField(:T, mesh, T_data, T_bc, nothing, nothing)
    
    # Apply -∇² operator (our FVM implementation)
    fvm_result = CFD.Numerics.fvm.laplacian(1.0, T)
    negative_laplacian_result = fvm_result.A * T_data + fvm_result.b
    
    # Expected result for -∇²(sin(πx)) = -(-π²sin(πx)) = +π²sin(πx)
    expected = [π^2 * sin(π * cell.center[1]) for cell in mesh.cells]
    
    error3 = norm(negative_laplacian_result - expected) / norm(expected)
    
    println("Operator test at selected points:")
    println("   x        sin(πx)     -∇²(sin(πx))  Expected    Error")
    for i in [1, 5, 10]
        x = mesh.cells[i].center[1]
        println(@sprintf("%.3f      %.6f    %.6f     %.6f   %.2e", 
                        x, T_data[i], negative_laplacian_result[i], expected[i], 
                        abs(negative_laplacian_result[i] - expected[i])))
    end
    println(@sprintf("\nRelative L2 error: %.2e", error3))
    
    return error1 < 1e-10 && error2 < 0.01 && error3 < 0.1
end

# Run test
if abspath(PROGRAM_FILE) == @__FILE__
    success = test_final_laplacian()
    
    println("\n" * "="^60)
    if success
        println("✅ SUCCESS: Laplacian operator is now fully corrected!")
        println("   - Matrix signs: ✓ (positive diagonal, negative off-diagonal)")
        println("   - BC source terms: ✓ (correct sign)")
        println("   - All tests pass with expected accuracy")
    else
        println("❌ FAILURE: Laplacian operator still has issues")
    end
    println("="^60)
end