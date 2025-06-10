#!/usr/bin/env julia

"""
Test if the Laplacian operator sign is the issue
Following DEVELOPMENT_RULES.md - honest reporting only
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using Printf

function test_sign_issue()
    """Test if negating the matrix fixes the Laplacian"""
    println("="^60)
    println("TESTING LAPLACIAN SIGN ISSUE")
    println("="^60)
    
    # Create simple 1D mesh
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
    
    # Test 1: sin(πx) with d²/dx² = -π² sin(πx)
    println("\nTest 1: Laplacian of sin(πx)")
    println("-" ^ 40)
    
    T_data = [sin(π * cell.center[1]) for cell in mesh.cells]
    T_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    T_bc["left"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    T_bc["right"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    
    T = CFD.CFDCore.ScalarField(:T, mesh, T_data, T_bc, nothing, nothing)
    
    # Get Laplacian matrix
    fvm_laplacian = CFD.Numerics.fvm.laplacian(1.0, T)
    A = fvm_laplacian.A
    b = fvm_laplacian.b
    
    # Apply as given
    result_wrong_sign = A * T_data + b
    
    # Apply with negated matrix (hypothesis: sign is wrong)
    result_correct_sign = -A * T_data - b
    
    # Expected result
    expected = [-π^2 * sin(π * cell.center[1]) for cell in mesh.cells]
    
    # Calculate errors
    error_wrong = norm(result_wrong_sign - expected) / norm(expected)
    error_correct = norm(result_correct_sign - expected) / norm(expected)
    
    println("With original matrix:")
    println("  Sample values:")
    for i in [1, 5, 10]
        println(@sprintf("    Cell %2d: computed = %+.4f, expected = %+.4f", 
                        i, result_wrong_sign[i], expected[i]))
    end
    println(@sprintf("  Relative error: %.1f%%", 100*error_wrong))
    
    println("\nWith negated matrix:")
    println("  Sample values:")
    for i in [1, 5, 10]
        println(@sprintf("    Cell %2d: computed = %+.4f, expected = %+.4f", 
                        i, result_correct_sign[i], expected[i]))
    end
    println(@sprintf("  Relative error: %.1f%%", 100*error_correct))
    
    # Test 2: Solve Poisson equation -∇²u = f
    println("\n\nTest 2: Solve -∇²u = 1 with u(0)=u(1)=0")
    println("-" ^ 40)
    
    # Source term
    source = ones(n)
    
    # Method 1: Use matrix as is (likely wrong)
    rhs1 = source - b
    u1 = A \ rhs1
    
    # Method 2: Negate the matrix (correct for -∇²u = f)
    rhs2 = source + b  # Note: also need to flip b sign
    u2 = -A \ rhs2
    
    # Analytical solution: u(x) = x(1-x)/2
    u_analytical = [cell.center[1] * (1 - cell.center[1]) / 2 for cell in mesh.cells]
    
    error1 = norm(u1 - u_analytical) / norm(u_analytical)
    error2 = norm(u2 - u_analytical) / norm(u_analytical)
    
    println("Method 1 (A\\(source-b)):")
    println(@sprintf("  Max u: %.4f", maximum(abs.(u1))))
    println(@sprintf("  Error: %.1f%%", 100*error1))
    
    println("\nMethod 2 (-A\\(source+b)):")
    println(@sprintf("  Max u: %.4f", maximum(abs.(u2))))
    println(@sprintf("  Error: %.1f%%", 100*error2))
    
    println("\nAnalytical:")
    println(@sprintf("  Max u: %.4f (at x=0.5)", 0.125))
    
    # Print sample values
    println("\nSample values at cell centers:")
    println("   x      Method1    Method2    Analytical")
    for i in [1, 3, 5, 7, 10]
        x = mesh.cells[i].center[1]
        println(@sprintf("%.3f    %+.6f   %+.6f   %+.6f", 
                        x, u1[i], u2[i], u_analytical[i]))
    end
    
    return error_wrong, error_correct, error1, error2
end

# Run test
if abspath(PROGRAM_FILE) == @__FILE__
    err1, err2, err3, err4 = test_sign_issue()
    
    println("\n" * "="^60)
    println("CONCLUSION")
    println("="^60)
    
    if err2 < 0.01 && err4 < 0.01
        println("✅ CONFIRMED: The Laplacian matrix has the WRONG SIGN")
        println("   The fvm.laplacian function is building -∇² instead of ∇²")
        println("   This explains the 95% error in all tests")
        println("\nFIX NEEDED:")
        println("   Change signs in fvm.jl lines 131-136")
        println("   Diagonal should be positive, off-diagonal negative")
    else
        println("❌ Sign change didn't fix the problem")
        println("   There are additional issues beyond the sign")
    end
end