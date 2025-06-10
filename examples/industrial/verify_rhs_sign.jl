#!/usr/bin/env julia

"""
Verify RHS sign convention in Laplacian operator
Following DEVELOPMENT_RULES.md - complete transparency
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using Printf

function verify_rhs_sign()
    """Check if RHS needs different sign"""
    
    println("="^60)
    println("VERIFYING RHS SIGN CONVENTION")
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
    
    # Test with known solution
    println("\nTest: Verify T(x) = x satisfies ∇²T = 0")
    println("-" ^ 40)
    
    T_data = [cell.center[1] for cell in mesh.cells]  # T = x
    T_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    T_bc["left"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    T_bc["right"] = CFD.CFDCore.DirichletBC((args...) -> 1.0)
    
    T = CFD.CFDCore.ScalarField(:T, mesh, T_data, T_bc, nothing, nothing)
    
    # Get Laplacian
    fvm_laplacian = CFD.Numerics.fvm.laplacian(1.0, T)
    A = fvm_laplacian.A
    b = fvm_laplacian.b
    
    println("T values (x): ", T_data)
    println("\nMatrix A:")
    display(Array(A))
    println("\nVector b:")
    println(b)
    
    # Check if T=x satisfies the equation
    println("\n\nChecking A*T + b (should be 0 for ∇²T = 0):")
    residual1 = A * T_data + b
    println("A*T + b = ", residual1)
    println("Norm: ", norm(residual1))
    
    println("\nChecking A*T - b:")
    residual2 = A * T_data - b
    println("A*T - b = ", residual2)
    println("Norm: ", norm(residual2))
    
    # Manual check
    println("\n\nManual verification:")
    println("-" ^ 40)
    println("For T(x) = x, we have:")
    println("  T₁ = ", T_data[1], " (at x = ", mesh.cells[1].center[1], ")")
    println("  T₂ = ", T_data[2], " (at x = ", mesh.cells[2].center[1], ")")
    println("  T₃ = ", T_data[3], " (at x = ", mesh.cells[3].center[1], ")")
    
    println("\nCell 1 equation:")
    println("  9*T₁ - 3*T₂ + b₁")
    println("  = 9*$(T_data[1]) - 3*$(T_data[2]) + $(b[1])")
    println("  = $(9*T_data[1] - 3*T_data[2] + b[1])")
    
    println("\nCell 2 equation:")
    println("  -3*T₁ + 6*T₂ - 3*T₃ + b₂")
    println("  = -3*$(T_data[1]) + 6*$(T_data[2]) - 3*$(T_data[3]) + $(b[2])")
    println("  = $(-3*T_data[1] + 6*T_data[2] - 3*T_data[3] + b[2])")
    
    println("\nCell 3 equation:")
    println("  -3*T₂ + 9*T₃ + b₃")
    println("  = -3*$(T_data[2]) + 9*$(T_data[3]) + $(b[3])")
    println("  = $(-3*T_data[2] + 9*T_data[3] + b[3])")
    
    # The issue is clear: the BC contribution to source term has wrong sign
    println("\n\nAnalysis:")
    println("-" ^ 40)
    println("The matrix A is correct (positive diagonal, negative off-diagonal)")
    println("But the source term b from Dirichlet BC seems to have wrong sign")
    println("\nFor right BC with T=1:")
    println("  Current: b[3] = +6.0")
    println("  Should be: b[3] = -6.0 (to make A*T - b = 0)")
    
    return norm(residual2) < norm(residual1)
end

# Run verification
if abspath(PROGRAM_FILE) == @__FILE__
    better_with_minus = verify_rhs_sign()
    
    println("\n" * "="^60)
    println("CONCLUSION")
    println("="^60)
    if better_with_minus
        println("The RHS needs to be negated for Dirichlet BCs")
        println("The equation should be: A*T - b = 0")
        println("This means the BC contribution has the wrong sign")
    else
        println("The current formulation is correct")
    end
end