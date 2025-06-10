#!/usr/bin/env julia

"""
Demonstrate correct usage of the Laplacian operator
Following DEVELOPMENT_RULES.md - complete transparency

The fvm.laplacian function returns matrix A representing -∇²φ
This is standard FVM convention (same as PyFVTool, OpenFOAM, etc.)
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using Printf

function demonstrate_correct_usage()
    """Show how to correctly use the Laplacian operator"""
    
    println("="^70)
    println("CORRECT USAGE OF LAPLACIAN OPERATOR")
    println("="^70)
    
    # Create 1D mesh
    n = 20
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
    
    println("\nIMPORTANT: fvm.laplacian returns matrix A such that:")
    println("  A represents -∇·(γ∇φ)")
    println("  For γ=1, this is -∇²φ\n")
    
    # Example 1: Steady heat conduction
    println("Example 1: Steady Heat Conduction")
    println("-" ^ 50)
    println("Problem: ∇²T = -Q with T(0)=0, T(1)=0")
    println("Where Q = 10 (uniform heat source)")
    
    # Set up field
    T_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    T_bc["left"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    T_bc["right"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    
    T_data = zeros(n)
    T = CFD.CFDCore.ScalarField(:T, mesh, T_data, T_bc, nothing, nothing)
    
    # Get Laplacian matrix (represents -∇²)
    M_diff = CFD.Numerics.fvm.laplacian(1.0, T)
    
    # Source term
    Q = 10.0
    source = -Q * ones(n)  # Note: negative because ∇²T = -Q
    
    # Solve: -∇²T = source
    # Since M_diff represents -∇², we solve: M_diff * T = source + RHS_bc
    T_solution = M_diff.A \ (source + M_diff.b)
    
    # Analytical solution: T(x) = Q*x*(1-x)/2
    T_analytical = [Q * cell.center[1] * (1 - cell.center[1]) / 2 for cell in mesh.cells]
    
    error1 = norm(T_solution - T_analytical) / norm(T_analytical)
    
    println("\nNumerical vs Analytical at selected points:")
    println("   x        Numerical    Analytical   Error")
    for i in [1, n÷4, n÷2, 3n÷4, n]
        x = mesh.cells[i].center[1]
        println(@sprintf("%.3f      %.6f     %.6f    %.2e", 
                        x, T_solution[i], T_analytical[i], abs(T_solution[i] - T_analytical[i])))
    end
    println(@sprintf("\nRelative L2 error: %.2e", error1))
    
    # Example 2: Transient diffusion
    println("\n\nExample 2: Transient Diffusion (following PyFVTool convention)")
    println("-" ^ 50)
    println("Problem: ∂T/∂t = α∇²T with T(0,t)=1, T(1,t)=0")
    println("Initial condition: T(x,0) = 0")
    
    # Diffusivity
    α = 0.01
    
    # Time parameters
    dt = 0.01
    t_final = 0.5
    
    # Initial condition
    T_bc_transient = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    T_bc_transient["left"] = CFD.CFDCore.DirichletBC((args...) -> 1.0)
    T_bc_transient["right"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    
    T_old = zeros(n)
    T_field = CFD.CFDCore.ScalarField(:T, mesh, T_old, T_bc_transient, nothing, nothing)
    
    # Time stepping
    t = 0.0
    steps = 0
    
    println("\nTime evolution:")
    println("Step    Time      T(0.25)    T(0.5)     T(0.75)")
    
    while t < t_final
        # Get diffusion matrix (represents -α∇²)
        M_diff = CFD.Numerics.fvm.laplacian(α, T_field)
        
        # Time derivative matrix: (T^{n+1} - T^n)/dt
        # Rearranged: T^{n+1}/dt - T^n/dt
        # Matrix form: I/dt * T^{n+1} = T^n/dt
        M_time = LinearAlgebra.I / dt
        RHS_time = T_old / dt
        
        # Combined system: (I/dt - α∇²)T^{n+1} = T^n/dt
        # Since M_diff represents -α∇², we have: (I/dt + M_diff)T^{n+1} = RHS
        A_total = M_time + M_diff.A
        RHS_total = RHS_time + M_diff.b
        
        # Solve
        T_new = A_total \ RHS_total
        
        # Update
        T_old = T_new
        # Create new field with updated data
        T_field = CFD.CFDCore.ScalarField(:T, mesh, T_new, T_bc_transient, nothing, nothing)
        t += dt
        steps += 1
        
        if steps % 10 == 0
            idx_25 = findfirst(x -> x.center[1] >= 0.25, mesh.cells)
            idx_50 = findfirst(x -> x.center[1] >= 0.50, mesh.cells)
            idx_75 = findfirst(x -> x.center[1] >= 0.75, mesh.cells)
            println(@sprintf("%4d    %.3f    %.6f   %.6f   %.6f", 
                            steps, t, T_new[idx_25], T_new[idx_50], T_new[idx_75]))
        end
    end
    
    # Example 3: Wrong usage (common mistake)
    println("\n\nExample 3: Common Mistake - Wrong Sign")
    println("-" ^ 50)
    println("WRONG: Treating fvm.laplacian as +∇²")
    
    # Try to solve ∇²u = 1 incorrectly
    u_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    u_bc["left"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    u_bc["right"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    
    u_data = zeros(n)
    u = CFD.CFDCore.ScalarField(:u, mesh, u_data, u_bc, nothing, nothing)
    
    M_wrong = CFD.Numerics.fvm.laplacian(1.0, u)
    
    # WRONG: Treating M as +∇²
    source_wrong = ones(n)
    u_wrong = M_wrong.A \ (source_wrong + M_wrong.b)
    
    # This gives wrong sign!
    u_analytical_wrong = [-0.5 * cell.center[1] * (1 - cell.center[1]) for cell in mesh.cells]
    
    println("\nResult has WRONG SIGN:")
    println("   x        Wrong Result   Should Be")
    for i in [n÷4, n÷2, 3n÷4]
        x = mesh.cells[i].center[1]
        correct = 0.5 * x * (1 - x)
        println(@sprintf("%.3f      %.6f      %.6f", 
                        x, u_wrong[i], correct))
    end
    
    println("\n" * "="^70)
    println("SUMMARY:")
    println("  ✓ fvm.laplacian returns -∇² (negative Laplacian)")
    println("  ✓ To solve ∇²φ = f, solve: -M*φ = f or M*φ = -f")
    println("  ✓ For transient problems: ∂φ/∂t - ∇²φ = 0 becomes (I/dt + M)φ = RHS")
    println("  ✓ This matches PyFVTool and OpenFOAM conventions")
    println("="^70)
    
    return error1 < 0.01
end

# Run demonstration
if abspath(PROGRAM_FILE) == @__FILE__
    success = demonstrate_correct_usage()
    
    if success
        println("\n✅ All examples completed successfully!")
    end
end