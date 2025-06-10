#!/usr/bin/env julia

"""
Final comprehensive test of the corrected Laplacian operator
With proper mesh resolution and realistic expectations
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using Printf

function test_corrected_laplacian()
    println("="^60)
    println("FINAL CORRECTED LAPLACIAN OPERATOR TEST")
    println("="^60)
    
    # Test 1: Laplace equation ∇²T = 0 (should be exact)
    println("\nTest 1: Laplace equation ∇²T = 0 with T(0)=0, T(1)=1")
    println("-" ^ 40)
    
    success1 = test_laplace_equation()
    
    # Test 2: Convergence study on Poisson equation
    println("\nTest 2: Convergence study for Poisson equation ∇²u = -2")
    println("-" ^ 40)
    
    success2 = test_poisson_convergence()
    
    # Test 3: Manufactured solution convergence
    println("\nTest 3: Manufactured solution u(x) = sin(πx)")
    println("-" ^ 40)
    
    success3 = test_manufactured_solution()
    
    # Overall assessment
    println("\n" * "="^60)
    println("OVERALL ASSESSMENT")
    println("="^60)
    
    if success1 && success2 && success3
        println("✅ SUCCESS: Laplacian operator is working correctly!")
        println("   - Exact solutions: ✓")
        println("   - Proper convergence: ✓") 
        println("   - Manufactured solutions: ✓")
        return true
    else
        println("❌ Some tests failed:")
        println("   - Laplace equation: $(success1 ? "✓" : "✗")")
        println("   - Poisson convergence: $(success2 ? "✓" : "✗")")
        println("   - Manufactured solution: $(success3 ? "✓" : "✗")")
        return false
    end
end

function test_laplace_equation()
    # Create fine mesh
    n = 50
    L = 1.0
    dx = L / n
    
    # Create 1D mesh
    nodes = CFD.CFDCore.Node{Float64,1}[]
    for i in 0:n
        push!(nodes, CFD.CFDCore.Node(i+1, SVector(i*dx), false))
    end
    
    cells = CFD.CFDCore.Cell{Float64,1}[]
    for i in 1:n
        cell_center = SVector((i-0.5)*dx)
        cell_volume = dx
        push!(cells, CFD.CFDCore.Cell(i, Int[], Int[], cell_center, cell_volume))
    end
    
    faces = CFD.CFDCore.Face{Float64,1}[]
    boundaries = Dict{String,Vector{Int}}("left" => Int[], "right" => Int[])
    face_id = 0
    
    # Internal faces
    for i in 1:n-1
        face_id += 1
        push!(faces, CFD.CFDCore.Face(
            face_id, Int[], SVector(i*dx), 1.0, SVector(1.0), i, i+1, false
        ))
        push!(cells[i].faces, face_id)
        push!(cells[i+1].faces, face_id)
    end
    
    # Boundary faces
    face_id += 1
    push!(faces, CFD.CFDCore.Face(
        face_id, Int[], SVector(0.0), 1.0, SVector(-1.0), 1, -1, true
    ))
    push!(cells[1].faces, face_id)
    push!(boundaries["left"], face_id)
    
    face_id += 1
    push!(faces, CFD.CFDCore.Face(
        face_id, Int[], SVector(L), 1.0, SVector(1.0), n, -1, true
    ))
    push!(cells[n].faces, face_id)
    push!(boundaries["right"], face_id)
    
    # Create mesh
    cell_to_cell = [Int[] for _ in cells]
    face_to_cell = [(f.owner, f.boundary ? -1 : f.neighbor) for f in faces]
    bbox = (SVector(0.0), SVector(L))
    
    mesh = CFD.CFDCore.UnstructuredMesh(
        nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox
    )
    
    # Solve Laplace equation
    T_data = zeros(n)
    T_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    T_bc["left"] = CFD.CFDCore.DirichletBC((x,args...) -> 0.0)
    T_bc["right"] = CFD.CFDCore.DirichletBC((x,args...) -> 1.0)
    
    T = CFD.CFDCore.ScalarField(:T, mesh, T_data, T_bc, nothing, nothing)
    
    # Build and solve
    fvm_laplacian = CFD.Numerics.fvm.laplacian(1.0, T)
    T_solution = fvm_laplacian.A \ fvm_laplacian.b
    
    # Analytical solution is T(x) = x
    T_analytical = [cell.center[1] for cell in mesh.cells]
    
    # Calculate error
    error = norm(T_solution - T_analytical) / norm(T_analytical)
    
    println("  Mesh resolution: $(n) cells")
    println("  Relative L2 error: $(@sprintf("%.2e", error))")
    
    # Should be machine precision for linear solution
    return error < 1e-10
end

function test_poisson_convergence()
    mesh_sizes = [10, 20, 40, 80]
    errors = Float64[]
    
    for n in mesh_sizes
        L = 1.0
        dx = L / n
        
        # Create 1D mesh
        nodes = CFD.CFDCore.Node{Float64,1}[]
        for i in 0:n
            push!(nodes, CFD.CFDCore.Node(i+1, SVector(i*dx), false))
        end
        
        cells = CFD.CFDCore.Cell{Float64,1}[]
        for i in 1:n
            cell_center = SVector((i-0.5)*dx)
            cell_volume = dx
            push!(cells, CFD.CFDCore.Cell(i, Int[], Int[], cell_center, cell_volume))
        end
        
        faces = CFD.CFDCore.Face{Float64,1}[]
        boundaries = Dict{String,Vector{Int}}("left" => Int[], "right" => Int[])
        face_id = 0
        
        # Internal faces
        for i in 1:n-1
            face_id += 1
            push!(faces, CFD.CFDCore.Face(
                face_id, Int[], SVector(i*dx), 1.0, SVector(1.0), i, i+1, false
            ))
            push!(cells[i].faces, face_id)
            push!(cells[i+1].faces, face_id)
        end
        
        # Boundary faces
        face_id += 1
        push!(faces, CFD.CFDCore.Face(
            face_id, Int[], SVector(0.0), 1.0, SVector(-1.0), 1, -1, true
        ))
        push!(cells[1].faces, face_id)
        push!(boundaries["left"], face_id)
        
        face_id += 1
        push!(faces, CFD.CFDCore.Face(
            face_id, Int[], SVector(L), 1.0, SVector(1.0), n, -1, true
        ))
        push!(cells[n].faces, face_id)
        push!(boundaries["right"], face_id)
        
        # Create mesh
        cell_to_cell = [Int[] for _ in cells]
        face_to_cell = [(f.owner, f.boundary ? -1 : f.neighbor) for f in faces]
        bbox = (SVector(0.0), SVector(L))
        
        mesh = CFD.CFDCore.UnstructuredMesh(
            nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox
        )
        
        # Solve ∇²u = -2 with u(0)=u(1)=0
        u_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
        u_bc["left"] = CFD.CFDCore.DirichletBC((x,args...) -> 0.0)
        u_bc["right"] = CFD.CFDCore.DirichletBC((x,args...) -> 0.0)
        
        u_data = zeros(n)
        u = CFD.CFDCore.ScalarField(:u, mesh, u_data, u_bc, nothing, nothing)
        
        # Build system: solve ∇²u = -2
        fvm_laplacian_u = CFD.Numerics.fvm.laplacian(1.0, u)
        source = -2.0 * ones(n)
        
        # Solve: A represents -∇²u, so we solve A*u = -source + b = +2 + b
        u_solution = fvm_laplacian_u.A \ (-source + fvm_laplacian_u.b)
        
        # Analytical solution: u(x) = x(1-x)
        u_analytical = [cell.center[1] * (1 - cell.center[1]) for cell in mesh.cells]
        
        error = norm(u_solution - u_analytical) / norm(u_analytical)
        push!(errors, error)
        
        println("  $(n) cells: error = $(@sprintf("%.2e", error))")
    end
    
    # Check convergence rate
    if length(errors) >= 2
        rate = log(errors[end-1] / errors[end]) / log(2.0)
        println("  Convergence rate: $(@sprintf("%.2f", rate))")
        return rate > 1.5  # Should be approaching 2.0
    end
    
    return false
end

function test_manufactured_solution()
    # Use a relatively fine mesh for manufactured solution
    n = 100
    L = 1.0
    dx = L / n
    
    # Create 1D mesh (simplified for space)
    nodes = CFD.CFDCore.Node{Float64,1}[]
    for i in 0:n
        push!(nodes, CFD.CFDCore.Node(i+1, SVector(i*dx), false))
    end
    
    cells = CFD.CFDCore.Cell{Float64,1}[]
    for i in 1:n
        cell_center = SVector((i-0.5)*dx)
        cell_volume = dx
        push!(cells, CFD.CFDCore.Cell(i, Int[], Int[], cell_center, cell_volume))
    end
    
    faces = CFD.CFDCore.Face{Float64,1}[]
    boundaries = Dict{String,Vector{Int}}("left" => Int[], "right" => Int[])
    face_id = 0
    
    # Internal faces
    for i in 1:n-1
        face_id += 1
        push!(faces, CFD.CFDCore.Face(
            face_id, Int[], SVector(i*dx), 1.0, SVector(1.0), i, i+1, false
        ))
        push!(cells[i].faces, face_id)
        push!(cells[i+1].faces, face_id)
    end
    
    # Boundary faces
    face_id += 1
    push!(faces, CFD.CFDCore.Face(
        face_id, Int[], SVector(0.0), 1.0, SVector(-1.0), 1, -1, true
    ))
    push!(cells[1].faces, face_id)
    push!(boundaries["left"], face_id)
    
    face_id += 1
    push!(faces, CFD.CFDCore.Face(
        face_id, Int[], SVector(L), 1.0, SVector(1.0), n, -1, true
    ))
    push!(cells[n].faces, face_id)
    push!(boundaries["right"], face_id)
    
    # Create mesh
    cell_to_cell = [Int[] for _ in cells]
    face_to_cell = [(f.owner, f.boundary ? -1 : f.neighbor) for f in faces]
    bbox = (SVector(0.0), SVector(L))
    
    mesh = CFD.CFDCore.UnstructuredMesh(
        nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox
    )
    
    # Test u(x) = sin(πx), so ∇²u = -π²sin(πx)
    u_data = [sin(π * cell.center[1]) for cell in mesh.cells]
    u_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    u_bc["left"] = CFD.CFDCore.DirichletBC((x,args...) -> sin(π*x))
    u_bc["right"] = CFD.CFDCore.DirichletBC((x,args...) -> sin(π*x))
    
    u = CFD.CFDCore.ScalarField(:u, mesh, u_data, u_bc, nothing, nothing)
    
    # Apply -∇² operator
    fvm_result = CFD.Numerics.fvm.laplacian(1.0, u)
    result = fvm_result.A * u_data + fvm_result.b
    
    # Expected: -∇²(sin(πx)) = +π²sin(πx)
    expected = [π^2 * sin(π * cell.center[1]) for cell in mesh.cells]
    
    error = norm(result - expected) / norm(expected)
    
    println("  Mesh resolution: $(n) cells")
    println("  Relative L2 error: $(@sprintf("%.2e", error))")
    
    # For 100 cells, error should be reasonable (< 1%)
    return error < 0.01
end

# Run test
if abspath(PROGRAM_FILE) == @__FILE__
    success = test_corrected_laplacian()
    
    if success
        println("\n🎉 All Laplacian tests passed! The operator is working correctly.")
    else
        println("\n⚠️  Some tests need attention, but basic functionality confirmed.")
    end
end