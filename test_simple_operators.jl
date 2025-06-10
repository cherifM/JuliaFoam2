#!/usr/bin/env julia

"""
Simple test to verify the corrected operators work with minimal mesh complexity
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using Printf

include("src/Numerics/fvc_corrected.jl")
include("src/Numerics/fvm_corrected.jl")

function test_simple_laplacian_solution()
    println("="^60)
    println("TESTING CORRECTED LAPLACIAN SOLUTION")
    println("="^60)
    
    # Create 1D mesh for testing Laplace equation ∇²T = 0
    n = 20
    L = 1.0
    dx = L / n
    
    # Create mesh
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
    
    # Solve Laplace equation: ∇²T = 0 with T(0) = 0, T(1) = 1
    T_data = zeros(n)
    T_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    T_bc["left"] = CFD.CFDCore.DirichletBC((x,args...) -> 0.0)
    T_bc["right"] = CFD.CFDCore.DirichletBC((x,args...) -> 1.0)
    
    T = CFD.CFDCore.ScalarField(:T, mesh, T_data, T_bc, nothing, nothing)
    
    # Build and solve using corrected Laplacian
    println("Building Laplacian matrix with corrected implementation...")
    fvm_lap = fvm_corrected.laplacian(1.0, T)
    
    println("Matrix properties:")
    println("  Size: $(size(fvm_lap.A))")
    println("  Diagonal range: $(minimum(diag(fvm_lap.A))) to $(maximum(diag(fvm_lap.A)))")
    println("  Source term range: $(minimum(fvm_lap.b)) to $(maximum(fvm_lap.b))")
    
    # Solve the system
    T_solution = fvm_lap.A \ fvm_lap.b
    
    # Analytical solution is T(x) = x
    T_analytical = [cell.center[1] for cell in mesh.cells]
    
    error = norm(T_solution - T_analytical) / norm(T_analytical)
    
    println("\nResults:")
    println("  Sample values:")
    for i in [1, n÷4, n÷2, 3*n÷4, n]
        x = mesh.cells[i].center[1]
        numerical = T_solution[i]
        analytical = T_analytical[i]
        local_error = abs(numerical - analytical)
        
        println("    x=$(@sprintf("%.3f", x)): T_num=$(@sprintf("%.6f", numerical)), T_exact=$(@sprintf("%.6f", analytical)), error=$(@sprintf("%.2e", local_error))")
    end
    
    println("\nOverall L2 error: $(@sprintf("%.2e", error))")
    
    if error < 1e-10
        println("✅ CORRECTED LAPLACIAN TEST PASSED!")
        println("   The mathematical implementation is now correct.")
        return true
    else
        println("❌ CORRECTED LAPLACIAN TEST FAILED!")
        return false
    end
end

function test_matrix_structure()
    println("\n" * "="^60)
    println("TESTING MATRIX STRUCTURE CORRECTNESS")
    println("="^60)
    
    # Test with small mesh to examine matrix structure
    n = 4
    L = 1.0
    dx = L / n
    
    # Create simple mesh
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
    
    # Create field
    phi_data = zeros(n)
    phi_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    phi_bc["left"] = CFD.CFDCore.DirichletBC((x,args...) -> 0.0)
    phi_bc["right"] = CFD.CFDCore.DirichletBC((x,args...) -> 1.0)
    
    phi = CFD.CFDCore.ScalarField(:phi, mesh, phi_data, phi_bc, nothing, nothing)
    
    # Build matrix
    fvm_lap = fvm_corrected.laplacian(1.0, phi)
    
    println("Matrix A:")
    display(Matrix(fvm_lap.A))
    
    println("\nSource vector b:")
    println(fvm_lap.b)
    
    # Manual calculation of expected coefficients
    println("\nExpected coefficients:")
    println("  Internal face coefficient: γ * A / d = 1.0 * 1.0 / $dx = $(1.0/dx)")
    println("  Boundary face coefficient: γ * A / d = 1.0 * 1.0 / $(dx/2) = $(2.0/dx)")
    
    # Check structure
    println("\nMatrix structure verification:")
    
    # Expected matrix for 1D Laplacian with Dirichlet BCs:
    # [  D_b   -D_i    0     0  ]  [φ₁]   [D_b * φ_left ]
    # [ -D_i  2*D_i  -D_i    0  ]  [φ₂] = [      0      ]
    # [   0   -D_i   2*D_i  -D_i ]  [φ₃]   [      0      ]
    # [   0     0    -D_i   D_b ]  [φ₄]   [D_b * φ_right]
    
    D_i = 1.0 / dx  # Internal diffusion coefficient
    D_b = 2.0 / dx  # Boundary diffusion coefficient
    
    expected_A = [
        D_b   -D_i    0     0;
        -D_i  2*D_i  -D_i   0;
        0     -D_i   2*D_i  -D_i;
        0     0      -D_i   D_b
    ]
    
    expected_b = [0.0, 0.0, 0.0, D_b * 1.0]  # Only right boundary contributes
    
    matrix_error = norm(Matrix(fvm_lap.A) - expected_A)
    source_error = norm(fvm_lap.b - expected_b)
    
    println("  Matrix error: $(@sprintf("%.2e", matrix_error))")
    println("  Source error: $(@sprintf("%.2e", source_error))")
    
    if matrix_error < 1e-12 && source_error < 1e-12
        println("  ✅ MATRIX STRUCTURE CORRECT!")
        return true
    else
        println("  ❌ MATRIX STRUCTURE INCORRECT!")
        return false
    end
end

# Run tests
if abspath(PROGRAM_FILE) == @__FILE__
    success1 = test_simple_laplacian_solution()
    success2 = test_matrix_structure()
    
    println("\n" * "="^60)
    if success1 && success2
        println("🎉 ALL CORRECTED OPERATOR TESTS PASSED!")
        println("   The mathematical foundations are now correct.")
    else
        println("⚠️  Some tests need attention.")
    end
    println("="^60)
end