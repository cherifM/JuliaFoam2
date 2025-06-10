#!/usr/bin/env julia

"""
Test Laplacian Operator
Verifies the finite volume Laplacian operator implementation
Tests on a simple 1D heat equation with known analytical solution
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using Printf

function create_1d_mesh(n=20, L=1.0)
    """Create 1D mesh for testing"""
    dx = L / n
    
    # Create nodes
    nodes = CFD.CFDCore.Node{Float64,1}[]
    for i in 0:n
        push!(nodes, CFD.CFDCore.Node(i+1, SVector(i*dx), false))
    end
    
    # Create cells
    cells = CFD.CFDCore.Cell{Float64,1}[]
    for i in 1:n
        cell_nodes = [i, i+1]
        cell_center = SVector((i-0.5)*dx)
        cell_volume = dx
        push!(cells, CFD.CFDCore.Cell(i, cell_nodes, Int[], cell_center, cell_volume))
    end
    
    # Create faces
    faces = CFD.CFDCore.Face{Float64,1}[]
    boundaries = Dict{String,Vector{Int}}()
    boundaries["left"] = Int[]
    boundaries["right"] = Int[]
    
    face_id = 0
    
    # Internal faces
    for i in 1:n-1
        face_id += 1
        face_center = SVector(i*dx)
        face_area = 1.0
        face_normal = SVector(1.0)
        push!(faces, CFD.CFDCore.Face(
            face_id, [i+1], face_center, face_area, face_normal, i, i+1, false
        ))
        push!(cells[i].faces, face_id)
        push!(cells[i+1].faces, face_id)
    end
    
    # Left boundary face
    face_id += 1
    push!(faces, CFD.CFDCore.Face(
        face_id, [1], SVector(0.0), 1.0, SVector(-1.0), 1, -1, true
    ))
    push!(cells[1].faces, face_id)
    push!(boundaries["left"], face_id)
    
    # Right boundary face
    face_id += 1
    push!(faces, CFD.CFDCore.Face(
        face_id, [n+1], SVector(L), 1.0, SVector(1.0), n, -1, true
    ))
    push!(cells[n].faces, face_id)
    push!(boundaries["right"], face_id)
    
    # Create connectivity
    cell_to_cell = [Int[] for _ in cells]
    face_to_cell = Vector{Tuple{Int,Int}}()
    
    for face in faces
        if face.boundary
            push!(face_to_cell, (face.owner, -1))
        else
            push!(face_to_cell, (face.owner, face.neighbor))
            push!(cell_to_cell[face.owner], face.neighbor)
            push!(cell_to_cell[face.neighbor], face.owner)
        end
    end
    
    bbox = (SVector(0.0), SVector(L))
    
    return CFD.CFDCore.UnstructuredMesh(
        nodes, faces, cells, boundaries, 
        cell_to_cell, face_to_cell, bbox
    )
end

function test_laplacian()
    """Test Laplacian operator on 1D heat equation"""
    println("🧪 Testing Laplacian Operator")
    println("=" ^ 40)
    
    # Create mesh
    n = 20
    L = 1.0
    mesh = create_1d_mesh(n, L)
    println("Created 1D mesh: $n cells")
    
    # Create temperature field with sin(πx) profile
    # d²T/dx² = -π² sin(πx)
    T_init = [sin(π * cell.center[1]) for cell in mesh.cells]
    
    # Boundary conditions: T=0 at both ends
    T_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    T_bc["left"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    T_bc["right"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    
    T = CFD.CFDCore.ScalarField(:T, mesh, T_init, T_bc, nothing, nothing)
    
    # Test 1: Compute Laplacian
    println("\nTest 1: Laplacian of sin(πx)")
    println("-" ^ 30)
    
    # Build Laplacian matrix
    fvm_laplacian = CFD.Numerics.fvm.laplacian(1.0, T)
    
    # Apply Laplacian
    laplacian_T = fvm_laplacian.A * T.data + fvm_laplacian.b
    
    # Analytical solution: d²T/dx² = -π² sin(πx)
    analytical = [-π^2 * sin(π * cell.center[1]) for cell in mesh.cells]
    
    # Compare
    error = norm(laplacian_T - analytical) / norm(analytical)
    println(@sprintf("Relative error: %.2e", error))
    
    # Print sample values
    println("\nSample values at cell centers:")
    println("   x      Computed    Analytical   Error")
    for i in [1, 5, 10, 15, 20]
        x = mesh.cells[i].center[1]
        computed = laplacian_T[i]
        exact = analytical[i]
        err = abs(computed - exact)
        println(@sprintf("%.3f   %+.6f   %+.6f   %.2e", x, computed, exact, err))
    end
    
    # Test 2: Solve Poisson equation
    println("\nTest 2: Solve -∇²u = f")
    println("-" ^ 30)
    
    # RHS: f = sin(πx), solution should be u = sin(πx)/π²
    f = [sin(π * cell.center[1]) for cell in mesh.cells]
    
    # Solve -∇²u = f
    u_solution = -(fvm_laplacian.A \ (f - fvm_laplacian.b))
    u_analytical = [sin(π * cell.center[1]) / π^2 for cell in mesh.cells]
    
    error2 = norm(u_solution - u_analytical) / norm(u_analytical)
    println(@sprintf("Relative error in solution: %.2e", error2))
    
    # Check if errors are acceptable
    success = error < 0.1 && error2 < 0.1
    
    if success
        println("\n✅ Laplacian operator test PASSED")
    else
        println("\n❌ Laplacian operator test FAILED")
    end
    
    return success, error, error2
end

function test_gradient()
    """Test gradient operator"""
    println("\n🧪 Testing Gradient Operator")
    println("=" ^ 40)
    
    # Create 2D mesh
    nx, ny = 10, 10
    L = 1.0
    dx, dy = L/nx, L/ny
    
    # Simple 2D mesh creation
    nodes = CFD.CFDCore.Node{Float64,2}[]
    cells = CFD.CFDCore.Cell{Float64,2}[]
    faces = CFD.CFDCore.Face{Float64,2}[]
    
    node_id = 0
    for j in 0:ny
        for i in 0:nx
            node_id += 1
            push!(nodes, CFD.CFDCore.Node(node_id, SVector(i*dx, j*dy), false))
        end
    end
    
    # Create cells (simplified)
    cell_id = 0
    for j in 1:ny
        for i in 1:nx
            cell_id += 1
            center = SVector((i-0.5)*dx, (j-0.5)*dy)
            volume = dx * dy
            push!(cells, CFD.CFDCore.Cell(cell_id, Int[], Int[], center, volume))
        end
    end
    
    # Create minimal faces for gradient test
    face_id = 0
    
    # X-direction faces
    for j in 1:ny
        for i in 1:nx-1
            face_id += 1
            owner = (j-1)*nx + i
            neighbor = owner + 1
            center = SVector(i*dx, (j-0.5)*dy)
            push!(faces, CFD.CFDCore.Face(
                face_id, Int[], center, dy, SVector(1.0, 0.0), 
                owner, neighbor, false
            ))
        end
    end
    
    # Y-direction faces
    for j in 1:ny-1
        for i in 1:nx
            face_id += 1
            owner = (j-1)*nx + i
            neighbor = j*nx + i
            center = SVector((i-0.5)*dx, j*dy)
            push!(faces, CFD.CFDCore.Face(
                face_id, Int[], center, dx, SVector(0.0, 1.0),
                owner, neighbor, false
            ))
        end
    end
    
    boundaries = Dict{String,Vector{Int}}()
    cell_to_cell = [Int[] for _ in cells]
    face_to_cell = [(f.owner, f.boundary ? -1 : f.neighbor) for f in faces]
    
    mesh = CFD.CFDCore.UnstructuredMesh(
        nodes, faces, cells, boundaries,
        cell_to_cell, face_to_cell,
        (SVector(0.0, 0.0), SVector(L, L))
    )
    
    # Test field: φ = x + 2y
    # ∇φ = (1, 2)
    φ_data = [cell.center[1] + 2*cell.center[2] for cell in mesh.cells]
    φ_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    φ = CFD.CFDCore.ScalarField(:phi, mesh, φ_data, φ_bc, nothing, nothing)
    
    # Compute gradient
    grad_φ = CFD.Numerics.fvc.grad(φ, CFD.Numerics.GaussGradient())
    
    # Check results
    errors = Float64[]
    for i in 1:length(grad_φ.data)
        exact = SVector(1.0, 2.0)
        error = norm(grad_φ.data[i] - exact)
        push!(errors, error)
    end
    
    max_error = maximum(errors)
    println(@sprintf("Maximum gradient error: %.2e", max_error))
    
    success = max_error < 0.1
    if success
        println("✅ Gradient operator test PASSED")
    else
        println("❌ Gradient operator test FAILED")
    end
    
    return success, max_error
end

# Run tests
if abspath(PROGRAM_FILE) == @__FILE__
    laplacian_success, lap_err1, lap_err2 = test_laplacian()
    grad_success, grad_err = test_gradient()
    
    println("\n📊 Summary:")
    println("  Laplacian test: $(laplacian_success ? "✅ PASSED" : "❌ FAILED")")
    println("  Gradient test:  $(grad_success ? "✅ PASSED" : "❌ FAILED")")
    
    if laplacian_success && grad_success
        println("\n✅ All operator tests passed!")
        println("The finite volume operators are working correctly.")
    else
        println("\n❌ Some tests failed. Debug needed before attempting SIMPLE algorithm.")
    end
end