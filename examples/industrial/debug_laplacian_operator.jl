#!/usr/bin/env julia

"""
Debug Laplacian Operator
Find why we're getting 95% error on simple test case
Following DEVELOPMENT_RULES.md - NO MOCK IMPLEMENTATIONS
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using SparseArrays
using Printf

function create_minimal_1d_mesh(n_cells=3)
    """Create minimal 1D mesh for debugging"""
    L = 1.0
    dx = L / n_cells
    
    println("Creating $n_cells cell mesh, dx = $dx")
    
    # Create nodes
    nodes = CFD.CFDCore.Node{Float64,1}[]
    for i in 0:n_cells
        x = i * dx
        push!(nodes, CFD.CFDCore.Node(i+1, SVector(x), false))
        println("  Node $(i+1): x = $x")
    end
    
    # Create cells
    cells = CFD.CFDCore.Cell{Float64,1}[]
    for i in 1:n_cells
        cell_nodes = [i, i+1]
        cell_center = SVector((i-0.5)*dx)
        cell_volume = dx
        push!(cells, CFD.CFDCore.Cell(i, cell_nodes, Int[], cell_center, cell_volume))
        println("  Cell $i: center = $(cell_center[1]), volume = $cell_volume")
    end
    
    # Create faces
    faces = CFD.CFDCore.Face{Float64,1}[]
    boundaries = Dict{String,Vector{Int}}()
    boundaries["left"] = Int[]
    boundaries["right"] = Int[]
    
    face_id = 0
    
    # Internal faces
    println("\nInternal faces:")
    for i in 1:n_cells-1
        face_id += 1
        face_center = SVector(i*dx)
        face_area = 1.0  # Unit area for 1D
        face_normal = SVector(1.0)  # Points from owner to neighbor
        
        push!(faces, CFD.CFDCore.Face(
            face_id, [i+1], face_center, face_area, face_normal, i, i+1, false
        ))
        push!(cells[i].faces, face_id)
        push!(cells[i+1].faces, face_id)
        
        println("  Face $face_id: x = $(face_center[1]), owner = $i, neighbor = $(i+1)")
        println("           area = $face_area, normal = $(face_normal[1])")
    end
    
    # Left boundary face
    println("\nBoundary faces:")
    face_id += 1
    push!(faces, CFD.CFDCore.Face(
        face_id, [1], SVector(0.0), 1.0, SVector(-1.0), 1, -1, true
    ))
    push!(cells[1].faces, face_id)
    push!(boundaries["left"], face_id)
    println("  Face $face_id (left): x = 0.0, owner = 1")
    
    # Right boundary face
    face_id += 1
    push!(faces, CFD.CFDCore.Face(
        face_id, [n_cells+1], SVector(L), 1.0, SVector(1.0), n_cells, -1, true
    ))
    push!(cells[n_cells].faces, face_id)
    push!(boundaries["right"], face_id)
    println("  Face $face_id (right): x = $L, owner = $n_cells")
    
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

function debug_laplacian_assembly()
    """Debug Laplacian matrix assembly step by step"""
    println("\n" * "="^60)
    println("DEBUGGING LAPLACIAN OPERATOR ASSEMBLY")
    println("="^60)
    
    # Create minimal mesh
    mesh = create_minimal_1d_mesh(3)
    
    # Create test field: T(x) = x²
    # d²T/dx² = 2 (constant)
    T_data = [cell.center[1]^2 for cell in mesh.cells]
    println("\nTest field T(x) = x²:")
    for (i, cell) in enumerate(mesh.cells)
        println("  Cell $i: T = $(T_data[i]) at x = $(cell.center[1])")
    end
    
    # Boundary conditions: T=0 at x=0, T=1 at x=1
    T_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    T_bc["left"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    T_bc["right"] = CFD.CFDCore.DirichletBC((args...) -> 1.0)
    
    T = CFD.CFDCore.ScalarField(:T, mesh, T_data, T_bc, nothing, nothing)
    
    # Build Laplacian matrix with γ=1
    println("\nBuilding Laplacian matrix...")
    fvm_laplacian = CFD.Numerics.fvm.laplacian(1.0, T)
    
    # Extract and print matrix
    A = fvm_laplacian.A
    b = fvm_laplacian.b
    
    println("\nMatrix A:")
    display(Matrix(A))
    
    println("\nRHS vector b:")
    display(b)
    
    # Apply Laplacian: result = A*T + b
    laplacian_T = A * T_data + b
    
    println("\nLaplacian result:")
    for i in 1:length(laplacian_T)
        println("  Cell $i: d²T/dx² = $(laplacian_T[i])")
    end
    
    println("\nExpected: d²T/dx² = 2.0 for all cells")
    
    # Calculate actual error
    expected = fill(2.0, length(mesh.cells))
    error = norm(laplacian_T - expected) / norm(expected)
    println("\nRelative error: $(100*error)%")
    
    # Let's manually calculate what the Laplacian should be
    println("\n" * "-"^40)
    println("MANUAL CALCULATION CHECK:")
    println("-"^40)
    
    dx = 1.0 / 3  # Cell size
    
    # For interior cells: d²T/dx² ≈ (T[i+1] - 2*T[i] + T[i-1]) / dx²
    println("Using finite difference formula:")
    
    # Cell 2 (middle cell)
    T_left = T_data[1]    # (0.5*dx)² = (1/6)² = 1/36
    T_center = T_data[2]  # (1.5*dx)² = (1/2)² = 1/4
    T_right = T_data[3]   # (2.5*dx)² = (5/6)² = 25/36
    
    d2T_dx2_manual = (T_right - 2*T_center + T_left) / dx^2
    println("Cell 2: d²T/dx² = ($T_right - 2*$T_center + $T_left) / $(dx^2)")
    println("       = $(d2T_dx2_manual)")
    
    return A, b, laplacian_T, error
end

function analyze_matrix_entries()
    """Analyze individual matrix entries"""
    println("\n" * "="^60)
    println("ANALYZING MATRIX ENTRIES")
    println("="^60)
    
    # Create 3-cell mesh
    mesh = create_minimal_1d_mesh(3)
    dx = 1.0 / 3
    
    # Check face properties
    println("\nFace analysis:")
    for face in mesh.faces
        if !face.boundary
            owner = face.owner
            neighbor = face.neighbor
            
            # Distance between cell centers
            d_vec = mesh.cells[neighbor].center - mesh.cells[owner].center
            dist = norm(d_vec)
            
            println("Face $(face.id):")
            println("  Owner cell $owner at x = $(mesh.cells[owner].center[1])")
            println("  Neighbor cell $neighbor at x = $(mesh.cells[neighbor].center[1])")
            println("  Distance between centers: $dist (should be $dx)")
            println("  Face area: $(face.area)")
            println("  Face normal: $(face.normal[1])")
            
            # Coefficient for Laplacian
            coeff = face.area / dist
            println("  Laplacian coefficient: γ*A/d = 1.0 * $(face.area) / $dist = $coeff")
        end
    end
    
    # Check boundary faces
    println("\nBoundary face analysis:")
    for (patch_name, face_ids) in mesh.boundaries
        for face_id in face_ids
            face = mesh.faces[face_id]
            owner = face.owner
            
            # Distance from cell center to face
            d_vec = face.center - mesh.cells[owner].center
            dist = norm(d_vec)
            
            println("$patch_name boundary (face $face_id):")
            println("  Owner cell $owner at x = $(mesh.cells[owner].center[1])")
            println("  Face at x = $(face.center[1])")
            println("  Distance to face: $dist (should be $(dx/2))")
            
            coeff = face.area / dist
            println("  Boundary coefficient: γ*A/d = 1.0 * $(face.area) / $dist = $coeff")
        end
    end
end

function test_simple_diffusion()
    """Test on simple 1D diffusion with constant source"""
    println("\n" * "="^60)
    println("TESTING SIMPLE DIFFUSION")
    println("="^60)
    
    # Problem: -d²u/dx² = 1 with u(0)=0, u(1)=0
    # Solution: u(x) = x(1-x)/2
    
    mesh = create_minimal_1d_mesh(10)
    
    # Initial guess
    u_init = zeros(length(mesh.cells))
    
    # Boundary conditions
    u_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    u_bc["left"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    u_bc["right"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    
    u = CFD.CFDCore.ScalarField(:u, mesh, u_init, u_bc, nothing, nothing)
    
    # Build system: -∇²u = 1
    fvm_laplacian = CFD.Numerics.fvm.laplacian(1.0, u)
    
    # Source term
    source = ones(length(mesh.cells))
    
    # Solve: -A*u = source - b
    # Rearrange: A*u = -source + b
    rhs = -source + fvm_laplacian.b
    u_solution = fvm_laplacian.A \ rhs
    
    println("\nNumerical solution:")
    println("   x      u_numerical   u_analytical   error")
    
    errors = Float64[]
    for (i, cell) in enumerate(mesh.cells)
        x = cell.center[1]
        u_num = u_solution[i]
        u_ana = x * (1 - x) / 2
        error = abs(u_num - u_ana)
        push!(errors, error)
        
        println(@sprintf("%.3f    %.6f      %.6f      %.2e", x, u_num, u_ana, error))
    end
    
    max_error = maximum(errors)
    rel_error = max_error / (0.125)  # Max of analytical solution
    
    println("\nMaximum error: $(max_error)")
    println("Relative error: $(100*rel_error)%")
    
    return u_solution, rel_error
end

# Run debugging
if abspath(PROGRAM_FILE) == @__FILE__
    # Step 1: Debug matrix assembly
    A, b, result, error1 = debug_laplacian_assembly()
    
    # Step 2: Analyze matrix entries
    analyze_matrix_entries()
    
    # Step 3: Test simple diffusion
    u_sol, error2 = test_simple_diffusion()
    
    println("\n" * "="^60)
    println("SUMMARY")
    println("="^60)
    println("Laplacian of x² test: $(100*error1)% error")
    println("Simple diffusion test: $(100*error2)% error")
    
    if error1 > 0.01 || error2 > 0.01
        println("\n❌ LAPLACIAN OPERATOR HAS BUGS")
        println("Need to examine the fvm.laplacian implementation in detail")
    else
        println("\n✅ Laplacian operator working correctly")
    end
end