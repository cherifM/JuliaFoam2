#!/usr/bin/env julia

"""
Debug boundary coefficient calculation
Following DEVELOPMENT_RULES.md - complete transparency
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using Printf

function debug_boundary_coeffs()
    """Debug the boundary face coefficient calculation"""
    
    println("="^60)
    println("DEBUGGING BOUNDARY COEFFICIENTS")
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
    
    println("\nMesh information:")
    println("-" ^ 40)
    println("Cell size (dx): ", dx)
    println("Cell centers: ", [cell.center[1] for cell in mesh.cells])
    
    println("\n\nInternal face coefficients:")
    println("-" ^ 40)
    for i in 1:2
        face = faces[i]
        owner_idx = face.owner
        neighbor_idx = face.neighbor
        dist = norm(cells[neighbor_idx].center - cells[owner_idx].center)
        coeff = 1.0 * face.area / dist
        println("Face $i (between cells $owner_idx and $neighbor_idx):")
        println("  Distance between centers: ", dist)
        println("  Coefficient: ", coeff)
        println("  Expected: ", 1/dx, " = ", 1.0/dx)
    end
    
    println("\n\nBoundary face coefficients:")
    println("-" ^ 40)
    
    # Left boundary
    left_face = faces[3]
    owner_idx = left_face.owner
    dist_to_left = norm(left_face.center - cells[owner_idx].center)
    coeff_left = 1.0 * left_face.area / dist_to_left
    
    println("Left boundary face:")
    println("  Face center: ", left_face.center[1])
    println("  Cell center: ", cells[owner_idx].center[1])
    println("  Distance: ", dist_to_left)
    println("  Coefficient: ", coeff_left)
    println("  Expected (2/dx): ", 2/dx)
    
    # Right boundary
    right_face = faces[4]
    owner_idx = right_face.owner
    dist_to_right = norm(right_face.center - cells[owner_idx].center)
    coeff_right = 1.0 * right_face.area / dist_to_right
    
    println("\nRight boundary face:")
    println("  Face center: ", right_face.center[1])
    println("  Cell center: ", cells[owner_idx].center[1])
    println("  Distance: ", dist_to_right)
    println("  Coefficient: ", coeff_right)
    println("  Expected (2/dx): ", 2/dx)
    
    println("\n\nDiagonal assembly:")
    println("-" ^ 40)
    println("Cell 1 diagonal = -(internal_coeff + boundary_coeff)")
    println("                = -(", 1/dx, " + ", coeff_left, ")")
    println("                = ", -(1/dx + coeff_left))
    println("From matrix:    = -9.0")
    
    println("\nCell 2 diagonal = -(left_internal + right_internal)")
    println("                = -(", 1/dx, " + ", 1/dx, ")")
    println("                = ", -(2/dx))
    println("From matrix:    = -6.0")
    
    println("\n\nANALYSIS:")
    println("-" ^ 40)
    println("The boundary coefficient is 2/dx = ", 2/dx)
    println("This is TWICE the internal face coefficient (1/dx)")
    println("This is correct for the half-cell distance at boundaries")
    
    # Test with known solution
    println("\n\nVerification with linear solution T(x) = x:")
    println("-" ^ 40)
    
    T_data = [cell.center[1] for cell in mesh.cells]
    T_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    T_bc["left"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    T_bc["right"] = CFD.CFDCore.DirichletBC((args...) -> 1.0)
    
    T = CFD.CFDCore.ScalarField(:T, mesh, T_data, T_bc, nothing, nothing)
    
    fvm_laplacian = CFD.Numerics.fvm.laplacian(1.0, T)
    
    # For T(x) = x, ∇²T = 0, so -∇²T = 0
    # We should have A*T + b = 0
    residual = fvm_laplacian.A * T_data + fvm_laplacian.b
    
    println("T values: ", T_data)
    println("A*T + b = ", residual)
    println("Expected: [0, 0, 0]")
    println("Max residual: ", maximum(abs.(residual)))
end

# Run debug
if abspath(PROGRAM_FILE) == @__FILE__
    debug_boundary_coeffs()
end