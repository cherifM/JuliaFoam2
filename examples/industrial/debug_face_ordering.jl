#!/usr/bin/env julia

"""
Debug face ordering and matrix assembly
Following DEVELOPMENT_RULES.md - complete transparency
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using Printf
using SparseArrays

function debug_face_ordering()
    """Trace through face assembly to understand the issue"""
    
    println("="^60)
    println("FACE ORDERING AND ASSEMBLY DEBUG")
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
    
    # Print face details
    println("\nFace Details:")
    println("-" ^ 40)
    for (i, face) in enumerate(faces)
        println("Face $i:")
        println("  Center: ", face.center[1])
        println("  Owner: ", face.owner)
        println("  Neighbor: ", face.neighbor)
        println("  Boundary: ", face.boundary)
        println("  Normal: ", face.normal)
        println("  Area: ", face.area)
    end
    
    # Print cell-face connectivity
    println("\n\nCell-Face Connectivity:")
    println("-" ^ 40)
    for (i, cell) in enumerate(cells)
        println("Cell $i: faces = ", cell.faces)
    end
    
    # Manually trace the matrix assembly
    println("\n\nManual Matrix Assembly Trace:")
    println("-" ^ 40)
    
    I = Int[]
    J = Int[]
    V = Float64[]
    b = zeros(3)
    
    # Process each face
    for face_idx in 1:length(faces)
        face = faces[face_idx]
        println("\nProcessing Face $face_idx:")
        
        if face.boundary
            println("  Boundary face")
            owner_idx = face.owner
            
            # Find BC
            bc_type = ""
            bc_value = 0.0
            if face_idx in boundaries["left"]
                bc_type = "left"
                bc_value = 0.0
            elseif face_idx in boundaries["right"]
                bc_type = "right"
                bc_value = 1.0
            end
            
            dist_to_face = norm(face.center - cells[owner_idx].center)
            coeff_bc = 1.0 * face.area / dist_to_face
            
            println("  BC type: $bc_type")
            println("  Owner cell: $owner_idx")
            println("  Distance to face: $dist_to_face")
            println("  Coefficient: $coeff_bc")
            println("  BC value: $bc_value")
            
            # Diagonal contribution
            push!(I, owner_idx)
            push!(J, owner_idx)
            push!(V, coeff_bc)
            println("  Added to diagonal A[$owner_idx,$owner_idx] += $coeff_bc")
            
            # Source contribution
            b[owner_idx] += coeff_bc * bc_value
            println("  Added to source b[$owner_idx] += $(coeff_bc * bc_value)")
            
        else
            println("  Internal face")
            owner_idx = face.owner
            neighbor_idx = face.neighbor
            
            dist = norm(cells[neighbor_idx].center - cells[owner_idx].center)
            coeff = 1.0 * face.area / dist
            
            println("  Owner: $owner_idx, Neighbor: $neighbor_idx")
            println("  Distance: $dist")
            println("  Coefficient: $coeff")
            
            # Owner contributions
            push!(I, owner_idx); push!(J, owner_idx); push!(V, coeff)
            push!(I, owner_idx); push!(J, neighbor_idx); push!(V, -coeff)
            println("  Added A[$owner_idx,$owner_idx] += $coeff")
            println("  Added A[$owner_idx,$neighbor_idx] += $(-coeff)")
            
            # Neighbor contributions
            push!(I, neighbor_idx); push!(J, neighbor_idx); push!(V, coeff)
            push!(I, neighbor_idx); push!(J, owner_idx); push!(V, -coeff)
            println("  Added A[$neighbor_idx,$neighbor_idx] += $coeff")
            println("  Added A[$neighbor_idx,$owner_idx] += $(-coeff)")
        end
    end
    
    # Build matrix
    A_manual = sparse(I, J, V, 3, 3)
    
    println("\n\nManually assembled matrix:")
    display(Array(A_manual))
    
    println("\n\nManually assembled source:")
    println(b)
    
    # Compare with actual
    T_data = zeros(3)
    T_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    T_bc["left"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    T_bc["right"] = CFD.CFDCore.DirichletBC((args...) -> 1.0)
    
    T = CFD.CFDCore.ScalarField(:T, mesh, T_data, T_bc, nothing, nothing)
    fvm_laplacian = CFD.Numerics.fvm.laplacian(1.0, T)
    
    println("\n\nActual FVM matrix:")
    display(Array(fvm_laplacian.A))
    
    println("\n\nActual source:")
    println(fvm_laplacian.b)
    
    println("\n\nDifference in matrix:")
    display(Array(A_manual - fvm_laplacian.A))
    
    println("\n\nDifference in source:")
    println(b - fvm_laplacian.b)
end

# Run debug
if abspath(PROGRAM_FILE) == @__FILE__
    debug_face_ordering()
end