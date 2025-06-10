#!/usr/bin/env julia

"""
Test Laplacian on progressively refined meshes to verify convergence
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using Printf

function test_laplacian_convergence()
    println("="^60)
    println("LAPLACIAN CONVERGENCE TEST")
    println("="^60)
    
    mesh_sizes = [2, 4, 8, 16]
    errors = Float64[]
    
    for n in mesh_sizes
        println("\nTesting $(n)x$(n) mesh:")
        
        # Create mesh
        L = 1.0
        dx = L / n
        dy = L / n
        
        # Create nodes
        nodes = CFD.CFDCore.Node{Float64,2}[]
        node_id = 0
        for j in 0:(n), i in 0:(n)
            node_id += 1
            x, y = i*dx, j*dy
            push!(nodes, CFD.CFDCore.Node(node_id, SVector(x, y), false))
        end
        
        # Create cells
        cells = CFD.CFDCore.Cell{Float64,2}[]
        for j in 1:n, i in 1:n
            cell_id = (j-1)*n + i
            cell_center = SVector((i-0.5)*dx, (j-0.5)*dy)
            cell_volume = dx * dy
            push!(cells, CFD.CFDCore.Cell(cell_id, Int[], Int[], cell_center, cell_volume))
        end
        
        # Create faces
        faces = CFD.CFDCore.Face{Float64,2}[]
        boundaries = Dict{String,Vector{Int}}("walls" => Int[])
        face_id = 0
        
        # Internal horizontal faces
        for j in 1:(n-1), i in 1:n
            face_id += 1
            face_center = SVector((i-0.5)*dx, j*dy)
            owner = (j-1)*n + i     # Lower cell
            neighbor = j*n + i      # Upper cell
            
            push!(faces, CFD.CFDCore.Face(
                face_id, Int[], face_center, dx, SVector(0.0, 1.0),
                owner, neighbor, false
            ))
            push!(cells[owner].faces, face_id)
            push!(cells[neighbor].faces, face_id)
        end
        
        # Internal vertical faces
        for j in 1:n, i in 1:(n-1)
            face_id += 1
            face_center = SVector(i*dx, (j-0.5)*dy)
            owner = (j-1)*n + i     # Left cell
            neighbor = (j-1)*n + i + 1  # Right cell
            
            push!(faces, CFD.CFDCore.Face(
                face_id, Int[], face_center, dy, SVector(1.0, 0.0),
                owner, neighbor, false
            ))
            push!(cells[owner].faces, face_id)
            push!(cells[neighbor].faces, face_id)
        end
        
        # Boundary faces (bottom, top, left, right)
        # Bottom
        for i in 1:n
            face_id += 1
            face_center = SVector((i-0.5)*dx, 0.0)
            owner = i
            push!(faces, CFD.CFDCore.Face(
                face_id, Int[], face_center, dx, SVector(0.0, -1.0),
                owner, -1, true
            ))
            push!(cells[owner].faces, face_id)
            push!(boundaries["walls"], face_id)
        end
        
        # Top
        for i in 1:n
            face_id += 1
            face_center = SVector((i-0.5)*dx, L)
            owner = (n-1)*n + i
            push!(faces, CFD.CFDCore.Face(
                face_id, Int[], face_center, dx, SVector(0.0, 1.0),
                owner, -1, true
            ))
            push!(cells[owner].faces, face_id)
            push!(boundaries["walls"], face_id)
        end
        
        # Left
        for j in 1:n
            face_id += 1
            face_center = SVector(0.0, (j-0.5)*dy)
            owner = (j-1)*n + 1
            push!(faces, CFD.CFDCore.Face(
                face_id, Int[], face_center, dy, SVector(-1.0, 0.0),
                owner, -1, true
            ))
            push!(cells[owner].faces, face_id)
            push!(boundaries["walls"], face_id)
        end
        
        # Right
        for j in 1:n
            face_id += 1
            face_center = SVector(L, (j-0.5)*dy)
            owner = (j-1)*n + n
            push!(faces, CFD.CFDCore.Face(
                face_id, Int[], face_center, dy, SVector(1.0, 0.0),
                owner, -1, true
            ))
            push!(cells[owner].faces, face_id)
            push!(boundaries["walls"], face_id)
        end
        
        # Create mesh
        cell_to_cell = [Int[] for _ in cells]
        face_to_cell = [(f.owner, f.boundary ? -1 : f.neighbor) for f in faces]
        bbox = (SVector(0.0, 0.0), SVector(L, L))
        
        mesh = CFD.CFDCore.UnstructuredMesh(
            nodes, faces, cells, boundaries,
            cell_to_cell, face_to_cell, bbox
        )
        
        # Test u(x,y) = x² + y²
        u_data = [sum(cell.center .^ 2) for cell in mesh.cells]
        u_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
        u_bc["walls"] = CFD.CFDCore.DirichletBC((args...) -> sum(args[1:2] .^ 2))
        
        u = CFD.CFDCore.ScalarField(:u, mesh, u_data, u_bc, nothing, nothing)
        
        # Apply Laplacian
        fvm_result = CFD.Numerics.fvm.laplacian(1.0, u)
        result = fvm_result.A * u_data + fvm_result.b
        
        # Calculate error
        expected = -4.0 * ones(length(cells))
        error = norm(result - expected) / norm(expected)
        push!(errors, error)
        
        println("  Cells: $(length(cells))")
        println("  dx = dy = $(@sprintf("%.4f", dx))")
        println("  L2 error: $(@sprintf("%.2e", error))")
        
        # Show a few sample values for the finest mesh
        if n == mesh_sizes[end]
            println("  Sample results (finest mesh):")
            n_samples = min(5, length(cells))
            for i in 1:n_samples
                x, y = cells[i].center
                println("    Cell $i: ($(@sprintf("%.3f", x)), $(@sprintf("%.3f", y))) → -∇²u = $(@sprintf("%.3f", result[i])), expected = -4.0")
            end
        end
    end
    
    # Analyze convergence
    println("\n" * "="^60)
    println("CONVERGENCE ANALYSIS")
    println("="^60)
    
    println("Mesh size | L2 error | Convergence rate")
    println("-" ^ 40)
    for (i, (n, error)) in enumerate(zip(mesh_sizes, errors))
        if i > 1
            rate = log(errors[i-1] / error) / log(2.0)  # Assuming doubling resolution
            println("$(n)x$(n)      | $(@sprintf("%.2e", error)) | $(@sprintf("%.2f", rate))")
        else
            println("$(n)x$(n)      | $(@sprintf("%.2e", error)) | ---")
        end
    end
    
    # Check if convergence is reasonable (should be O(h²) for Laplacian)
    if length(errors) >= 2
        final_rate = log(errors[end-1] / errors[end]) / log(2.0)
        println("\nFinal convergence rate: $(@sprintf("%.2f", final_rate))")
        if final_rate > 1.5
            println("✅ Good convergence (approaching O(h²))")
            return true
        else
            println("⚠ Poor convergence - may indicate implementation issues")
            return false
        end
    end
    
    return false
end

# Run the test
if abspath(PROGRAM_FILE) == @__FILE__
    success = test_laplacian_convergence()
    if success
        println("\n✅ Laplacian operator shows proper convergence!")
    else
        println("\n❌ Laplacian operator convergence issues detected!")
    end
end