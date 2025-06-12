#!/usr/bin/env julia

# Diagnose and fix FVM matrix assembly issues
using Pkg
Pkg.activate(".")
using CFD
using StaticArrays
using LinearAlgebra
using SparseArrays

println("=== FVM MATRIX ASSEMBLY DIAGNOSIS AND FIXES ===\n")

# ========== DIAGNOSTIC FUNCTIONS ==========

"""
Check if a matrix represents a valid diffusion operator
"""
function check_diffusion_matrix(A::SparseMatrixCSC, name::String="Matrix")
    n = size(A, 1)
    issues = String[]
    
    println("\n=== Checking $name ===")
    
    # 1. Check diagonal elements (should be positive)
    diagonal = diag(A)
    if any(diagonal .<= 0)
        push!(issues, "❌ Non-positive diagonal elements found")
        neg_indices = findall(diagonal .<= 0)
        println("  Negative/zero diagonal at indices: $neg_indices")
    else
        println("  ✅ All diagonal elements are positive")
    end
    
    # 2. Check off-diagonal elements (should be non-positive)
    for i in 1:n, j in 1:n
        if i != j && A[i,j] > 1e-12
            push!(issues, "❌ Positive off-diagonal element at ($i,$j): $(A[i,j])")
            break
        end
    end
    if !any(contains.(issues, "off-diagonal"))
        println("  ✅ All off-diagonal elements are non-positive")
    end
    
    # 3. Check symmetry
    if norm(A - A') > 1e-10
        push!(issues, "❌ Matrix is not symmetric")
        println("  Symmetry error: $(norm(A - A'))")
    else
        println("  ✅ Matrix is symmetric")
    end
    
    # 4. Check row sum (modified for boundary conditions)
    # For pure Neumann, row sums should be 0
    # For Dirichlet, boundary rows will have non-zero sums
    row_sums = A * ones(n)
    internal_rows = findall(abs.(row_sums) .< 1e-10)
    boundary_rows = findall(abs.(row_sums) .>= 1e-10)
    
    println("  Internal rows (zero sum): $(length(internal_rows))")
    println("  Boundary rows (non-zero sum): $(length(boundary_rows))")
    
    # 5. Check diagonal dominance
    is_diag_dominant = true
    for i in 1:n
        row_sum = sum(abs.(A[i,:]))
        off_diag_sum = row_sum - abs(diagonal[i])
        if abs(diagonal[i]) < off_diag_sum
            is_diag_dominant = false
            break
        end
    end
    
    if is_diag_dominant
        println("  ✅ Matrix is diagonally dominant")
    else
        push!(issues, "❌ Matrix is not diagonally dominant")
    end
    
    return issues
end

"""
Trace face processing in Laplacian assembly
"""
function trace_laplacian_assembly(mesh, gamma::Float64=1.0)
    println("\n=== Tracing Laplacian Assembly ===")
    n_cells = length(mesh.cells)
    
    # Track contributions
    diagonal_contribs = zeros(n_cells)
    off_diagonal_contribs = Dict{Tuple{Int,Int}, Float64}()
    
    # Process faces
    internal_count = 0
    boundary_count = 0
    
    for (f_idx, face) in enumerate(mesh.faces)
        if face.neighbor_idx > 0  # Internal face
            internal_count += 1
            
            owner = face.owner_idx
            neighbor = face.neighbor_idx
            
            # Compute coefficient
            d_vec = mesh.cells[neighbor].center - mesh.cells[owner].center
            delta = norm(d_vec)
            ap = gamma * face.mag_Sf / delta
            
            # Track contributions
            diagonal_contribs[owner] += ap
            diagonal_contribs[neighbor] += ap
            
            key_on = (owner, neighbor)
            key_no = (neighbor, owner)
            off_diagonal_contribs[key_on] = get(off_diagonal_contribs, key_on, 0.0) - ap
            off_diagonal_contribs[key_no] = get(off_diagonal_contribs, key_no, 0.0) - ap
            
            if f_idx <= 3
                println("\nInternal face $f_idx:")
                println("  Owner: $owner, Neighbor: $neighbor")
                println("  Distance: $delta")
                println("  Area: $(face.mag_Sf)")
                println("  Coefficient: $ap")
                println("  Normal alignment: $(dot(normalize(face.Sf), normalize(d_vec)))")
            end
            
        else  # Boundary face
            boundary_count += 1
        end
    end
    
    println("\nFace counts:")
    println("  Internal: $internal_count")
    println("  Boundary: $boundary_count")
    
    println("\nDiagonal contributions (first 5):")
    for i in 1:min(5, n_cells)
        println("  Cell $i: $(diagonal_contribs[i])")
    end
    
    return diagonal_contribs, off_diagonal_contribs
end

"""
Compare face connectivity between meshes
"""
function compare_face_connectivity(mesh1, mesh2, name1="Mesh1", name2="Mesh2")
    println("\n=== Comparing Face Connectivity ===")
    
    # Check face normal orientations
    issues1 = 0
    issues2 = 0
    
    for face in mesh1.faces
        if face.neighbor > 0
            d = mesh1.cell_centers[face.neighbor] - mesh1.cell_centers[face.owner]
            if dot(normalize(face.normal), normalize(d)) < 0.5
                issues1 += 1
            end
        end
    end
    
    for face in mesh2.faces  
        if face.neighbor_idx > 0
            d = mesh2.cells[face.neighbor_idx].center - mesh2.cells[face.owner_idx].center
            if dot(normalize(face.Sf), normalize(d)) < 0.5
                issues2 += 1
            end
        end
    end
    
    println("$name1 face orientation issues: $issues1")
    println("$name2 face orientation issues: $issues2")
    
    return issues1, issues2
end

# ========== MAIN TESTING ==========

# Test on 3×3×3 mesh (where issues appear)
println("Testing on 3×3×3 mesh...")

# Include simple FVM
include("src/Numerics/simple_fvm.jl")
using .simple_fvm

# Create meshes
simple_mesh = simple_fvm.create_simple_mesh(3, 3, 3)
sophisticated_mesh = CFD.Utilities.create_unit_cube_mesh(3, 3, 3)

# Compare connectivity
compare_face_connectivity(simple_mesh, sophisticated_mesh, "Simple", "Sophisticated")

# Build Laplacian matrices
println("\n--- Building Laplacian Matrices ---")

# Simple
simple_lap = simple_fvm.simple_laplacian(simple_mesh, 1.0)
simple_issues = check_diffusion_matrix(simple_lap.A, "Simple Laplacian")

# Sophisticated
phi_data = zeros(length(sophisticated_mesh.cells))
bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}()
phi_field = CFD.CFDCore.Field{Float64, 3, typeof(sophisticated_mesh)}(
    :phi, sophisticated_mesh, phi_data, bcs, nothing, nothing
)
sophisticated_lap = CFD.Numerics.fvm.laplacian(1.0, phi_field)
soph_issues = check_diffusion_matrix(sophisticated_lap.A, "Sophisticated Laplacian")

# Trace assembly
diag_contribs, off_diag_contribs = trace_laplacian_assembly(sophisticated_mesh)

# ========== PROPOSED FIX ==========
println("\n\n=== PROPOSED FIX FOR FVM LAPLACIAN ===")

"""
Fixed Laplacian assembly with proper face handling
"""
function fixed_fvm_laplacian(mesh, gamma::Float64, field)
    n_cells = length(mesh.cells)
    
    # Initialize in COO format for easier debugging
    I = Int[]
    J = Int[]
    V = Float64[]
    b = zeros(Float64, n_cells)
    
    println("\nAssembling fixed Laplacian matrix...")
    
    # Process all faces
    for (f_idx, face) in enumerate(mesh.faces)
        if face.neighbor_idx > 0  # Internal face
            owner = face.owner_idx
            neighbor = face.neighbor_idx
            
            # CRITICAL: Ensure consistent orientation
            d_vec = mesh.cells[neighbor].center - mesh.cells[owner].center
            
            # Check face normal alignment
            if dot(normalize(face.Sf), normalize(d_vec)) < 0
                println("⚠️  Face $f_idx has flipped normal!")
                # You could fix it here, but better to fix mesh generation
            end
            
            # Distance and coefficient
            delta = max(norm(d_vec), 1e-12)
            ap = gamma * face.mag_Sf / delta
            
            # Symmetric assembly
            push!(I, owner); push!(J, owner); push!(V, ap)
            push!(I, owner); push!(J, neighbor); push!(V, -ap)
            push!(I, neighbor); push!(J, neighbor); push!(V, ap)
            push!(I, neighbor); push!(J, owner); push!(V, -ap)
            
        else  # Boundary face
            owner = face.owner_idx
            
            # Get boundary condition
            bc = nothing
            for (patch_name, face_indices) in mesh.boundary_faces
                if f_idx in face_indices
                    bc = get(field.boundary_conditions, patch_name, nothing)
                    break
                end
            end
            
            if bc isa CFD.CFDCore.DirichletBC
                # Distance to face
                d_vec = face.center - mesh.cells[owner].center
                delta = max(norm(d_vec), 1e-12)
                ap = gamma * face.mag_Sf / delta
                
                # Add to diagonal
                push!(I, owner); push!(J, owner); push!(V, ap)
                
                # Add to RHS (assuming zero BC for now)
                # b[owner] += ap * bc_value
            end
        end
    end
    
    # Assemble matrix
    A = sparse(I, J, V, n_cells, n_cells)
    
    # Verify properties
    fixed_issues = check_diffusion_matrix(A, "Fixed Laplacian")
    
    return A, b, fixed_issues
end

# Test the fix
A_fixed, b_fixed, fixed_issues = fixed_fvm_laplacian(sophisticated_mesh, 1.0, phi_field)

# ========== SUMMARY ==========
println("\n\n=== SUMMARY OF ISSUES AND FIXES ===")

println("\nIssue Summary:")
println("- Simple implementation: $(length(simple_issues)) issues")
for issue in simple_issues
    println("  $issue")
end

println("\n- Sophisticated implementation: $(length(soph_issues)) issues")
for issue in soph_issues
    println("  $issue")
end

println("\n- Fixed implementation: $(length(fixed_issues)) issues")
for issue in fixed_issues
    println("  $issue")
end

println("\nKey Findings:")
println("1. Face normal orientation is critical for correct matrix assembly")
println("2. Some faces in the sophisticated mesh may have inconsistent normals")
println("3. The matrix must be symmetric for diffusion operators")
println("4. Diagonal elements must be positive for stability")
println("5. Off-diagonal elements must be non-positive for physical consistency")

println("\nRecommended Actions:")
println("1. Fix mesh generation to ensure face.Sf points from owner to neighbor")
println("2. Add validation checks in FVM assembly")
println("3. Ensure boundary condition handling preserves matrix properties")

# Final test: solve a simple problem
println("\n\n=== SOLVING TEST PROBLEM ===")
println("Solving -∇²φ = 1 with zero boundary conditions...")

# Add source
b_test = ones(n_cells)

# Solve with each matrix
if !any(contains.(simple_issues, "singular"))
    phi_simple = simple_lap.A \ (simple_lap.b + b_test)
    println("Simple solution: min = $(minimum(phi_simple)), max = $(maximum(phi_simple))")
end

if !any(contains.(soph_issues, "singular")) 
    phi_soph = sophisticated_lap.A \ (sophisticated_lap.b + b_test)
    println("Sophisticated solution: min = $(minimum(phi_soph)), max = $(maximum(phi_soph))")
end

if !any(contains.(fixed_issues, "singular"))
    phi_fixed = A_fixed \ (b_fixed + b_test)
    println("Fixed solution: min = $(minimum(phi_fixed)), max = $(maximum(phi_fixed))")
end
