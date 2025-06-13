"""
Deep analysis of momentum matrix assembly and diagonal dominance issues.
Focus on boundary condition contamination and coefficient consistency.
"""

using Pkg
Pkg.activate(".")

include("../../src/CFD.jl")
using .CFD

using LinearAlgebra
using SparseArrays
using Printf
using StaticArrays

println("🔍 MOMENTUM MATRIX ANALYSIS")
println("="^50)

# Create test case
nx, ny, nz = 3, 3, 1
mesh = CFD.Utilities.create_unit_cube_mesh(nx, ny, nz)
num_cells = length(mesh.cells)
num_faces = length(mesh.faces)

println("Mesh: $(num_cells) cells, $(num_faces) faces")

# Physical properties
rho = 1000.0
nu = 1e-3
mu = rho * nu

# Create test fields
U_data = [SVector{3,Float64}(0.001, 0.0, 0.0) for _ in 1:num_cells]

# Boundary conditions
lid_bc = CFD.CFDCore.DirichletBC((x, y, z, t) -> [0.001, 0.0, 0.0])
wall_bc = CFD.CFDCore.DirichletBC((x, y, z, t) -> [0.0, 0.0, 0.0])

velocity_bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
    "inlet" => lid_bc,
    "outlet" => wall_bc,
    "walls" => wall_bc
)

U_field = CFD.CFDCore.VectorField(:U, mesh, U_data, velocity_bcs)

println("\n🔧 INVESTIGATION 1: Momentum Matrix Diagonal Dominance")
println("-"^50)

# Extract x-component for analysis
U_x_data = [U_field.data[i][1] for i in 1:num_cells]
U_x_bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}()

for (patch_name, vector_bc) in U_field.boundary_conditions
    if isa(vector_bc, CFD.CFDCore.DirichletBC)
        U_x_bcs[patch_name] = CFD.CFDCore.DirichletBC((x, y, z, t) -> vector_bc.value(x, y, z, t)[1])
    else
        U_x_bcs[patch_name] = CFD.CFDCore.DirichletBC((x, y, z, t) -> 0.0)
    end
end

U_x_field = CFD.CFDCore.ScalarField(:Ux, mesh, U_x_data, U_x_bcs)

# Calculate face mass fluxes (start with zero for pure diffusion analysis)
face_mass_fluxes = zeros(num_faces)
mass_flux_field = CFD.CFDCore.ScalarField(:mass_flux, mesh, face_mass_fluxes,
                                         Dict{String, CFD.CFDCore.AbstractBoundaryCondition}())

# Analyze pure diffusion matrix first
println("Pure diffusion analysis:")
A_diff = CFD.Numerics.fvm.laplacian(mu, U_x_field)

# Check diagonal dominance
diag_vals = [A_diff.A[i, i] for i in 1:num_cells]
println("  Diagonal range: [$(minimum(diag_vals)), $(maximum(diag_vals))]")

# Check off-diagonal sums
for i in 1:num_cells
    off_diag_sum = 0.0
    for j in 1:num_cells
        if i != j
            off_diag_sum += abs(A_diff.A[i, j])
        end
    end
    
    dominance_ratio = abs(diag_vals[i]) / (off_diag_sum + 1e-15)
    
    if i <= 5  # Print first few cells
        println("  Cell $i: diag=$(diag_vals[i]), off_diag_sum=$(off_diag_sum), ratio=$(dominance_ratio)")
    end
    
    if dominance_ratio < 1.0
        @warn "Cell $i lacks diagonal dominance! Ratio: $(dominance_ratio)"
    end
end

println("\n🔧 INVESTIGATION 2: Boundary Condition Matrix Contamination")
println("-"^50)

# Analyze how boundary conditions affect internal coefficients
println("Boundary condition analysis:")

# Check which cells are affected by boundary conditions
boundary_affected_cells = Set{Int}()

for face_idx in 1:num_faces
    face = mesh.faces[face_idx]
    if face.boundary
        push!(boundary_affected_cells, face.owner)
        
        # Get patch info
        patch_name = mesh.boundary_patches[face.patch_id].name
        println("  Face $face_idx: owner=$(face.owner), patch='$(patch_name)'")
        
        if face_idx <= 10  # Limit output
            # Check boundary condition value
            if haskey(U_x_bcs, patch_name)
                bc = U_x_bcs[patch_name]
                if isa(bc, CFD.CFDCore.DirichletBC)
                    face_center = face.center
                    bc_value = bc.value(face_center[1], face_center[2], face_center[3], 0.0)
                    println("    BC value: $(bc_value)")
                end
            end
        end
    end
end

println("  Boundary-affected cells: $(sort(collect(boundary_affected_cells)))")
println("  Internal cells: $(setdiff(1:num_cells, boundary_affected_cells))")

# Compare diagonal coefficients between boundary and internal cells
boundary_diags = [diag_vals[i] for i in boundary_affected_cells]
internal_cells = setdiff(1:num_cells, boundary_affected_cells)
internal_diags = [diag_vals[i] for i in internal_cells]

if !isempty(internal_diags)
    println("  Boundary cell diagonals: [$(minimum(boundary_diags)), $(maximum(boundary_diags))]")
    println("  Internal cell diagonals: [$(minimum(internal_diags)), $(maximum(internal_diags))]")
    
    boundary_mean = sum(boundary_diags) / length(boundary_diags)
    internal_mean = sum(internal_diags) / length(internal_diags)
    println("  Mean boundary diagonal: $(boundary_mean)")
    println("  Mean internal diagonal: $(internal_mean)")
    
    if abs(boundary_mean - internal_mean) / internal_mean > 0.1
        @warn "Significant difference between boundary and internal cell coefficients!"
    end
end

println("\n🔧 INVESTIGATION 3: Convection Matrix Analysis")
println("-"^50)

# Now add convection with small mass fluxes
println("Adding convection terms:")

# Calculate realistic face mass fluxes
for face_idx in 1:num_faces
    face = mesh.faces[face_idx]
    
    if face.boundary
        # Use boundary condition
        patch_name = mesh.boundary_patches[face.patch_id].name
        if haskey(U_field.boundary_conditions, patch_name)
            bc = U_field.boundary_conditions[patch_name]
            if isa(bc, CFD.CFDCore.DirichletBC)
                face_center = face.center
                bc_velocity = bc.value(face_center[1], face_center[2], face_center[3], 0.0)
                face_area_vector = face.normal * face.area
                face_mass_fluxes[face_idx] = rho * dot(bc_velocity, face_area_vector)
            end
        end
    else
        # Interpolate from cell centers
        owner_vel = U_field.data[face.owner]
        neighbor_vel = U_field.data[face.neighbor]
        face_velocity = 0.5 * (owner_vel + neighbor_vel)
        face_area_vector = face.normal * face.area
        face_mass_fluxes[face_idx] = rho * dot(face_velocity, face_area_vector)
    end
end

mass_flux_field.data .= face_mass_fluxes

println("  Mass flux range: [$(minimum(face_mass_fluxes)), $(maximum(face_mass_fluxes))]")

# Assemble convection matrix
A_conv = CFD.Numerics.fvm.div(mass_flux_field, U_x_field)

# Combined matrix
A_total = A_conv.A + A_diff.A
total_diag_vals = [A_total[i, i] for i in 1:num_cells]

println("  Combined matrix diagonal range: [$(minimum(total_diag_vals)), $(maximum(total_diag_vals))]")

# Check how convection affects diagonal dominance
for i in 1:5  # First few cells
    diff_diag = A_diff.A[i, i]
    conv_diag = A_conv.A[i, i]
    total_diag = total_diag_vals[i]
    
    println("  Cell $i: diff=$(diff_diag), conv=$(conv_diag), total=$(total_diag)")
    
    if abs(conv_diag) > abs(diff_diag)
        @warn "Convection dominates diffusion in cell $i"
    end
end

println("\n🔧 INVESTIGATION 4: Under-relaxation Impact")
println("-"^50)

alpha_U = 0.7
println("Under-relaxation factor: $(alpha_U)")

# Simulate under-relaxation effect on diagonal
A_relaxed = copy(A_total)
for i in 1:num_cells
    A_relaxed[i, i] = A_total[i, i] / alpha_U
end

relaxed_diag_vals = [A_relaxed[i, i] for i in 1:num_cells]
println("  Relaxed diagonal range: [$(minimum(relaxed_diag_vals)), $(maximum(relaxed_diag_vals))]")

# Check if under-relaxation improves diagonal dominance
println("  Under-relaxation effect:")
for i in 1:5
    original_diag = total_diag_vals[i]
    relaxed_diag = relaxed_diag_vals[i]
    improvement = relaxed_diag / original_diag
    println("    Cell $i: $(original_diag) → $(relaxed_diag) (×$(improvement))")
end

println("\n🔧 INVESTIGATION 5: Face Interpolation Consistency")
println("-"^50)

# Check face-to-cell interpolation weights
println("Face interpolation analysis:")

internal_faces = findall(f -> !mesh.faces[f].boundary, 1:num_faces)
println("  Internal faces: $(length(internal_faces))")

for face_idx in internal_faces[1:min(5, end)]  # First few internal faces
    face = mesh.faces[face_idx]
    owner_center = mesh.cells[face.owner].center
    neighbor_center = mesh.cells[face.neighbor].center
    face_center = face.center
    
    # Calculate interpolation weights
    owner_distance = norm(face_center - owner_center)
    neighbor_distance = norm(face_center - neighbor_center)
    total_distance = owner_distance + neighbor_distance
    
    owner_weight = neighbor_distance / total_distance
    neighbor_weight = owner_distance / total_distance
    
    println("  Face $face_idx: owner_weight=$(owner_weight), neighbor_weight=$(neighbor_weight)")
    
    if abs(owner_weight + neighbor_weight - 1.0) > 1e-10
        @error "Interpolation weights don't sum to 1!"
    end
    
    if min(owner_weight, neighbor_weight) < 0.1
        @warn "Highly skewed interpolation weights in face $face_idx"
    end
end

println("\n" * "="^50)
println("MOMENTUM MATRIX ANALYSIS COMPLETE")

println("\n🎯 KEY FINDINGS:")
println("1. Diagonal dominance status")
println("2. Boundary condition contamination level") 
println("3. Convection vs diffusion balance")
println("4. Under-relaxation effectiveness")
println("5. Face interpolation quality")
