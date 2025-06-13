"""
Test the SIMPLE solver momentum predictor implementation.
Check if the current implicit formulation is working correctly.
"""

using Pkg
Pkg.activate(".")

include("../../src/CFD.jl")
using .CFD

using LinearAlgebra
using Printf
using StaticArrays

println("🧪 TESTING SIMPLE MOMENTUM PREDICTOR")
println("="^50)

# Create small test case
nx, ny, nz = 5, 5, 1
mesh = CFD.Utilities.create_unit_cube_mesh(nx, ny, nz)
num_cells = length(mesh.cells)
num_faces = length(mesh.faces)

println("Mesh: $(num_cells) cells, $(num_faces) faces")

# Physical properties
rho = 1.0  # Simplified for testing
nu = 0.01
mu = rho * nu

# Initialize fields with known solution (Poiseuille flow)
# u(y) = U_max * y(1-y) for flow between parallel plates
U_max = 1.0
U_data = Vector{SVector{3,Float64}}(undef, num_cells)
for i in 1:num_cells
    y = mesh.cells[i].center[2]
    u_x = U_max * 4 * y * (1.0 - y)  # Parabolic profile
    U_data[i] = SVector{3,Float64}(u_x, 0.0, 0.0)
end

# Pressure gradient for Poiseuille flow
# dp/dx = -8*mu*U_max/H^2 where H=1
dp_dx = -8 * mu * U_max
p_data = [dp_dx * mesh.cells[i].center[1] for i in 1:num_cells]

# Boundary conditions
wall_bc = CFD.CFDCore.DirichletBC((x, y, z, t) -> SVector{3,Float64}(0.0, 0.0, 0.0))
inlet_bc = CFD.CFDCore.DirichletBC((x, y, z, t) -> begin
    u_inlet = U_max * 4 * y * (1.0 - y)
    SVector{3,Float64}(u_inlet, 0.0, 0.0)
end)

velocity_bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
    "inlet" => inlet_bc,
    "outlet" => wall_bc,  # Will fix later
    "walls" => wall_bc
)

U_field = CFD.CFDCore.VectorField(:U, mesh, U_data, velocity_bcs)
p_field = CFD.CFDCore.ScalarField(:p, mesh, p_data, Dict{String, CFD.CFDCore.AbstractBoundaryCondition}())

println("\nInitial conditions (Poiseuille flow):")
println("  Max velocity: $(maximum(norm.(U_field.data)))")
println("  Pressure gradient: $(dp_dx)")

# Calculate face fluxes
phi_data = zeros(num_faces)
for face_idx in 1:num_faces
    face = mesh.faces[face_idx]
    
    if face.boundary
        # Use boundary condition
        patch_name = face.center[1] ≈ 0.0 ? "inlet" : 
                    face.center[1] ≈ 1.0 ? "outlet" : "walls"
        
        if haskey(velocity_bcs, patch_name)
            bc = velocity_bcs[patch_name]
            if isa(bc, CFD.CFDCore.DirichletBC)
                face_center = face.center
                bc_velocity = bc.value(face_center[1], face_center[2], face_center[3], 0.0)
                face_area_vector = face.normal * face.area
                phi_data[face_idx] = rho * dot(bc_velocity, face_area_vector)
            end
        end
    else
        # Interpolate from cells
        owner_vel = U_field.data[face.owner]
        neighbor_vel = U_field.data[face.neighbor]
        face_velocity = 0.5 * (owner_vel + neighbor_vel)
        face_area_vector = face.normal * face.area
        phi_data[face_idx] = rho * dot(face_velocity, face_area_vector)
    end
end

phi_field = CFD.CFDCore.ScalarField(:phi, mesh, phi_data, Dict{String, CFD.CFDCore.AbstractBoundaryCondition}())

println("\n🔧 Testing momentum equation assembly:")
println("-"^40)

# Test x-momentum equation
U_x_data = [U_field.data[i][1] for i in 1:num_cells]
U_x_bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}()

for (patch_name, vector_bc) in velocity_bcs
    if isa(vector_bc, CFD.CFDCore.DirichletBC)
        U_x_bcs[patch_name] = CFD.CFDCore.DirichletBC((x, y, z, t) -> vector_bc.value(x, y, z, t)[1])
    end
end

U_x_field = CFD.CFDCore.ScalarField(:Ux, mesh, U_x_data, U_x_bcs)

# Assemble momentum equation terms
println("Assembling convection term...")
A_conv = CFD.Numerics.fvm.div(phi_field, U_x_field)
println("  Convection matrix size: $(size(A_conv.A))")
println("  Convection diagonal range: [$(minimum(diag(A_conv.A))), $(maximum(diag(A_conv.A)))]")

println("\nAssembling diffusion term...")
A_diff = CFD.Numerics.fvm.laplacian(mu, U_x_field)
println("  Diffusion matrix size: $(size(A_diff.A))")
println("  Diffusion diagonal range: [$(minimum(diag(A_diff.A))), $(maximum(diag(A_diff.A)))]")

# Combined momentum matrix
A_momentum = A_conv.A + A_diff.A
b_momentum = A_conv.b + A_diff.b

println("\nCombined momentum equation:")
println("  Total diagonal range: [$(minimum(diag(A_momentum))), $(maximum(diag(A_momentum)))]")

# Add pressure gradient
grad_p = CFD.Numerics.fvc.grad(p_field)
for i in 1:num_cells
    b_momentum[i] -= mesh.cells[i].volume * grad_p.data[i][1]
end

# Check residual of exact solution
residual = A_momentum * U_x_data - b_momentum
max_residual = maximum(abs.(residual))
println("\nResidual of exact Poiseuille solution:")
println("  Max residual: $(max_residual)")
println("  Mean residual: $(sum(abs.(residual))/length(residual))")

if max_residual < 1e-10
    println("  ✅ Momentum equation correctly assembled!")
else
    println("  ⚠️  Large residual - check implementation")
    
    # Debug: check individual terms
    println("\nDebugging momentum balance:")
    conv_contribution = A_conv.A * U_x_data - A_conv.b
    diff_contribution = A_diff.A * U_x_data - A_diff.b
    
    println("  Convection contribution: max = $(maximum(abs.(conv_contribution)))")
    println("  Diffusion contribution: max = $(maximum(abs.(diff_contribution)))")
    println("  Pressure gradient: $(dp_dx)")
end

println("\n" * "="^50)
println("MOMENTUM PREDICTOR TEST COMPLETE")