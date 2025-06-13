"""
Test pure diffusion case to verify momentum equation assembly.
For 1D diffusion: d²u/dy² = dp/dx / μ
"""

using Pkg
Pkg.activate(".")

include("../../src/CFD.jl")
using .CFD

using LinearAlgebra
using Printf
using StaticArrays

println("🧪 TESTING PURE DIFFUSION MOMENTUM EQUATION")
println("="^50)

# Create small test case
nx, ny, nz = 3, 5, 1  # Coarse in x, fine in y
mesh = CFD.Utilities.create_unit_cube_mesh(nx, ny, nz)
num_cells = length(mesh.cells)

println("Mesh: $(num_cells) cells")

# Physical properties
rho = 1.0
nu = 0.01
mu = rho * nu

# Analytical solution for 1D diffusion: d²u/dy² = dp/dx / μ
# With u(0) = u(1) = 0, gives u(y) = (dp/dx)/(2μ) * y(1-y)
dp_dx = -0.1  # Constant pressure gradient
U_max = -dp_dx / (2 * mu)  # Maximum velocity at y=0.5

# Initialize velocity field with analytical solution
U_data = Vector{SVector{3,Float64}}(undef, num_cells)
for i in 1:num_cells
    y = mesh.cells[i].center[2]
    u_x = U_max * 4 * y * (1.0 - y)  # 4*y*(1-y) gives max=1 at y=0.5
    U_data[i] = SVector{3,Float64}(u_x, 0.0, 0.0)
end

# Constant pressure field (pressure gradient uniform)
p_data = [dp_dx * mesh.cells[i].center[1] for i in 1:num_cells]

# Zero velocity boundary conditions (no-slip walls)
wall_bc = CFD.CFDCore.DirichletBC((x, y, z, t) -> SVector{3,Float64}(0.0, 0.0, 0.0))

velocity_bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
    "inlet" => wall_bc,
    "outlet" => wall_bc,
    "walls" => wall_bc
)

U_field = CFD.CFDCore.VectorField(:U, mesh, U_data, velocity_bcs)
p_field = CFD.CFDCore.ScalarField(:p, mesh, p_data, Dict{String, CFD.CFDCore.AbstractBoundaryCondition}())

println("\nAnalytical solution (1D diffusion):")
println("  Pressure gradient: $(dp_dx)")
println("  Max velocity: $(U_max)")
println("  Actual max velocity: $(maximum(norm.(U_field.data)))")

# Extract x-component for testing
U_x_data = [U_field.data[i][1] for i in 1:num_cells]
U_x_bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}()

for (patch_name, vector_bc) in velocity_bcs
    if isa(vector_bc, CFD.CFDCore.DirichletBC)
        U_x_bcs[patch_name] = CFD.CFDCore.DirichletBC((x, y, z, t) -> vector_bc.value(x, y, z, t)[1])
    end
end

U_x_field = CFD.CFDCore.ScalarField(:Ux, mesh, U_x_data, U_x_bcs)

println("\n🔧 Testing pure diffusion:")
println("-"^30)

# Test diffusion term only (no convection)
A_diff = CFD.Numerics.fvm.laplacian(mu, U_x_field)
println("Diffusion matrix size: $(size(A_diff.A))")

# Add pressure gradient source
grad_p = CFD.Numerics.fvc.grad(p_field)
b_total = copy(A_diff.b)
for i in 1:num_cells
    b_total[i] -= mesh.cells[i].volume * grad_p.data[i][1]
end

# Check residual
residual = A_diff.A * U_x_data - b_total
max_residual = maximum(abs.(residual))
rms_residual = sqrt(sum(residual.^2) / length(residual))

println("\nDiffusion equation residual:")
println("  Max residual: $(max_residual)")
println("  RMS residual: $(rms_residual)")

# For better assessment, check relative to solution magnitude
solution_scale = maximum(abs.(U_x_data))
relative_error = max_residual / solution_scale

println("  Solution scale: $(solution_scale)")
println("  Relative error: $(relative_error)")

if relative_error < 0.05  # 5% tolerance
    println("  ✅ Diffusion equation correctly discretized!")
else
    println("  ⚠️  Significant discretization error")
    
    # Debug: check boundary condition application
    println("\nBoundary analysis:")
    boundary_faces = findall(f -> mesh.faces[f].boundary, 1:length(mesh.faces))
    println("  Number of boundary faces: $(length(boundary_faces))")
    
    # Check if boundaries are affecting interior solution
    interior_cells = findall(i -> begin
        cell_center = mesh.cells[i].center
        # Find cells not on boundaries
        !(cell_center[2] ≈ 0.0 || cell_center[2] ≈ 1.0 || 
          cell_center[1] ≈ 0.0 || cell_center[1] ≈ 1.0)
    end, 1:num_cells)
    
    if !isempty(interior_cells)
        interior_residual = residual[interior_cells]
        max_interior_residual = maximum(abs.(interior_residual))
        println("  Max interior residual: $(max_interior_residual)")
        println("  Interior relative error: $(max_interior_residual/solution_scale)")
    end
end

println("\n" * "="^50)
println("PURE DIFFUSION TEST COMPLETE")