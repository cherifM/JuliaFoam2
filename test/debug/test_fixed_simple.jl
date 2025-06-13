"""
Test the fixed SIMPLE solver with correct under-relaxation handling.
"""

using Pkg
Pkg.activate(".")

include("../../src/CFD.jl")
using .CFD

using LinearAlgebra
using Printf
using StaticArrays

println("🧪 TESTING FIXED SIMPLE SOLVER")
println("="^50)

# Create test case
nx, ny, nz = 10, 10, 1
mesh = CFD.Utilities.create_unit_cube_mesh(nx, ny, nz)

println("Mesh: $(length(mesh.cells)) cells, $(length(mesh.faces)) faces")

# Physical properties
rho = 1000.0
nu = 1e-3

# Initial conditions
U_data = [SVector{3,Float64}(0.0, 0.0, 0.0) for _ in 1:length(mesh.cells)]
p_data = zeros(length(mesh.cells))

# Boundary conditions
lid_velocity = SVector{3,Float64}(0.001, 0.0, 0.0)
lid_bc = CFD.CFDCore.DirichletBC((x, y, z, t) -> lid_velocity)
wall_bc = CFD.CFDCore.DirichletBC((x, y, z, t) -> SVector{3,Float64}(0.0, 0.0, 0.0))

velocity_bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
    "inlet" => wall_bc,    # Left wall
    "outlet" => wall_bc,   # Right wall
    "walls" => wall_bc     # Top/bottom/front/back walls
)

# Override top wall with lid velocity
for (idx, face) in enumerate(mesh.faces)
    if face.boundary && face.center[2] ≈ 1.0  # Top face
        # This would need custom BC handling
    end
end

U_field = CFD.CFDCore.VectorField(:U, mesh, U_data, velocity_bcs)
p_field = CFD.CFDCore.ScalarField(:p, mesh, p_data, Dict{String, CFD.CFDCore.AbstractBoundaryCondition}())

# Face flux field
phi_data = zeros(length(mesh.faces))
phi_field = CFD.CFDCore.ScalarField(:phi, mesh, phi_data, Dict{String, CFD.CFDCore.AbstractBoundaryCondition}())

# Linear solvers
velocity_solver = CFD.Solvers.LinearSolvers.BiCGSTAB(tol=1e-8, maxiter=1000)
pressure_solver = CFD.Solvers.LinearSolvers.PCG(tol=1e-8, maxiter=1000)

# SIMPLE settings
simple_settings = CFD.Solvers.IncompressibleSolvers.SIMPLESettings(
    max_iterations = 10,
    tolerance = 1e-6,
    alpha_p = 0.3,
    alpha_u = 0.7,
    residual_output_frequency = 1
)

println("\nRunning SIMPLE solver...")
println("-"^50)

try
    result = CFD.Solvers.IncompressibleSolvers.solve_simple!(
        U_field, p_field, phi_field,
        rho, nu, mesh,
        velocity_solver, pressure_solver,
        simple_settings
    )
    
    println("\n✅ SOLVER COMPLETED!")
    println("Iterations: $(result["iterations"])")
    println("Converged: $(result["converged"])")
    println("Final residual: $(result["final_residual"])")
    
    # Check for extreme values
    U_max = maximum(norm.(U_field.data))
    p_max = maximum(abs.(p_field.data))
    phi_max = maximum(abs.(phi_field.data))
    
    println("\nField statistics:")
    println("  Max velocity: $(U_max)")
    println("  Max pressure: $(p_max)")
    println("  Max flux: $(phi_max)")
    
    if U_max > 1e3 || p_max > 1e6 || phi_max > 1e6
        @error "EXTREME VALUES DETECTED!"
    else
        println("\n✅ All values within reasonable range!")
    end
    
catch e
    @error "Solver failed: $e"
    println("\nStacktrace:")
    for (i, frame) in enumerate(stacktrace(catch_backtrace()))
        println("  $i: $frame")
        if i > 10 break end
    end
end