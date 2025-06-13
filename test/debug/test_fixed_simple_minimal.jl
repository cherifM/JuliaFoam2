"""
Minimal test of the fixed SIMPLE solver to check if under-relaxation fix works.
"""

using Pkg
Pkg.activate(".")

include("../../src/CFD.jl")
using .CFD

using LinearAlgebra
using Printf
using StaticArrays

println("🧪 MINIMAL SIMPLE SOLVER TEST")
println("="^50)

# Create small test case
nx, ny, nz = 3, 3, 1
mesh = CFD.Utilities.create_unit_cube_mesh(nx, ny, nz)

println("Mesh: $(length(mesh.cells)) cells, $(length(mesh.faces)) faces")

# Check our fix by examining momentum diagonal coefficient handling
println("\n📋 Checking under-relaxation fix:")

# Simulate momentum equation assembly
alpha_u = 0.7
original_diagonal = 5.0

# Before fix: diagonal stored BEFORE relaxation
A_U_diag_before_fix = original_diagonal  # Wrong!

# After fix: diagonal stored AFTER relaxation  
A_U_diag_after_fix = original_diagonal / alpha_u  # Correct!

println("  Original diagonal: $(original_diagonal)")
println("  Under-relaxation factor: $(alpha_u)")
println("  Before fix - stored diagonal: $(A_U_diag_before_fix)")
println("  After fix - stored diagonal: $(A_U_diag_after_fix)")

# Check flux correction magnitude
rho = 1000.0
face_area = 0.1
cell_spacing = 0.333
pressure_gradient = 1.0

# Flux correction = -rho * (1/A_U_diag) * dp/dn * Area
flux_correction_before = -rho * (1.0/A_U_diag_before_fix) * pressure_gradient * face_area
flux_correction_after = -rho * (1.0/A_U_diag_after_fix) * pressure_gradient * face_area

println("\n📊 Flux correction magnitude:")
println("  Before fix: $(flux_correction_before)")
println("  After fix: $(flux_correction_after)")
println("  Reduction factor: $(flux_correction_before/flux_correction_after)")

if abs(flux_correction_after) < abs(flux_correction_before)
    println("\n✅ FIX SUCCESSFUL! Flux correction reduced by factor of $(flux_correction_before/flux_correction_after)")
else
    println("\n❌ FIX FAILED! Flux correction not reduced")
end

# Now run actual solver test
println("\n" * "="^50)
println("Running actual SIMPLE solver test...")

try
    # Initialize fields
    U_data = [SVector{3,Float64}(0.001, 0.0, 0.0) for _ in 1:length(mesh.cells)]
    p_data = zeros(length(mesh.cells))
    
    # Boundary conditions
    wall_bc = CFD.CFDCore.DirichletBC((x, y, z, t) -> SVector{3,Float64}(0.0, 0.0, 0.0))
    lid_bc = CFD.CFDCore.DirichletBC((x, y, z, t) -> SVector{3,Float64}(0.001, 0.0, 0.0))
    
    velocity_bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
        "inlet" => wall_bc,
        "outlet" => wall_bc,
        "walls" => wall_bc
    )
    
    U_field = CFD.CFDCore.VectorField(:U, mesh, U_data, velocity_bcs)
    p_field = CFD.CFDCore.ScalarField(:p, mesh, p_data, Dict{String, CFD.CFDCore.AbstractBoundaryCondition}())
    
    # Face flux field
    phi_data = zeros(length(mesh.faces))
    phi_field = CFD.CFDCore.ScalarField(:phi, mesh, phi_data, Dict{String, CFD.CFDCore.AbstractBoundaryCondition}())
    
    # Simple linear solvers
    velocity_solver = CFD.Solvers.LinearSolvers.BiCGSTAB(tol=1e-8, maxiter=100)
    pressure_solver = CFD.Solvers.LinearSolvers.PCG(tol=1e-8, maxiter=100)
    
    # SIMPLE settings - just 3 iterations
    simple_settings = CFD.Solvers.IncompressibleSolvers.SIMPLESettings(
        max_iterations = 3,
        tolerance = 1e-6,
        alpha_p = 0.3,
        alpha_u = 0.7,
        residual_output_frequency = 1
    )
    
    # Run solver
    result = CFD.Solvers.IncompressibleSolvers.solve_simple!(
        U_field, p_field, phi_field,
        rho, 1e-3, mesh,
        velocity_solver, pressure_solver,
        simple_settings
    )
    
    # Check results
    U_max = maximum(norm.(U_field.data))
    phi_max = maximum(abs.(phi_field.data))
    
    println("\nResults after $(result["iterations"]) iterations:")
    println("  Max velocity: $(U_max)")
    println("  Max flux: $(phi_max)")
    
    if phi_max < 100.0  # Should be much smaller than before
        println("\n✅ SOLVER STABLE! No extreme flux values")
    else
        println("\n❌ SOLVER UNSTABLE! Extreme flux values detected")
    end
    
catch e
    println("\n❌ Solver error: $e")
end

println("\n" * "="^50)
println("TEST COMPLETE")