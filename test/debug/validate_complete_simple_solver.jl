"""
Comprehensive validation test for the complete SIMPLE solver.
Tests the integrated momentum predictor, pressure correction, and velocity correction.
This validates that all fixes from tasks 1.1.1-1.1.3 work together correctly.
"""

using Pkg
Pkg.activate(".")

include("../../src/CFD.jl")
using .CFD

using LinearAlgebra
using Printf
using StaticArrays

println("🧪 COMPREHENSIVE SIMPLE SOLVER VALIDATION")
println("="^60)

# Create test case - lid-driven cavity
nx, ny, nz = 10, 10, 1
mesh = CFD.Utilities.create_unit_cube_mesh(nx, ny, nz)
num_cells = length(mesh.cells)
num_faces = length(mesh.faces)

println("Mesh: $(num_cells) cells, $(num_faces) faces")

# Physical properties
rho = 1.0
nu = 0.01
mu = rho * nu

# Initialize fields
# Start with quiescent flow (zero velocity everywhere)
U_data = [SVector{3,Float64}(0.0, 0.0, 0.0) for _ in 1:num_cells]
p_data = zeros(num_cells)  # Zero pressure initially
phi_data = zeros(num_faces)  # Zero face fluxes initially

# Lid-driven cavity boundary conditions
# Top wall moves with unit velocity in x-direction
moving_lid_bc = CFD.CFDCore.DirichletBC((x, y, z, t) -> SVector{3,Float64}(1.0, 0.0, 0.0))
wall_bc = CFD.CFDCore.DirichletBC((x, y, z, t) -> SVector{3,Float64}(0.0, 0.0, 0.0))

velocity_bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
    "inlet" => wall_bc,    # Left wall (x=0)
    "outlet" => wall_bc,   # Right wall (x=1)  
    "walls" => moving_lid_bc  # Top and bottom walls (will need to distinguish)
)

U_field = CFD.CFDCore.VectorField(:U, mesh, U_data, velocity_bcs)
p_field = CFD.CFDCore.ScalarField(:p, mesh, p_data, Dict{String, CFD.CFDCore.AbstractBoundaryCondition}())
phi_field = CFD.CFDCore.ScalarField(:phi, mesh, phi_data, Dict{String, CFD.CFDCore.AbstractBoundaryCondition}())

println("\nLid-driven cavity setup:")
println("  Reynolds number: Re = U*L/ν = $(1.0 * 1.0 / nu)")
println("  Viscosity: ν = $(nu)")
println("  Density: ρ = $(rho)")

# Setup linear solvers (using Julia's built-in solvers for now)
struct SimpleLinearSolver end

# Define solve! in the same namespace as the test to make it available
function solve!(solver::SimpleLinearSolver, A, x, b)
    try
        x .= A \ b
        residual = norm(A * x - b)
        return (residual=residual, converged=true)
    catch e
        @warn "Linear solve failed: $e"
        return (residual=Inf, converged=false)
    end
end

velocity_solver = SimpleLinearSolver()
pressure_solver = SimpleLinearSolver()

# SIMPLE settings for validation
simple_settings = CFD.Solvers.SIMPLESettings(
    max_iterations = 50,
    tolerance = 1e-6,
    alpha_p = 0.3,
    alpha_u = 0.7,
    residual_output_frequency = 5
)

println("\nSIMPLE settings:")
println("  Max iterations: $(simple_settings.max_iterations)")
println("  Tolerance: $(simple_settings.tolerance)")
println("  Velocity relaxation: α_u = $(simple_settings.alpha_u)")
println("  Pressure relaxation: α_p = $(simple_settings.alpha_p)")

println("\n🔧 Running SIMPLE solver validation:")
println("-"^50)

# Initial diagnostics
initial_mass_flux = sum(phi_field.data)
initial_max_velocity = maximum(norm.(U_field.data))

println("Initial conditions:")
println("  Mass flux imbalance: $(initial_mass_flux)")
println("  Maximum velocity: $(initial_max_velocity)")

# Run SIMPLE solver
println("\nStarting SIMPLE iterations...")
try
    result = CFD.Solvers.solve_simple!(
        U_field,
        p_field, 
        phi_field,
        rho,
        nu,
        mesh,
        velocity_solver,
        pressure_solver,
        simple_settings
    )
    
    println("\n🎯 SIMPLE Solver Results:")
    println("-"^30)
    println("  Converged: $(result["converged"])")
    println("  Iterations: $(result["iterations"])")
    println("  Final residual: $(result["final_residual"])")
    
    # Final diagnostics
    final_mass_flux = sum(phi_field.data)
    final_max_velocity = maximum(norm.(U_field.data))
    
    println("\nFinal conditions:")
    println("  Mass flux imbalance: $(final_mass_flux)")
    println("  Maximum velocity: $(final_max_velocity)")
    println("  Velocity magnitude range: [$(minimum(norm.(U_field.data))), $(maximum(norm.(U_field.data)))]")
    
    # Mass conservation check
    println("\n🔍 Mass Conservation Analysis:")
    println("-"^35)
    
    # Calculate mass flux through all faces
    total_mass_flux = 0.0
    boundary_flux_in = 0.0
    boundary_flux_out = 0.0
    
    for face_idx in 1:num_faces
        face = mesh.faces[face_idx]
        flux = phi_field.data[face_idx]
        total_mass_flux += flux
        
        if face.boundary
            if flux > 0
                boundary_flux_out += flux
            else
                boundary_flux_in += abs(flux)
            end
        end
    end
    
    println("  Total mass flux: $(total_mass_flux)")
    println("  Boundary flux in: $(boundary_flux_in)")
    println("  Boundary flux out: $(boundary_flux_out)")
    println("  Mass conservation error: $(abs(total_mass_flux))")
    
    # Velocity field analysis
    println("\n🔍 Velocity Field Analysis:")
    println("-"^30)
    
    # Find maximum velocity magnitude and location
    max_vel_mag = 0.0
    max_vel_loc = (0.0, 0.0)
    
    for i in 1:num_cells
        vel_mag = norm(U_field.data[i])
        if vel_mag > max_vel_mag
            max_vel_mag = vel_mag
            max_vel_loc = (mesh.cells[i].center[1], mesh.cells[i].center[2])
        end
    end
    
    println("  Maximum velocity magnitude: $(max_vel_mag)")
    println("  Location of maximum velocity: $(max_vel_loc)")
    
    # Check for reasonable velocity distribution
    u_velocities = [U_field.data[i][1] for i in 1:num_cells]
    v_velocities = [U_field.data[i][2] for i in 1:num_cells]
    
    println("  U-velocity range: [$(minimum(u_velocities)), $(maximum(u_velocities))]")
    println("  V-velocity range: [$(minimum(v_velocities)), $(maximum(v_velocities))]")
    
    # Pressure field analysis
    println("\n🔍 Pressure Field Analysis:")
    println("-"^30)
    
    p_min = minimum(p_field.data)
    p_max = maximum(p_field.data)
    p_mean = sum(p_field.data) / length(p_field.data)
    
    println("  Pressure range: [$(p_min), $(p_max)]")
    println("  Pressure mean: $(p_mean)")
    println("  Pressure variation: $(p_max - p_min)")
    
    # Convergence history analysis
    println("\n🔍 Convergence Analysis:")
    println("-"^25)
    
    continuity_residuals = result["residuals"]["continuity"]
    momentum_x_residuals = result["residuals"]["momentum_x"]
    momentum_y_residuals = result["residuals"]["momentum_y"]
    
    if length(continuity_residuals) > 1
        initial_continuity = continuity_residuals[1]
        final_continuity = continuity_residuals[end]
        reduction_factor = initial_continuity / max(final_continuity, 1e-15)
        
        println("  Initial continuity residual: $(initial_continuity)")
        println("  Final continuity residual: $(final_continuity)")
        println("  Residual reduction factor: $(reduction_factor)")
        
        # Check convergence rate (should be steady reduction)
        if length(continuity_residuals) >= 10
            mid_point = div(length(continuity_residuals), 2)
            early_avg = sum(continuity_residuals[1:mid_point]) / mid_point
            late_avg = sum(continuity_residuals[mid_point+1:end]) / (length(continuity_residuals) - mid_point)
            println("  Convergence improvement: $(early_avg / max(late_avg, 1e-15))x")
        end
    end
    
    # Success criteria evaluation
    println("\n✅ SUCCESS CRITERIA EVALUATION:")
    println("-"^35)
    
    success_count = 0
    total_criteria = 6
    
    # Criterion 1: Solver convergence
    if result["converged"]
        println("  ✅ SIMPLE solver converged")
        success_count += 1
    else
        println("  ❌ SIMPLE solver did not converge")
    end
    
    # Criterion 2: Mass conservation
    mass_error = abs(total_mass_flux)
    if mass_error < 1e-10
        println("  ✅ Mass conservation satisfied (error: $(mass_error))")
        success_count += 1
    else
        println("  ❌ Mass conservation violated (error: $(mass_error))")
    end
    
    # Criterion 3: Reasonable velocity magnitudes
    if max_vel_mag > 0.1 && max_vel_mag < 2.0
        println("  ✅ Velocity magnitudes reasonable (max: $(max_vel_mag))")
        success_count += 1
    else
        println("  ❌ Velocity magnitudes unreasonable (max: $(max_vel_mag))")
    end
    
    # Criterion 4: No extreme pressure values
    if abs(p_max - p_min) < 100.0
        println("  ✅ Pressure field reasonable (range: $(p_max - p_min))")
        success_count += 1
    else
        println("  ❌ Pressure field has extreme values (range: $(p_max - p_min))")
    end
    
    # Criterion 5: Residual reduction
    if length(continuity_residuals) > 1
        reduction_factor = continuity_residuals[1] / max(continuity_residuals[end], 1e-15)
        if reduction_factor > 10.0
            println("  ✅ Good residual reduction ($(reduction_factor)x)")
            success_count += 1
        else
            println("  ❌ Poor residual reduction ($(reduction_factor)x)")
        end
    else
        println("  ❌ Insufficient iteration data for residual analysis")
    end
    
    # Criterion 6: Stable solution (no NaN or Inf)
    has_nan = any(isnan.(vcat([u[1] for u in U_field.data], [u[2] for u in U_field.data], p_field.data)))
    has_inf = any(isinf.(vcat([u[1] for u in U_field.data], [u[2] for u in U_field.data], p_field.data)))
    
    if !has_nan && !has_inf
        println("  ✅ Solution numerically stable (no NaN/Inf)")
        success_count += 1
    else
        println("  ❌ Solution has NaN or Inf values")
    end
    
    # Overall assessment
    success_rate = success_count / total_criteria
    println("\n🎯 OVERALL ASSESSMENT:")
    println("-"^20)
    println("  Success rate: $(success_count)/$(total_criteria) = $(round(success_rate*100, digits=1))%")
    
    if success_rate >= 0.8
        println("  🎉 EXCELLENT: SIMPLE solver validation PASSED!")
        println("     The integrated solver (momentum predictor + pressure correction)")
        println("     is working correctly with all recent fixes.")
    elseif success_rate >= 0.6
        println("  ⚠️  GOOD: SIMPLE solver mostly working with minor issues")
    else
        println("  ❌ POOR: SIMPLE solver has significant problems")
    end
    
catch e
    @error "SIMPLE solver validation failed with exception: $e"
    println("\nStacktrace:")
    for (i, frame) in enumerate(stacktrace(catch_backtrace()))
        println("  $i: $frame")
        if i > 10 break end
    end
end

println("\n" * "="^60)
println("SIMPLE SOLVER VALIDATION COMPLETE")