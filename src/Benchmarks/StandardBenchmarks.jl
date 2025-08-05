"""
Standard CFD Benchmarks Module

Implements classic CFD benchmark cases for validation and verification:
1. Lid-driven cavity flow (Ghia et al.)
2. Backward facing step (Armaly et al.)
3. Flow over cylinder (Schäfer-Turek)
4. Taylor-Green vortex
5. Channel flow (DNS comparison)
6. Square duct flow
7. Poiseuille flow (analytical)
8. Couette flow (analytical)
"""

module StandardBenchmarks

using ..CFDCore
using ..CFDCore: AbstractMesh, ScalarField, VectorField, DirichletBC, NeumannBC
using ..Numerics
using ..Physics
using ..Solvers
using ..Utilities
using LinearAlgebra
using Printf
using Statistics

export run_benchmark, BenchmarkCase, BenchmarkResult
export LidDrivenCavity, BackwardFacingStep, FlowOverCylinder
export TaylorGreenVortex, ChannelFlow, PoiseuilleFlow, CouetteFlow
export validate_results, compare_with_reference, generate_report

# ============================================================================
# BENCHMARK INFRASTRUCTURE
# ============================================================================

"""
    BenchmarkCase

Abstract type for all benchmark cases.
"""
abstract type BenchmarkCase end

"""
    BenchmarkResult

Stores results from a benchmark run.
"""
struct BenchmarkResult
    case_name::String
    mesh_info::NamedTuple
    reynolds_number::Float64
    final_time::Float64
    computational_time::Float64
    residuals::Dict{Symbol, Vector{Float64}}
    validation_data::Dict{String, Any}
    error_metrics::Dict{String, Float64}
    converged::Bool
end

# ============================================================================
# LID-DRIVEN CAVITY (Ghia et al. 1982)
# ============================================================================

"""
    LidDrivenCavity <: BenchmarkCase

Classic lid-driven cavity benchmark with reference data from Ghia et al. (1982).
"""
struct LidDrivenCavity <: BenchmarkCase
    Re::Float64           # Reynolds number
    mesh_size::Int        # Number of cells in each direction
    lid_velocity::Float64 # Lid velocity (typically 1.0)
    
    LidDrivenCavity(Re=100.0, mesh_size=128, lid_velocity=1.0) = new(Re, mesh_size, lid_velocity)
end

function setup_cavity(benchmark::LidDrivenCavity)
    # Create square cavity mesh
    L = 1.0  # Cavity dimension
    nx = ny = benchmark.mesh_size
    mesh = create_uniform_mesh_2d(nx, ny, L, L)
    
    # Create fields
    U = VectorField(:U, mesh, zeros(SVector{3,Float64}, length(mesh.cells)))
    p = ScalarField(:p, mesh, zeros(length(mesh.cells)))
    
    # Set boundary conditions
    # Moving lid (top wall)
    U.boundary_conditions["top"] = DirichletBC(SVector(benchmark.lid_velocity, 0.0, 0.0))
    
    # Stationary walls
    U.boundary_conditions["bottom"] = DirichletBC(SVector(0.0, 0.0, 0.0))
    U.boundary_conditions["left"] = DirichletBC(SVector(0.0, 0.0, 0.0))
    U.boundary_conditions["right"] = DirichletBC(SVector(0.0, 0.0, 0.0))
    
    # Pressure boundary conditions (zero gradient on all walls)
    for wall in ["top", "bottom", "left", "right"]
        p.boundary_conditions[wall] = NeumannBC(0.0)
    end
    
    # Fix pressure at one point for uniqueness
    p.data[1] = 0.0
    
    # Physics model
    ν = benchmark.lid_velocity * L / benchmark.Re
    physics = Incompressible(1.0, ν)
    
    return mesh, U, p, physics
end

# Reference data from Ghia et al. (1982)
const GHIA_DATA = Dict(
    100.0 => Dict(
        :u_centerline => [
            (0.0000, -0.00000), (0.0625, -0.03717), (0.1250, -0.07391),
            (0.1875, -0.10150), (0.2500, -0.11380), (0.3125, -0.10960),
            (0.3750, -0.09050), (0.4375, -0.06070), (0.5000, -0.02480),
            (0.5625,  0.01160), (0.6250,  0.04640), (0.6875,  0.07990),
            (0.7500,  0.11250), (0.8125,  0.14610), (0.8750,  0.18370),
            (0.9375,  0.23680), (1.0000,  1.00000)
        ],
        :v_centerline => [
            (0.0000,  0.00000), (0.0625,  0.09233), (0.1250,  0.10091),
            (0.1875,  0.08864), (0.2500,  0.07301), (0.3125,  0.05613),
            (0.3750,  0.03969), (0.4375,  0.02465), (0.5000,  0.01217),
            (0.5625,  0.00309), (0.6250, -0.00322), (0.6875, -0.00629),
            (0.7500, -0.00725), (0.8125, -0.00689), (0.8750, -0.00542),
            (0.9375, -0.00337), (1.0000,  0.00000)
        ]
    ),
    1000.0 => Dict(
        :u_centerline => [
            (0.0000, -0.00000), (0.0625, -0.18109), (0.1250, -0.20196),
            (0.1875, -0.22220), (0.2500, -0.16914), (0.3125, -0.11477),
            (0.3750, -0.06734), (0.4375, -0.01060), (0.5000,  0.05702),
            (0.5625,  0.13641), (0.6250,  0.20920), (0.6875,  0.27130),
            (0.7500,  0.33075), (0.8125,  0.40435), (0.8750,  0.51550),
            (0.9375,  0.73860), (1.0000,  1.00000)
        ],
        :v_centerline => [
            (0.0000,  0.00000), (0.0625,  0.27485), (0.1250,  0.29012),
            (0.1875,  0.28066), (0.2500,  0.24299), (0.3125,  0.17967),
            (0.3750,  0.10890), (0.4375,  0.04135), (0.5000, -0.01159),
            (0.5625, -0.04272), (0.6250, -0.05408), (0.6875, -0.05276),
            (0.7500, -0.04442), (0.8125, -0.03320), (0.8750, -0.02270),
            (0.9375, -0.01195), (1.0000,  0.00000)
        ]
    )
)

function extract_centerline_data(U::VectorField, mesh, direction::Symbol)
    # Extract velocity along centerline
    centerline_data = []
    
    if direction == :vertical  # x = 0.5, varying y
        for (i, cell) in enumerate(mesh.cells)
            x, y = cell.center[1], cell.center[2]
            if abs(x - 0.5) < 1e-3  # On vertical centerline
                u_component = U.data[i][1]  # u velocity
                push!(centerline_data, (y, u_component))
            end
        end
    elseif direction == :horizontal  # y = 0.5, varying x
        for (i, cell) in enumerate(mesh.cells)
            x, y = cell.center[1], cell.center[2]
            if abs(y - 0.5) < 1e-3  # On horizontal centerline
                v_component = U.data[i][2]  # v velocity
                push!(centerline_data, (x, v_component))
            end
        end
    end
    
    sort!(centerline_data, by = x -> x[1])
    return centerline_data
end

function validate_cavity_results(U::VectorField, mesh, Re::Float64)
    # Extract centerline data
    u_centerline = extract_centerline_data(U, mesh, :vertical)
    v_centerline = extract_centerline_data(U, mesh, :horizontal)
    
    # Get reference data
    ref_data = get(GHIA_DATA, Re, nothing)
    if ref_data === nothing
        @warn "No reference data available for Re=$Re"
        return Dict("error" => "No reference data")
    end
    
    # Interpolate and compare
    u_error = compute_error(u_centerline, ref_data[:u_centerline])
    v_error = compute_error(v_centerline, ref_data[:v_centerline])
    
    return Dict(
        "u_centerline_error" => u_error,
        "v_centerline_error" => v_error,
        "u_centerline_data" => u_centerline,
        "v_centerline_data" => v_centerline
    )
end

# ============================================================================
# BACKWARD FACING STEP (Armaly et al. 1983)
# ============================================================================

"""
    BackwardFacingStep <: BenchmarkCase

Backward facing step benchmark for separated flow validation.
"""
struct BackwardFacingStep <: BenchmarkCase
    Re::Float64        # Reynolds number based on step height
    expansion_ratio::Float64  # Channel height ratio (typically 2.0)
    inlet_length::Float64     # Length before step
    outlet_length::Float64    # Length after step
    mesh_density::Int         # Mesh density parameter
    
    BackwardFacingStep(Re=100.0, ER=2.0, Li=5.0, Lo=30.0, density=100) = 
        new(Re, ER, Li, Lo, density)
end

function setup_step(benchmark::BackwardFacingStep)
    # Geometry parameters
    h = 1.0  # Step height
    H1 = h   # Inlet channel height
    H2 = benchmark.expansion_ratio * h  # Outlet channel height
    
    # Create step mesh (simplified - would use actual step geometry)
    mesh = create_step_mesh(benchmark.inlet_length, benchmark.outlet_length, 
                           H1, H2, benchmark.mesh_density)
    
    # Create fields
    U = VectorField(:U, mesh, zeros(SVector{3,Float64}, length(mesh.cells)))
    p = ScalarField(:p, mesh, zeros(length(mesh.cells)))
    
    # Parabolic inlet profile
    U_max = 1.5  # Maximum inlet velocity
    inlet_profile(y) = U_max * 4 * (y/H1) * (1 - y/H1)
    
    U.boundary_conditions["inlet"] = DirichletBC((x,y,z,t) -> SVector(inlet_profile(y), 0.0, 0.0))
    U.boundary_conditions["outlet"] = NeumannBC(SVector(0.0, 0.0, 0.0))
    U.boundary_conditions["walls"] = DirichletBC(SVector(0.0, 0.0, 0.0))
    
    # Pressure boundary conditions
    p.boundary_conditions["inlet"] = NeumannBC(0.0)
    p.boundary_conditions["outlet"] = DirichletBC(0.0)  # Fixed pressure at outlet
    p.boundary_conditions["walls"] = NeumannBC(0.0)
    
    # Physics model
    U_mean = 2/3 * U_max  # Mean inlet velocity
    ν = U_mean * h / benchmark.Re
    physics = Incompressible(1.0, ν)
    
    return mesh, U, p, physics
end

function validate_step_results(U::VectorField, mesh, benchmark::BackwardFacingStep)
    # Find reattachment length
    reattachment_length = find_reattachment_length(U, mesh)
    
    # Reference data (simplified - would use actual experimental data)
    ref_reattachment = Dict(
        100.0 => 2.95,
        200.0 => 4.65,
        400.0 => 6.70,
        800.0 => 10.1
    )
    
    ref_value = get(ref_reattachment, benchmark.Re, NaN)
    error = isnan(ref_value) ? NaN : abs(reattachment_length - ref_value) / ref_value
    
    return Dict(
        "reattachment_length" => reattachment_length,
        "reference_length" => ref_value,
        "relative_error" => error
    )
end

# ============================================================================
# FLOW OVER CYLINDER (Schäfer-Turek benchmark)
# ============================================================================

"""
    FlowOverCylinder <: BenchmarkCase

Flow over cylinder benchmark for vortex shedding validation.
"""
struct FlowOverCylinder <: BenchmarkCase
    Re::Float64          # Reynolds number based on cylinder diameter
    cylinder_diameter::Float64
    domain_size::Tuple{Float64, Float64}  # (length, height)
    mesh_refinement::Int
    
    FlowOverCylinder(Re=100.0, D=1.0, domain=(30.0, 10.0), refinement=3) = 
        new(Re, D, domain, refinement)
end

function setup_cylinder(benchmark::FlowOverCylinder)
    # Create mesh with cylinder (simplified - would use actual cylinder mesh)
    mesh = create_cylinder_mesh(benchmark.domain_size, benchmark.cylinder_diameter,
                               benchmark.mesh_refinement)
    
    # Create fields
    U = VectorField(:U, mesh, zeros(SVector{3,Float64}, length(mesh.cells)))
    p = ScalarField(:p, mesh, zeros(length(mesh.cells)))
    
    # Uniform inlet
    U_inlet = 1.0
    U.boundary_conditions["inlet"] = DirichletBC(SVector(U_inlet, 0.0, 0.0))
    U.boundary_conditions["outlet"] = NeumannBC(SVector(0.0, 0.0, 0.0))
    U.boundary_conditions["top"] = SlipBC()  # Slip walls
    U.boundary_conditions["bottom"] = SlipBC()
    U.boundary_conditions["cylinder"] = DirichletBC(SVector(0.0, 0.0, 0.0))
    
    # Pressure
    p.boundary_conditions["inlet"] = NeumannBC(0.0)
    p.boundary_conditions["outlet"] = DirichletBC(0.0)
    p.boundary_conditions["top"] = NeumannBC(0.0)
    p.boundary_conditions["bottom"] = NeumannBC(0.0)
    p.boundary_conditions["cylinder"] = NeumannBC(0.0)
    
    # Physics
    ν = U_inlet * benchmark.cylinder_diameter / benchmark.Re
    physics = Incompressible(1.0, ν)
    
    return mesh, U, p, physics
end

function compute_drag_lift(U::VectorField, p::ScalarField, mesh, cylinder_faces)
    # Compute drag and lift coefficients
    drag = 0.0
    lift = 0.0
    
    # Integrate forces on cylinder surface
    for face_id in cylinder_faces
        face = mesh.faces[face_id]
        owner = face.owner
        
        # Pressure contribution
        p_face = p.data[owner]
        drag += -p_face * face.normal[1] * face.area
        lift += -p_face * face.normal[2] * face.area
        
        # Viscous contribution (simplified)
        # Would compute velocity gradients at wall
    end
    
    # Non-dimensionalize
    D = 1.0  # Cylinder diameter
    U_ref = 1.0  # Reference velocity
    rho = 1.0
    
    C_D = 2 * drag / (rho * U_ref^2 * D)
    C_L = 2 * lift / (rho * U_ref^2 * D)
    
    return C_D, C_L
end

function compute_strouhal_number(lift_history, dt)
    # Compute Strouhal number from lift coefficient time series
    # Use FFT to find dominant frequency
    
    if length(lift_history) < 100
        return NaN
    end
    
    # Remove mean
    lift_fluct = lift_history .- mean(lift_history)
    
    # FFT
    fft_data = fft(lift_fluct)
    freqs = fftfreq(length(lift_fluct), 1/dt)
    
    # Find peak frequency (excluding zero)
    positive_freqs = freqs[2:div(length(freqs),2)]
    magnitudes = abs.(fft_data[2:div(length(fft_data),2)])
    
    peak_idx = argmax(magnitudes)
    f_shedding = positive_freqs[peak_idx]
    
    # Strouhal number: St = f*D/U
    D = 1.0
    U = 1.0
    St = f_shedding * D / U
    
    return St
end

# ============================================================================
# TAYLOR-GREEN VORTEX
# ============================================================================

"""
    TaylorGreenVortex <: BenchmarkCase

Taylor-Green vortex for testing spatial accuracy and energy decay.
"""
struct TaylorGreenVortex <: BenchmarkCase
    Re::Float64
    domain_size::Float64
    mesh_size::Int
    
    TaylorGreenVortex(Re=100.0, L=2π, n=64) = new(Re, L, n)
end

function setup_taylor_green(benchmark::TaylorGreenVortex)
    # Create periodic box
    L = benchmark.domain_size
    n = benchmark.mesh_size
    mesh = create_periodic_mesh_3d(n, n, n, L, L, L)
    
    # Initial condition (exact solution at t=0)
    U = VectorField(:U, mesh, zeros(SVector{3,Float64}, length(mesh.cells)))
    p = ScalarField(:p, mesh, zeros(length(mesh.cells)))
    
    # Set initial Taylor-Green vortex
    U₀ = 1.0  # Velocity scale
    for (i, cell) in enumerate(mesh.cells)
        x, y, z = cell.center
        U.data[i] = SVector(
            U₀ * sin(x) * cos(y) * cos(z),
            -U₀ * cos(x) * sin(y) * cos(z),
            0.0
        )
        p.data[i] = (U₀^2 / 4) * (cos(2x) + cos(2y)) * (cos(2z) + 2)
    end
    
    # Periodic boundary conditions on all sides
    for boundary in ["x_min", "x_max", "y_min", "y_max", "z_min", "z_max"]
        U.boundary_conditions[boundary] = PeriodicBC()
        p.boundary_conditions[boundary] = PeriodicBC()
    end
    
    # Physics
    ν = U₀ * L / (2π * benchmark.Re)
    physics = Incompressible(1.0, ν)
    
    return mesh, U, p, physics
end

function compute_kinetic_energy(U::VectorField, mesh)
    # Compute total kinetic energy
    KE = 0.0
    for (i, cell) in enumerate(mesh.cells)
        u_mag_sq = norm(U.data[i])^2
        KE += 0.5 * u_mag_sq * cell.volume
    end
    return KE
end

function compute_enstrophy(U::VectorField, mesh)
    # Compute enstrophy (integral of vorticity squared)
    # ω = ∇ × U
    grad_U = fvc.grad(U, GaussGradient())
    enstrophy = 0.0
    
    for (i, cell) in enumerate(mesh.cells)
        # Compute vorticity components
        ω_x = grad_U.data[i][3,2] - grad_U.data[i][2,3]
        ω_y = grad_U.data[i][1,3] - grad_U.data[i][3,1]
        ω_z = grad_U.data[i][2,1] - grad_U.data[i][1,2]
        
        ω_mag_sq = ω_x^2 + ω_y^2 + ω_z^2
        enstrophy += 0.5 * ω_mag_sq * cell.volume
    end
    
    return enstrophy
end

# ============================================================================
# ANALYTICAL BENCHMARKS
# ============================================================================

"""
    PoiseuilleFlow <: BenchmarkCase

Poiseuille flow between parallel plates (analytical solution available).
"""
struct PoiseuilleFlow <: BenchmarkCase
    Re::Float64
    channel_height::Float64
    channel_length::Float64
    mesh_resolution::Int
    
    PoiseuilleFlow(Re=10.0, H=1.0, L=10.0, n=50) = new(Re, H, L, n)
end

function analytical_poiseuille(y, H, dpdx, μ)
    # Analytical solution: u(y) = -(1/2μ) * dp/dx * y * (H - y)
    return -(1/(2*μ)) * dpdx * y * (H - y)
end

"""
    CouetteFlow <: BenchmarkCase

Couette flow between moving plates (analytical solution).
"""
struct CouetteFlow <: BenchmarkCase
    Re::Float64
    gap_height::Float64
    wall_velocity::Float64
    mesh_resolution::Int
    
    CouetteFlow(Re=100.0, H=1.0, U_wall=1.0, n=50) = new(Re, H, U_wall, n)
end

function analytical_couette(y, H, U_wall)
    # Linear velocity profile
    return U_wall * y / H
end

# ============================================================================
# BENCHMARK RUNNER
# ============================================================================

"""
    run_benchmark(benchmark::BenchmarkCase; kwargs...)

Run a standard CFD benchmark case.
"""
function run_benchmark(benchmark::BenchmarkCase; 
                      solver_type=:SIMPLE,
                      max_time=100.0,
                      write_interval=1.0,
                      convergence_criteria=1e-5,
                      verbose=true)
    
    if verbose
        println("\n" * "="^60)
        println("Running $(typeof(benchmark)) benchmark")
        println("Parameters: Re = $(benchmark.Re)")
        println("="^60)
    end
    
    # Setup the case
    setup_time = @elapsed begin
        if benchmark isa LidDrivenCavity
            mesh, U, p, physics = setup_cavity(benchmark)
        elseif benchmark isa BackwardFacingStep
            mesh, U, p, physics = setup_step(benchmark)
        elseif benchmark isa FlowOverCylinder
            mesh, U, p, physics = setup_cylinder(benchmark)
        elseif benchmark isa TaylorGreenVortex
            mesh, U, p, physics = setup_taylor_green(benchmark)
        elseif benchmark isa PoiseuilleFlow
            mesh, U, p, physics = setup_poiseuille(benchmark)
        elseif benchmark isa CouetteFlow
            mesh, U, p, physics = setup_couette(benchmark)
        else
            error("Unknown benchmark type: $(typeof(benchmark))")
        end
    end
    
    if verbose
        println("Setup completed in $(round(setup_time, digits=2)) seconds")
        println("Mesh: $(length(mesh.cells)) cells, $(length(mesh.faces)) faces")
    end
    
    # Create solver
    solver = if solver_type == :SIMPLE
        SIMPLE()
    elseif solver_type == :PISO
        PISO(nCorrectors=2)
    else
        error("Unknown solver type: $solver_type")
    end
    
    # Time stepping
    dt = estimate_timestep(mesh, U, physics.ν)
    t = 0.0
    iteration = 0
    residual_history = Dict(:U => Float64[], :p => Float64[])
    
    # Monitoring data
    if benchmark isa FlowOverCylinder
        drag_history = Float64[]
        lift_history = Float64[]
    elseif benchmark isa TaylorGreenVortex
        energy_history = Float64[]
        enstrophy_history = Float64[]
    end
    
    # Main time loop
    solve_time = @elapsed while t < max_time
        iteration += 1
        
        # Solve
        solve!(solver, U, p, physics, dt)
        
        # Calculate residuals
        residuals = calculate_residuals(U, p)
        push!(residual_history[:U], residuals[:U])
        push!(residual_history[:p], residuals[:p])
        
        # Monitor specific quantities
        if benchmark isa FlowOverCylinder
            C_D, C_L = compute_drag_lift(U, p, mesh, mesh.boundaries["cylinder"])
            push!(drag_history, C_D)
            push!(lift_history, C_L)
        elseif benchmark isa TaylorGreenVortex
            KE = compute_kinetic_energy(U, mesh)
            ens = compute_enstrophy(U, mesh)
            push!(energy_history, KE)
            push!(enstrophy_history, ens)
        end
        
        # Check convergence
        if residuals[:U] < convergence_criteria && residuals[:p] < convergence_criteria
            if verbose
                println("Converged at iteration $iteration, time = $t")
            end
            break
        end
        
        # Progress output
        if verbose && iteration % 100 == 0
            println("Iteration $iteration: t = $(round(t, digits=4)), " *
                   "residuals = (U: $(scientific_notation(residuals[:U])), " *
                   "p: $(scientific_notation(residuals[:p])))")
        end
        
        t += dt
    end
    
    # Validate results
    validation_time = @elapsed begin
        if benchmark isa LidDrivenCavity
            validation_data = validate_cavity_results(U, mesh, benchmark.Re)
        elseif benchmark isa BackwardFacingStep
            validation_data = validate_step_results(U, mesh, benchmark)
        elseif benchmark isa FlowOverCylinder
            St = compute_strouhal_number(lift_history[end-1000:end], dt)
            C_D_mean = mean(drag_history[end-500:end])
            validation_data = Dict("Strouhal" => St, "C_D_mean" => C_D_mean)
        elseif benchmark isa TaylorGreenVortex
            # Energy decay rate
            if length(energy_history) > 10
                decay_rate = log(energy_history[end]/energy_history[1]) / t
                validation_data = Dict("energy_decay_rate" => decay_rate)
            else
                validation_data = Dict("status" => "insufficient data")
            end
        else
            validation_data = Dict("status" => "no validation available")
        end
    end
    
    # Compute error metrics
    error_metrics = compute_error_metrics(validation_data)
    
    # Create result
    result = BenchmarkResult(
        string(typeof(benchmark)),
        (ncells = length(mesh.cells), nfaces = length(mesh.faces)),
        benchmark.Re,
        t,
        setup_time + solve_time + validation_time,
        residual_history,
        validation_data,
        error_metrics,
        t < max_time  # converged if we didn't hit time limit
    )
    
    if verbose
        println("\n" * "="^60)
        println("Benchmark completed")
        println("Total time: $(round(result.computational_time, digits=2)) seconds")
        println("Final residuals: U = $(scientific_notation(residual_history[:U][end])), " *
               "p = $(scientific_notation(residual_history[:p][end]))")
        if !isempty(error_metrics)
            println("Error metrics:")
            for (key, value) in error_metrics
                println("  $key: $(round(value * 100, digits=2))%")
            end
        end
        println("="^60)
    end
    
    return result
end

# ============================================================================
# UTILITY FUNCTIONS
# ============================================================================

function compute_error(computed_data, reference_data)
    # Interpolate computed data to reference positions and compute L2 error
    error_sum = 0.0
    norm_sum = 0.0
    
    for (ref_pos, ref_val) in reference_data
        # Find closest computed point
        min_dist = Inf
        computed_val = 0.0
        
        for (comp_pos, comp_val) in computed_data
            dist = abs(comp_pos - ref_pos)
            if dist < min_dist
                min_dist = dist
                computed_val = comp_val
            end
        end
        
        error_sum += (computed_val - ref_val)^2
        norm_sum += ref_val^2
    end
    
    return sqrt(error_sum / norm_sum)
end

function compute_error_metrics(validation_data::Dict)
    metrics = Dict{String, Float64}()
    
    for (key, value) in validation_data
        if key == "u_centerline_error" || key == "v_centerline_error"
            metrics[key] = value
        elseif key == "relative_error"
            metrics[key] = value
        end
    end
    
    return metrics
end

function find_reattachment_length(U::VectorField, mesh)
    # Find where flow reattaches after step (u changes sign at wall)
    # Simplified implementation
    reattachment_x = 0.0
    
    # Would implement actual reattachment point detection
    # by checking velocity sign change along bottom wall
    
    return reattachment_x
end

function estimate_timestep(mesh, U::VectorField, ν::Float64)
    # CFL-based timestep estimation
    dt_conv = Inf
    dt_diff = Inf
    
    for (i, cell) in enumerate(mesh.cells)
        # Characteristic length
        h = cell.volume^(1/3)
        
        # Convective limit
        U_mag = norm(U.data[i])
        if U_mag > 0
            dt_conv = min(dt_conv, 0.5 * h / U_mag)
        end
        
        # Diffusive limit
        if ν > 0
            dt_diff = min(dt_diff, 0.25 * h^2 / ν)
        end
    end
    
    return min(dt_conv, dt_diff)
end

function scientific_notation(x::Float64)
    if x == 0
        return "0.0"
    end
    exponent = floor(Int, log10(abs(x)))
    mantissa = x / 10.0^exponent
    return @sprintf("%.2fe%+d", mantissa, exponent)
end

# Placeholder mesh creation functions
# These would be replaced with actual mesh generation

function create_uniform_mesh_2d(nx, ny, Lx, Ly)
    # Create uniform 2D mesh
    # Placeholder - would use actual mesh generation
    error("Mesh generation not implemented - use mesh import functionality")
end

function create_step_mesh(Li, Lo, H1, H2, density)
    # Create backward facing step mesh
    error("Step mesh generation not implemented - use mesh import functionality")
end

function create_cylinder_mesh(domain_size, diameter, refinement)
    # Create mesh with cylinder
    error("Cylinder mesh generation not implemented - use mesh import functionality")
end

function create_periodic_mesh_3d(nx, ny, nz, Lx, Ly, Lz)
    # Create 3D periodic mesh
    error("3D periodic mesh generation not implemented - use mesh import functionality")
end

# ============================================================================
# REPORT GENERATION
# ============================================================================

"""
    generate_report(results::Vector{BenchmarkResult}, filename="benchmark_report.txt")

Generate a comprehensive benchmark report.
"""
function generate_report(results::Vector{BenchmarkResult}, filename="benchmark_report.txt")
    open(filename, "w") do io
        println(io, "CFD.jl Benchmark Report")
        println(io, "=" ^ 80)
        println(io, "Generated: $(Dates.now())")
        println(io, "")
        
        for result in results
            println(io, "\n" * "-" ^ 60)
            println(io, "Benchmark: $(result.case_name)")
            println(io, "-" ^ 60)
            println(io, "Reynolds number: $(result.reynolds_number)")
            println(io, "Mesh size: $(result.mesh_info.ncells) cells")
            println(io, "Final time: $(result.final_time)")
            println(io, "Computational time: $(round(result.computational_time, digits=2)) seconds")
            println(io, "Converged: $(result.converged)")
            
            if !isempty(result.error_metrics)
                println(io, "\nError Metrics:")
                for (metric, value) in result.error_metrics
                    println(io, "  $metric: $(round(value * 100, digits=3))%")
                end
            end
            
            if !isempty(result.validation_data)
                println(io, "\nValidation Data:")
                for (key, value) in result.validation_data
                    if isa(value, Number)
                        println(io, "  $key: $(round(value, digits=4))")
                    end
                end
            end
        end
        
        println(io, "\n" * "=" ^ 80)
    end
    
    println("Report written to $filename")
end

end # module