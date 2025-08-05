"""
Time Integration Module for CFD.jl

Provides various time integration schemes for transient CFD simulations:
- Explicit schemes: Forward Euler, RK2, RK4
- Implicit schemes: Backward Euler, Crank-Nicolson, BDF2
- Adaptive time stepping with CFL control
- Time step stability analysis
"""

module TimeIntegration

using ..CFDCore
using ..CFDCore: AbstractMesh, ScalarField, VectorField, Field
using ..Numerics
using ..Numerics.fvc, ..Numerics.fvm
using LinearAlgebra
using SparseArrays
using Printf

export AbstractTimeScheme, ExplicitScheme, ImplicitScheme
export ForwardEuler, BackwardEuler, CrankNicolson, BDF2
export RungeKutta2, RungeKutta4, SSPRK3
export AdaptiveTimeStep, calculate_timestep, check_cfl
export advance_field!, advance_transient!, time_derivative!
export TimeStepController, update_timestep!

# ============================================================================
# ABSTRACT TYPES
# ============================================================================

"""
    AbstractTimeScheme

Base type for all time integration schemes.
"""
abstract type AbstractTimeScheme end
abstract type ExplicitScheme <: AbstractTimeScheme end
abstract type ImplicitScheme <: AbstractTimeScheme end

"""
    TimeStepInfo

Information about current time step for multi-stage methods.
"""
struct TimeStepInfo
    time::Float64
    dt::Float64
    stage::Int
    total_stages::Int
end

# ============================================================================
# EXPLICIT TIME SCHEMES
# ============================================================================

"""
    ForwardEuler <: ExplicitScheme

First-order explicit Euler scheme: φⁿ⁺¹ = φⁿ + Δt·F(φⁿ)
"""
struct ForwardEuler <: ExplicitScheme end

"""
    RungeKutta2 <: ExplicitScheme

Second-order Runge-Kutta (midpoint method).
"""
struct RungeKutta2 <: ExplicitScheme 
    theta::Float64  # Parameter (0.5 for midpoint, 1.0 for Heun)
    
    RungeKutta2(theta=0.5) = new(theta)
end

"""
    RungeKutta4 <: ExplicitScheme

Classical fourth-order Runge-Kutta scheme.
"""
struct RungeKutta4 <: ExplicitScheme end

"""
    SSPRK3 <: ExplicitScheme

Strong Stability Preserving Runge-Kutta 3rd order.
Optimal for hyperbolic problems with TVD properties.
"""
struct SSPRK3 <: ExplicitScheme end

# ============================================================================
# IMPLICIT TIME SCHEMES
# ============================================================================

"""
    BackwardEuler <: ImplicitScheme

First-order implicit Euler scheme: φⁿ⁺¹ = φⁿ + Δt·F(φⁿ⁺¹)
Unconditionally stable but only first-order accurate.
"""
struct BackwardEuler <: ImplicitScheme end

"""
    CrankNicolson <: ImplicitScheme

Second-order implicit scheme: φⁿ⁺¹ = φⁿ + Δt/2·[F(φⁿ) + F(φⁿ⁺¹)]
"""
struct CrankNicolson <: ImplicitScheme 
    theta::Float64  # Blend factor (0.5 for pure CN, >0.5 for stability)
    
    CrankNicolson(theta=0.5) = new(theta)
end

"""
    BDF2 <: ImplicitScheme

Second-order Backward Differentiation Formula.
More stable than Crank-Nicolson for stiff problems.
"""
struct BDF2 <: ImplicitScheme end

# ============================================================================
# ADAPTIVE TIME STEPPING
# ============================================================================

"""
    TimeStepController

Controls adaptive time stepping based on CFL and other criteria.
"""
mutable struct TimeStepController
    dt_min::Float64           # Minimum allowed time step
    dt_max::Float64           # Maximum allowed time step
    cfl_target::Float64       # Target CFL number
    safety_factor::Float64    # Safety factor (typically 0.8-0.9)
    growth_factor::Float64    # Maximum growth per step (typically 1.1-1.2)
    shrink_factor::Float64    # Shrink factor when reducing (typically 0.5)
    
    # State
    dt_current::Float64       # Current time step
    cfl_current::Float64      # Current CFL number
    
    function TimeStepController(;
        dt_min=1e-10,
        dt_max=1.0,
        cfl_target=0.5,
        safety_factor=0.9,
        growth_factor=1.1,
        shrink_factor=0.5
    )
        new(dt_min, dt_max, cfl_target, safety_factor, growth_factor, shrink_factor, 
            dt_max/10, 0.0)
    end
end

"""
    calculate_cfl(U::VectorField, mesh::AbstractMesh, dt::Float64)

Calculate CFL number for given velocity field and time step.
"""
function calculate_cfl(U::VectorField, mesh::AbstractMesh, dt::Float64)
    max_cfl = 0.0
    
    for (cell_idx, cell) in enumerate(mesh.cells)
        # Get velocity magnitude
        U_mag = norm(U.data[cell_idx])
        
        # Estimate cell size (simplified - use minimum face distance)
        cell_size = Inf
        for face_idx in cell.faces
            face = mesh.faces[face_idx]
            if face.neighbor > 0
                neighbor_idx = face.owner == cell_idx ? face.neighbor : face.owner
                distance = norm(mesh.cells[neighbor_idx].center - cell.center)
                cell_size = min(cell_size, distance)
            end
        end
        
        # Local CFL number
        if cell_size < Inf && cell_size > 0
            local_cfl = U_mag * dt / cell_size
            max_cfl = max(max_cfl, local_cfl)
        end
    end
    
    return max_cfl
end

"""
    update_timestep!(controller::TimeStepController, U::VectorField, mesh::AbstractMesh)

Update time step based on CFL criterion.
"""
function update_timestep!(controller::TimeStepController, U::VectorField, mesh::AbstractMesh)
    # Calculate current CFL
    controller.cfl_current = calculate_cfl(U, mesh, controller.dt_current)
    
    # Calculate new time step
    if controller.cfl_current > 0
        dt_new = controller.dt_current * controller.cfl_target / controller.cfl_current
        dt_new *= controller.safety_factor
        
        # Apply growth/shrink limits
        if dt_new > controller.dt_current
            dt_new = min(dt_new, controller.dt_current * controller.growth_factor)
        else
            dt_new = max(dt_new, controller.dt_current * controller.shrink_factor)
        end
        
        # Apply absolute limits
        dt_new = clamp(dt_new, controller.dt_min, controller.dt_max)
        
        controller.dt_current = dt_new
    end
    
    return controller.dt_current
end

# ============================================================================
# TIME INTEGRATION FUNCTIONS
# ============================================================================

"""
    time_derivative!(dφdt::Field, φ::Field, φ_old::Field, dt::Float64, scheme::AbstractTimeScheme)

Calculate time derivative term for implicit schemes.
"""
function time_derivative!(dφdt::Field, φ::Field, φ_old::Field, dt::Float64, scheme::BackwardEuler)
    # Backward Euler: dφ/dt = (φⁿ⁺¹ - φⁿ)/Δt
    for i in eachindex(dφdt.data)
        dφdt.data[i] = (φ.data[i] - φ_old.data[i]) / dt
    end
end

function time_derivative!(dφdt::Field, φ::Field, φ_old::Field, dt::Float64, scheme::CrankNicolson)
    # For Crank-Nicolson, the time derivative is still (φⁿ⁺¹ - φⁿ)/Δt
    # The averaging happens in the spatial terms
    for i in eachindex(dφdt.data)
        dφdt.data[i] = (φ.data[i] - φ_old.data[i]) / dt
    end
end

function time_derivative!(dφdt::Field, φ::Field, φ_old::Field, φ_old_old::Field, 
                         dt::Float64, dt_old::Float64, scheme::BDF2)
    # BDF2: dφ/dt = (3φⁿ⁺¹ - 4φⁿ + φⁿ⁻¹)/(2Δt)
    # For variable time step:
    r = dt / dt_old
    a0 = (1 + 2*r) / (1 + r)
    a1 = -(1 + r)
    a2 = r^2 / (1 + r)
    
    for i in eachindex(dφdt.data)
        dφdt.data[i] = (a0 * φ.data[i] + a1 * φ_old.data[i] + a2 * φ_old_old.data[i]) / dt
    end
end

"""
    advance_field!(φ::Field, rhs::Field, dt::Float64, scheme::ExplicitScheme)

Advance field using explicit time integration.
"""
function advance_field!(φ::Field, rhs::Field, dt::Float64, scheme::ForwardEuler)
    # Forward Euler: φⁿ⁺¹ = φⁿ + Δt·RHS
    for i in eachindex(φ.data)
        φ.data[i] += dt * rhs.data[i]
    end
end

function advance_field!(φ::Field, rhs_func::Function, dt::Float64, scheme::RungeKutta2)
    # Store initial state
    φ_init = deepcopy(φ.data)
    
    # Stage 1: k1 = f(φⁿ)
    k1 = rhs_func(φ)
    
    # Intermediate step: φ* = φⁿ + θ·Δt·k1
    for i in eachindex(φ.data)
        φ.data[i] = φ_init[i] + scheme.theta * dt * k1.data[i]
    end
    
    # Stage 2: k2 = f(φ*)
    k2 = rhs_func(φ)
    
    # Final update
    if scheme.theta ≈ 0.5  # Midpoint method
        for i in eachindex(φ.data)
            φ.data[i] = φ_init[i] + dt * k2.data[i]
        end
    else  # General RK2
        for i in eachindex(φ.data)
            φ.data[i] = φ_init[i] + dt * ((1 - 1/(2*scheme.theta)) * k1.data[i] + 
                                          k2.data[i] / (2*scheme.theta))
        end
    end
end

function advance_field!(φ::Field, rhs_func::Function, dt::Float64, scheme::RungeKutta4)
    # Store initial state
    φ_init = deepcopy(φ.data)
    
    # Stage 1: k1 = f(φⁿ)
    k1 = rhs_func(φ)
    
    # Stage 2: k2 = f(φⁿ + Δt/2·k1)
    for i in eachindex(φ.data)
        φ.data[i] = φ_init[i] + 0.5 * dt * k1.data[i]
    end
    k2 = rhs_func(φ)
    
    # Stage 3: k3 = f(φⁿ + Δt/2·k2)
    for i in eachindex(φ.data)
        φ.data[i] = φ_init[i] + 0.5 * dt * k2.data[i]
    end
    k3 = rhs_func(φ)
    
    # Stage 4: k4 = f(φⁿ + Δt·k3)
    for i in eachindex(φ.data)
        φ.data[i] = φ_init[i] + dt * k3.data[i]
    end
    k4 = rhs_func(φ)
    
    # Final update: φⁿ⁺¹ = φⁿ + Δt/6·(k1 + 2k2 + 2k3 + k4)
    for i in eachindex(φ.data)
        φ.data[i] = φ_init[i] + dt/6 * (k1.data[i] + 2*k2.data[i] + 2*k3.data[i] + k4.data[i])
    end
end

function advance_field!(φ::Field, rhs_func::Function, dt::Float64, scheme::SSPRK3)
    # Store initial state
    φ_init = deepcopy(φ.data)
    
    # Stage 1: u¹ = uⁿ + Δt·f(uⁿ)
    k1 = rhs_func(φ)
    for i in eachindex(φ.data)
        φ.data[i] = φ_init[i] + dt * k1.data[i]
    end
    
    # Stage 2: u² = 3/4·uⁿ + 1/4·u¹ + 1/4·Δt·f(u¹)
    k2 = rhs_func(φ)
    for i in eachindex(φ.data)
        φ.data[i] = 0.75 * φ_init[i] + 0.25 * (φ.data[i] + dt * k2.data[i])
    end
    
    # Stage 3: uⁿ⁺¹ = 1/3·uⁿ + 2/3·u² + 2/3·Δt·f(u²)
    k3 = rhs_func(φ)
    for i in eachindex(φ.data)
        φ.data[i] = (1.0/3.0) * φ_init[i] + (2.0/3.0) * (φ.data[i] + dt * k3.data[i])
    end
end

# ============================================================================
# IMPLICIT TIME INTEGRATION
# ============================================================================

"""
    assemble_time_matrix!(A::SparseMatrixCSC, mass::SparseMatrixCSC, dt::Float64, scheme::ImplicitScheme)

Modify system matrix for implicit time integration.
"""
function assemble_time_matrix!(A::SparseMatrixCSC, mass::SparseMatrixCSC, dt::Float64, scheme::BackwardEuler)
    # Backward Euler: (M/Δt + A)φⁿ⁺¹ = M/Δt·φⁿ + b
    A .= A .+ mass ./ dt
end

function assemble_time_matrix!(A::SparseMatrixCSC, mass::SparseMatrixCSC, dt::Float64, scheme::CrankNicolson)
    # Crank-Nicolson: (M/Δt + θ·A)φⁿ⁺¹ = (M/Δt - (1-θ)·A)φⁿ + θ·bⁿ⁺¹ + (1-θ)·bⁿ
    A .= scheme.theta .* A .+ mass ./ dt
end

"""
    assemble_time_rhs!(b::Vector, φ_old::Field, mass::SparseMatrixCSC, dt::Float64, scheme::ImplicitScheme)

Modify RHS vector for implicit time integration.
"""
function assemble_time_rhs!(b::Vector, φ_old::Field, mass::SparseMatrixCSC, dt::Float64, scheme::BackwardEuler)
    # Add M/Δt·φⁿ to RHS
    b .+= (mass / dt) * φ_old.data
end

function assemble_time_rhs!(b::Vector, φ_old::Field, A_old::SparseMatrixCSC, b_old::Vector,
                           mass::SparseMatrixCSC, dt::Float64, scheme::CrankNicolson)
    # Crank-Nicolson RHS: (M/Δt - (1-θ)·A)φⁿ + θ·bⁿ⁺¹ + (1-θ)·bⁿ
    b .= scheme.theta .* b .+ (1 - scheme.theta) .* b_old
    b .+= (mass / dt - (1 - scheme.theta) * A_old) * φ_old.data
end

# ============================================================================
# HIGH-LEVEL INTERFACE
# ============================================================================

"""
    advance_transient!(fields::Dict, mesh::AbstractMesh, dt::Float64, scheme::AbstractTimeScheme)

Advance all fields by one time step using specified scheme.
"""
function advance_transient!(fields::Dict{Symbol, Field}, mesh::AbstractMesh, 
                           dt::Float64, scheme::AbstractTimeScheme)
    
    # Store old values
    old_fields = Dict{Symbol, Any}()
    for (name, field) in fields
        old_fields[name] = deepcopy(field.data)
        
        # Update old time levels
        if field.old_old !== nothing
            field.old_old .= field.old
        end
        if field.old !== nothing
            field.old .= field.data
        end
    end
    
    # Time integration based on scheme type
    if scheme isa ExplicitScheme
        # Explicit schemes: direct update
        for (name, field) in fields
            # Calculate RHS (would come from physics modules)
            # This is a placeholder - actual implementation would compute proper RHS
            rhs = similar(field)
            advance_field!(field, rhs, dt, scheme)
        end
    else
        # Implicit schemes: solve linear system
        # This requires assembly of time-dependent matrices
        # Placeholder for implicit implementation
        error("Implicit time integration requires matrix assembly - implement in solver")
    end
    
    return nothing
end

"""
    estimate_stable_timestep(mesh::AbstractMesh, U::VectorField, ν::Float64; cfl_limit=0.5)

Estimate stable time step based on CFL and diffusion constraints.
"""
function estimate_stable_timestep(mesh::AbstractMesh, U::VectorField, ν::Float64; cfl_limit=0.5)
    dt_convection = Inf
    dt_diffusion = Inf
    
    for (cell_idx, cell) in enumerate(mesh.cells)
        # Estimate cell size
        cell_size = (cell.volume)^(1.0/3.0)  # Rough estimate
        
        # Convection limit (CFL)
        U_mag = norm(U.data[cell_idx])
        if U_mag > 0
            dt_conv_local = cfl_limit * cell_size / U_mag
            dt_convection = min(dt_convection, dt_conv_local)
        end
        
        # Diffusion limit (Fourier number)
        if ν > 0
            dt_diff_local = 0.5 * cell_size^2 / ν
            dt_diffusion = min(dt_diffusion, dt_diff_local)
        end
    end
    
    # Take minimum of both constraints
    return min(dt_convection, dt_diffusion)
end

end # module