"""
    BoundaryConditions Module
    
    Comprehensive boundary condition ecosystem for CFD applications.
    Provides OpenFOAM-compatible BC types with modern Julia features.
"""
module BoundaryConditions

export AbstractBoundaryCondition, BoundaryConditionRegistry
export DirichletBC, NeumannBC, RobinBC, MixedBC

# Core BC types
export FixedValueBC, ZeroGradientBC, CalculatedBC
export InletOutletBC, PressureInletVelocityOutletBC, TotalPressureBC, FixedFluxPressureBC

# Wall BCs
export NoSlipWallBC, SlipWallBC, PartialSlipWallBC, MovingWallBC, WallFunctionBC

# Symmetry and periodicity
export SymmetryBC, SymmetryPlaneBC, CyclicBC, CyclicAMIBC, PeriodicBC

# Advanced BCs
export LinearRampBC, TableBC, CodedBC, InterfaceBC, CoupledBC

# Turbulence BCs
export KqRWallFunctionBC, EpsilonWallFunctionBC, OmegaWallFunctionBC
export TurbulentInletBC, TurbulentIntensityInletBC

# Heat transfer BCs
export FixedTemperatureBC, ConvectiveHeatFluxBC, RadiationBC, ConjugateHeatTransferBC

# Multiphase BCs
export AlphaInletBC, SurfaceTensionBC, ContactAngleBC

# BC utilities
export apply_boundary_condition!, update_boundary_values!, validate_boundary_condition
export interpolate_boundary_value, get_boundary_gradient, evaluate_bc_value, evaluate_bc_gradient
export @bc_register, @bc_validate

using LinearAlgebra
using Printf
using Dates

# ============================================================================
# ABSTRACT BASE TYPE AND CORE INFRASTRUCTURE
# ============================================================================

"""
    AbstractBoundaryCondition
    
Base type for all boundary conditions in the CFD framework.
"""
abstract type AbstractBoundaryCondition end

"""
    BoundaryConditionInfo
    
Metadata about boundary condition implementation.
"""
struct BoundaryConditionInfo
    name::String
    description::String
    field_types::Vector{Symbol}    # [:scalar, :vector, :tensor]
    physics_types::Vector{Symbol}  # [:incompressible, :compressible, :turbulent, :thermal]
    openfoam_equivalent::String
    validation_rules::Vector{Function}
    examples::Vector{String}
end

"""
    BoundaryConditionRegistry
    
Global registry for boundary condition types and their properties.
"""
struct BoundaryConditionRegistry
    conditions::Dict{Symbol, Type{<:AbstractBoundaryCondition}}
    info::Dict{Symbol, BoundaryConditionInfo}
    aliases::Dict{Symbol, Symbol}
    
    function BoundaryConditionRegistry()
        new(
            Dict{Symbol, Type{<:AbstractBoundaryCondition}}(),
            Dict{Symbol, BoundaryConditionInfo}(),
            Dict{Symbol, Symbol}()
        )
    end
end

# Global registry instance
const BC_REGISTRY = BoundaryConditionRegistry()

# ============================================================================
# CORE BC TYPES (FUNDAMENTAL MATHEMATICAL CONDITIONS)
# ============================================================================

"""
    DirichletBC{T} <: AbstractBoundaryCondition
    
Fixed value boundary condition: φ = specified_value
"""
struct DirichletBC{T} <: AbstractBoundaryCondition
    value::T
    time_dependence::Union{Function, Nothing}
    space_dependence::Union{Function, Nothing}
    
    function DirichletBC(value::T; time_dep=nothing, space_dep=nothing) where T
        new{T}(value, time_dep, space_dep)
    end
end

"""
    NeumannBC{T} <: AbstractBoundaryCondition
    
Fixed gradient boundary condition: ∂φ/∂n = specified_gradient
"""
struct NeumannBC{T} <: AbstractBoundaryCondition
    gradient::T
    time_dependence::Union{Function, Nothing}
    space_dependence::Union{Function, Nothing}
    
    function NeumannBC(gradient::T; time_dep=nothing, space_dep=nothing) where T
        new{T}(gradient, time_dep, space_dep)
    end
end

"""
    RobinBC{T_alpha, T_beta, T_gamma} <: AbstractBoundaryCondition
    
Mixed boundary condition: α·φ + β·(∂φ/∂n) = γ
"""
struct RobinBC{T_alpha, T_beta, T_gamma} <: AbstractBoundaryCondition
    α::T_alpha  # Coefficient for field value
    β::T_beta   # Coefficient for normal gradient  
    γ::T_gamma  # Right-hand side value/function
    
    function RobinBC(α::T_alpha, β::T_beta, γ::T_gamma) where {T_alpha, T_beta, T_gamma}
        new{T_alpha, T_beta, T_gamma}(α, β, γ)
    end
end

"""
    MixedBC <: AbstractBoundaryCondition
    
Conditional boundary condition that switches between Dirichlet and Neumann.
"""
struct MixedBC <: AbstractBoundaryCondition
    condition::Function  # Returns true for Dirichlet, false for Neumann
    dirichlet_value::Any
    neumann_gradient::Any
    
    function MixedBC(condition::Function, dirichlet_val, neumann_grad)
        new(condition, dirichlet_val, neumann_grad)
    end
end

# ============================================================================
# OPENFOAM-COMPATIBLE BC TYPES (INDUSTRY STANDARD)
# ============================================================================

"""
    FixedValueBC{T} <: AbstractBoundaryCondition
    
OpenFOAM fixedValue: Fixed field value boundary condition.
"""
struct FixedValueBC{T} <: AbstractBoundaryCondition
    value::T
    
    function FixedValueBC(value::T) where T
        new{T}(value)
    end
end

"""
    ZeroGradientBC <: AbstractBoundaryCondition
    
OpenFOAM zeroGradient: Zero normal gradient boundary condition.
"""
struct ZeroGradientBC <: AbstractBoundaryCondition end

"""
    CalculatedBC{T} <: AbstractBoundaryCondition
    
OpenFOAM calculated: Calculated field boundary condition.
"""
struct CalculatedBC{T} <: AbstractBoundaryCondition
    value::T
    
    function CalculatedBC(value::T) where T
        new{T}(value)
    end
end

"""
    InletOutletBC{T} <: AbstractBoundaryCondition
    
OpenFOAM inletOutlet: Inlet-outlet boundary condition for velocity.
"""
struct InletOutletBC{T} <: AbstractBoundaryCondition
    inlet_value::T
    phi_name::Symbol
    
    function InletOutletBC(inlet_val::T, phi::Symbol=:phi) where T
        new{T}(inlet_val, phi)
    end
end

"""
    PressureInletVelocityOutletBC{T} <: AbstractBoundaryCondition
    
Pressure inlet with velocity outlet boundary condition.
"""
struct PressureInletVelocityOutletBC{T} <: AbstractBoundaryCondition
    pressure_value::T
    velocity_field::Symbol
    
    function PressureInletVelocityOutletBC(p_val::T, U_field::Symbol=:U) where T
        new{T}(p_val, U_field)
    end
end

"""
    TotalPressureBC{T} <: AbstractBoundaryCondition
    
Total pressure boundary condition.
"""
struct TotalPressureBC{T} <: AbstractBoundaryCondition
    total_pressure::T
    gamma::Float64  # Heat capacity ratio
    
    function TotalPressureBC(p_total::T, γ::Float64=1.4) where T
        new{T}(p_total, γ)
    end
end

"""
    FixedFluxPressureBC{T} <: AbstractBoundaryCondition
    
Fixed flux pressure boundary condition.
"""
struct FixedFluxPressureBC{T} <: AbstractBoundaryCondition
    flux_value::T
    phi_name::Symbol
    rho_name::Symbol
    
    function FixedFluxPressureBC(flux::T, phi::Symbol=:phi, rho::Symbol=:rho) where T
        new{T}(flux, phi, rho)
    end
end

# ============================================================================
# WALL BOUNDARY CONDITIONS
# ============================================================================

"""
    NoSlipWallBC <: AbstractBoundaryCondition
    
No-slip wall boundary condition: U = 0.
"""
struct NoSlipWallBC <: AbstractBoundaryCondition end

"""
    SlipWallBC <: AbstractBoundaryCondition
    
Slip wall boundary condition: U·n = 0, free tangential flow.
"""
struct SlipWallBC <: AbstractBoundaryCondition end

"""
    PartialSlipWallBC{T} <: AbstractBoundaryCondition
    
Partial slip wall boundary condition with slip coefficient.
"""
struct PartialSlipWallBC{T} <: AbstractBoundaryCondition
    slip_coefficient::T
    
    function PartialSlipWallBC(coeff::T) where T
        new{T}(coeff)
    end
end

"""
    MovingWallBC{T} <: AbstractBoundaryCondition
    
Moving wall boundary condition with specified velocity.
"""
struct MovingWallBC{T} <: AbstractBoundaryCondition
    wall_velocity::T
    
    function MovingWallBC(velocity::T) where T
        new{T}(velocity)
    end
end

"""
    WallFunctionBC{T} <: AbstractBoundaryCondition
    
Wall function boundary condition for near-wall treatment.
"""
struct WallFunctionBC{T} <: AbstractBoundaryCondition
    wall_function_type::Symbol  # :standard, :enhanced, :lowRe
    roughness_height::T
    roughness_constant::T
    
    function WallFunctionBC(type::Symbol=:standard, ks::T=0.0, Cs::T=0.5) where T
        new{T}(type, ks, Cs)
    end
end

# ============================================================================
# SYMMETRY AND PERIODICITY CONDITIONS
# ============================================================================

"""
    SymmetryBC <: AbstractBoundaryCondition
    
Symmetry boundary condition: ∂φ/∂n = 0, U·n = 0.
"""
struct SymmetryBC <: AbstractBoundaryCondition end

"""
    SymmetryPlaneBC{T} <: AbstractBoundaryCondition
    
Symmetry plane with specified normal direction.
"""
struct SymmetryPlaneBC{T} <: AbstractBoundaryCondition
    normal::T
    
    function SymmetryPlaneBC(n::T) where T
        new{T}(n)
    end
end

"""
    CyclicBC <: AbstractBoundaryCondition
    
Cyclic boundary condition for periodic flows.
"""
struct CyclicBC <: AbstractBoundaryCondition
    neighbor_patch::Symbol
    separation_vector::Union{Vector{Float64}, Nothing}
    
    function CyclicBC(neighbor::Symbol, sep_vec::Union{Vector{Float64}, Nothing}=nothing)
        new(neighbor, sep_vec)
    end
end

"""
    CyclicAMIBC <: AbstractBoundaryCondition
    
Cyclic Arbitrary Mesh Interface boundary condition.
"""
struct CyclicAMIBC <: AbstractBoundaryCondition
    neighbor_patch::Symbol
    transform::Symbol  # :noOrdering, :coincidentFullMatch, :rotational
    
    function CyclicAMIBC(neighbor::Symbol, transform::Symbol=:noOrdering)
        new(neighbor, transform)
    end
end

"""
    PeriodicBC{T} <: AbstractBoundaryCondition
    
Periodic boundary condition with pressure drop.
"""
struct PeriodicBC{T} <: AbstractBoundaryCondition
    pressure_drop::T
    flow_direction::Vector{Float64}
    
    function PeriodicBC(dp::T, direction::Vector{Float64}) where T
        new{T}(dp, direction)
    end
end

# ============================================================================
# ADVANCED BOUNDARY CONDITIONS
# ============================================================================

"""
    LinearRampBC{T} <: AbstractBoundaryCondition
    
Linear ramp boundary condition varying with time.
"""
struct LinearRampBC{T} <: AbstractBoundaryCondition
    start_value::T
    end_value::T
    start_time::Float64
    end_time::Float64
    
    function LinearRampBC(start_val::T, end_val::T, t_start::Float64, t_end::Float64) where T
        new{T}(start_val, end_val, t_start, t_end)
    end
end

"""
    TableBC{T} <: AbstractBoundaryCondition
    
Table-driven boundary condition with interpolation.
"""
struct TableBC{T} <: AbstractBoundaryCondition
    table_data::Vector{Tuple{Float64, T}}
    interpolation_method::Symbol  # :linear, :cubic, :nearest
    
    function TableBC(data::Vector{Tuple{Float64, T}}, method::Symbol=:linear) where T
        new{T}(data, method)
    end
end

"""
    CodedBC{T} <: AbstractBoundaryCondition
    
Custom coded boundary condition with user-defined function.
"""
struct CodedBC{T} <: AbstractBoundaryCondition
    user_function::Function
    parameters::Dict{Symbol, Any}
    
    function CodedBC{T}(func::Function, params::Dict{Symbol, Any}=Dict()) where T
        new{T}(func, params)
    end
end

"""
    InterfaceBC <: AbstractBoundaryCondition
    
Interface boundary condition for coupled problems.
"""
struct InterfaceBC <: AbstractBoundaryCondition
    coupling_type::Symbol  # :fluid_solid, :fluid_fluid, :solid_solid
    coupled_field::Symbol
    coupled_patch::Symbol
    
    function InterfaceBC(type::Symbol, field::Symbol, patch::Symbol)
        new(type, field, patch)
    end
end

"""
    CoupledBC{T} <: AbstractBoundaryCondition
    
Fully coupled boundary condition with neighbor field.
"""
struct CoupledBC{T} <: AbstractBoundaryCondition
    coupling_coefficient::T
    neighbor_field::Symbol
    neighbor_region::Symbol
    
    function CoupledBC(coeff::T, field::Symbol, region::Symbol) where T
        new{T}(coeff, field, region)
    end
end

# ============================================================================
# TURBULENCE BOUNDARY CONDITIONS
# ============================================================================

"""
    KqRWallFunctionBC{T} <: AbstractBoundaryCondition
    
k-omega wall function boundary condition.
"""
struct KqRWallFunctionBC{T} <: AbstractBoundaryCondition
    wall_function_type::Symbol  # :standard, :enhanced
    value::T
    
    function KqRWallFunctionBC(type::Symbol, val::T) where T
        new{T}(type, val)
    end
end

"""
    EpsilonWallFunctionBC{T} <: AbstractBoundaryCondition
    
Epsilon wall function boundary condition for k-epsilon turbulence model.
"""
struct EpsilonWallFunctionBC{T} <: AbstractBoundaryCondition
    wall_function_type::Symbol  # :standard, :enhanced, :lowRe
    value::T
    
    function EpsilonWallFunctionBC(type::Symbol, val::T) where T
        new{T}(type, val)
    end
end

"""
    OmegaWallFunctionBC{T} <: AbstractBoundaryCondition
    
Omega wall function boundary condition for k-omega turbulence model.
"""
struct OmegaWallFunctionBC{T} <: AbstractBoundaryCondition
    wall_function_type::Symbol  # :standard, :enhanced, :SST
    value::T
    
    function OmegaWallFunctionBC(type::Symbol, val::T) where T
        new{T}(type, val)
    end
end

"""
    TurbulentInletBC{T_U, T_k, T_epsilon} <: AbstractBoundaryCondition
    
Turbulent inlet boundary condition with specified intensity and length scale.
"""
struct TurbulentInletBC{T_U, T_k, T_epsilon} <: AbstractBoundaryCondition
    velocity::T_U
    turbulent_intensity::Float64
    turbulent_length_scale::Float64
    k_value::T_k
    epsilon_value::T_epsilon
    
    function TurbulentInletBC(U::T_U, I::Float64, l::Float64) where T_U
        # Calculate turbulent kinetic energy and dissipation
        U_mag = norm(U)
        k = 1.5 * (U_mag * I)^2
        epsilon = 0.09^0.75 * k^1.5 / l
        
        new{T_U, typeof(k), typeof(epsilon)}(U, I, l, k, epsilon)
    end
end

"""
    TurbulentIntensityInletBC{T} <: AbstractBoundaryCondition
    
Turbulent inlet with intensity specification.
"""
struct TurbulentIntensityInletBC{T} <: AbstractBoundaryCondition
    velocity::T
    intensity::Float64
    mixing_length::Float64
    
    function TurbulentIntensityInletBC(U::T, I::Float64, l_mix::Float64) where T
        new{T}(U, I, l_mix)
    end
end

# ============================================================================
# HEAT TRANSFER BOUNDARY CONDITIONS
# ============================================================================

"""
    FixedTemperatureBC{T} <: AbstractBoundaryCondition
    
Fixed temperature boundary condition.
"""
struct FixedTemperatureBC{T} <: AbstractBoundaryCondition
    temperature::T
    
    function FixedTemperatureBC(T_val::T) where T
        new{T}(T_val)
    end
end

"""
    ConvectiveHeatFluxBC{T} <: AbstractBoundaryCondition
    
Convective heat flux boundary condition: q = h(T - T_inf).
"""
struct ConvectiveHeatFluxBC{T} <: AbstractBoundaryCondition
    heat_transfer_coefficient::T
    reference_temperature::T
    
    function ConvectiveHeatFluxBC(h::T, T_ref::T) where T
        new{T}(h, T_ref)
    end
end

"""
    RadiationBC{T} <: AbstractBoundaryCondition
    
Radiation boundary condition: q = ε·σ·(T^4 - T_env^4).
"""
struct RadiationBC{T} <: AbstractBoundaryCondition
    emissivity::Float64
    environment_temperature::T
    stefan_boltzmann::Float64
    
    function RadiationBC(ε::Float64, T_env::T, σ::Float64=5.67e-8) where T
        new{T}(ε, T_env, σ)
    end
end

"""
    ConjugateHeatTransferBC{T} <: AbstractBoundaryCondition
    
Conjugate heat transfer boundary condition for fluid-solid interfaces.
"""
struct ConjugateHeatTransferBC{T} <: AbstractBoundaryCondition
    thermal_conductivity_ratio::T
    coupling_region::Symbol
    coupling_field::Symbol
    
    function ConjugateHeatTransferBC(k_ratio::T, region::Symbol, field::Symbol) where T
        new{T}(k_ratio, region, field)
    end
end

"""
    FixedHeatFluxBC{T} <: AbstractBoundaryCondition
    
Fixed heat flux boundary condition.
"""
struct FixedHeatFluxBC{T} <: AbstractBoundaryCondition
    heat_flux::T  # W/m²
    
    function FixedHeatFluxBC(q::T) where T
        new{T}(q)
    end
end

"""
    AdiabaticBC <: AbstractBoundaryCondition
    
Adiabatic boundary condition: ∂T/∂n = 0.
"""
struct AdiabaticBC <: AbstractBoundaryCondition end

# ============================================================================
# MULTIPHASE BOUNDARY CONDITIONS  
# ============================================================================

"""
    AlphaInletBC{T} <: AbstractBoundaryCondition
    
Volume fraction inlet boundary condition for multiphase flows.
"""
struct AlphaInletBC{T} <: AbstractBoundaryCondition
    alpha_value::T
    velocity_coupling::Bool
    
    function AlphaInletBC(α::T, couple_velocity::Bool=true) where T
        new{T}(α, couple_velocity)
    end
end

"""
    SurfaceTensionBC{T} <: AbstractBoundaryCondition
    
Surface tension boundary condition for interface tracking.
"""
struct SurfaceTensionBC{T} <: AbstractBoundaryCondition
    surface_tension_coefficient::T
    curvature_calculation::Symbol  # :height_function, :level_set, :VOF
    
    function SurfaceTensionBC(σ::T, method::Symbol=:VOF) where T
        new{T}(σ, method)
    end
end

"""
    ContactAngleBC{T} <: AbstractBoundaryCondition
    
Contact angle boundary condition for three-phase contact lines.
"""
struct ContactAngleBC{T} <: AbstractBoundaryCondition
    contact_angle::T  # Radians
    surface_tension::Float64
    contact_line_model::Symbol  # :static, :dynamic, :hysteresis
    
    function ContactAngleBC(θ::T, σ::Float64, model::Symbol=:static) where T
        new{T}(θ, σ, model)
    end
end

"""
    VaporPressureBC{T} <: AbstractBoundaryCondition
    
Vapor pressure boundary condition for phase change.
"""
struct VaporPressureBC{T} <: AbstractBoundaryCondition
    saturation_pressure::T
    temperature_dependence::Function
    
    function VaporPressureBC(p_sat::T, T_dep::Function) where T
        new{T}(p_sat, T_dep)
    end
end

# ============================================================================
# SPECIES TRANSPORT BOUNDARY CONDITIONS
# ============================================================================

"""
    SpeciesInletBC{T} <: AbstractBoundaryCondition
    
Species concentration inlet boundary condition.
"""
struct SpeciesInletBC{T} <: AbstractBoundaryCondition
    concentration::T
    species_name::Symbol
    diffusion_coefficient::Float64
    
    function SpeciesInletBC(C::T, species::Symbol, D::Float64) where T
        new{T}(C, species, D)
    end
end

"""
    ReactionWallBC{T} <: AbstractBoundaryCondition
    
Reactive wall boundary condition for species transport.
"""
struct ReactionWallBC{T} <: AbstractBoundaryCondition
    reaction_rate::T
    stoichiometry::Dict{Symbol, Float64}
    activation_energy::Float64
    
    function ReactionWallBC(rate::T, stoich::Dict{Symbol, Float64}, E_a::Float64) where T
        new{T}(rate, stoich, E_a)
    end
end

# ============================================================================
# ELECTROMAGNETIC BOUNDARY CONDITIONS
# ============================================================================

"""
    ElectricPotentialBC{T} <: AbstractBoundaryCondition
    
Electric potential boundary condition for electromagnetic problems.
"""
struct ElectricPotentialBC{T} <: AbstractBoundaryCondition
    potential::T
    conductivity::Float64
    
    function ElectricPotentialBC(V::T, σ::Float64) where T
        new{T}(V, σ)
    end
end

"""
    MagneticFieldBC{T} <: AbstractBoundaryCondition
    
Magnetic field boundary condition.
"""
struct MagneticFieldBC{T} <: AbstractBoundaryCondition
    magnetic_field::T
    permeability::Float64
    
    function MagneticFieldBC(B::T, μ::Float64) where T
        new{T}(B, μ)
    end
end

# ============================================================================
# COMPRESSIBLE FLOW BOUNDARY CONDITIONS
# ============================================================================

"""
    SubsonicInletBC{T} <: AbstractBoundaryCondition
    
Subsonic inlet boundary condition for compressible flow.
"""
struct SubsonicInletBC{T} <: AbstractBoundaryCondition
    total_pressure::T
    total_temperature::T
    flow_direction::Vector{Float64}
    
    function SubsonicInletBC(p_total::T, T_total::T, direction::Vector{Float64}) where T
        new{T}(p_total, T_total, direction)
    end
end

"""
    SupersonicInletBC{T} <: AbstractBoundaryCondition
    
Supersonic inlet boundary condition.
"""
struct SupersonicInletBC{T} <: AbstractBoundaryCondition
    density::T
    velocity::Vector{T}
    pressure::T
    temperature::T
    
    function SupersonicInletBC(ρ::T, U::Vector{T}, p::T, temp::T) where T
        new{T}(ρ, U, p, temp)
    end
end

"""
    SubsonicOutletBC{T} <: AbstractBoundaryCondition
    
Subsonic outlet boundary condition.
"""
struct SubsonicOutletBC{T} <: AbstractBoundaryCondition
    static_pressure::T
    
    function SubsonicOutletBC(p::T) where T
        new{T}(p)
    end
end

"""
    SupersonicOutletBC <: AbstractBoundaryCondition
    
Supersonic outlet boundary condition (extrapolation).
"""
struct SupersonicOutletBC <: AbstractBoundaryCondition end

# ============================================================================
# PARTICLES AND DISPERSED PHASE CONDITIONS
# ============================================================================

"""
    ParticleWallBC{T} <: AbstractBoundaryCondition
    
Particle wall interaction boundary condition.
"""
struct ParticleWallBC{T} <: AbstractBoundaryCondition
    restitution_coefficient::T
    friction_coefficient::T
    wall_interaction_model::Symbol  # :elastic, :inelastic, :stick
    
    function ParticleWallBC(e::T, μ::T, model::Symbol=:elastic) where T
        new{T}(e, μ, model)
    end
end

"""
    ParticleInletBC{T} <: AbstractBoundaryCondition
    
Particle injection boundary condition.
"""
struct ParticleInletBC{T} <: AbstractBoundaryCondition
    injection_rate::T  # particles/s
    particle_diameter::T
    particle_density::T
    injection_velocity::Vector{T}
    
    function ParticleInletBC(rate::T, d::T, ρ::T, U::Vector{T}) where T
        new{T}(rate, d, ρ, U)
    end
end
# ============================================================================
# BOUNDARY CONDITION APPLICATION AND VALIDATION FUNCTIONS
# ============================================================================

"""
    apply_boundary_condition!(A, b, bc, face_data, field_data, time)
    
Apply boundary condition to linear system matrix A and right-hand side b.
"""
function apply_boundary_condition!(A, b, bc::AbstractBoundaryCondition, face_data, field_data, time::Float64=0.0)
    if bc isa DirichletBC
        apply_dirichlet_bc!(A, b, bc, face_data, field_data, time)
    elseif bc isa NeumannBC
        apply_neumann_bc!(A, b, bc, face_data, field_data, time)
    elseif bc isa RobinBC
        apply_robin_bc!(A, b, bc, face_data, field_data, time)
    elseif bc isa NoSlipWallBC
        apply_noslip_wall_bc!(A, b, bc, face_data, field_data)
    elseif bc isa FixedValueBC
        apply_fixed_value_bc!(A, b, bc, face_data, field_data)
    elseif bc isa ZeroGradientBC
        apply_zero_gradient_bc!(A, b, bc, face_data, field_data)
    else
        @warn "Boundary condition type $(typeof(bc)) not implemented, using zero gradient"
        apply_zero_gradient_bc!(A, b, ZeroGradientBC(), face_data, field_data)
    end
end

function apply_dirichlet_bc!(A, b, bc::DirichletBC, face_data, field_data, time::Float64)
    # Get boundary value (may be time/space dependent)
    value = evaluate_bc_value(bc, face_data, time)
    
    # Apply to matrix system
    for face_id in face_data.face_ids
        cell_id = face_data.owner_cells[face_id]
        
        # Set diagonal coefficient to 1
        A[cell_id, cell_id] = 1.0
        
        # Set RHS to boundary value
        b[cell_id] = value
        
        # Zero out other matrix coefficients for this cell
        A[cell_id, :] .= 0.0
        A[cell_id, cell_id] = 1.0
    end
end

function apply_neumann_bc!(A, b, bc::NeumannBC, face_data, field_data, time::Float64)
    # Get gradient value
    gradient = evaluate_bc_gradient(bc, face_data, time)
    
    # Apply gradient to RHS
    for face_id in face_data.face_ids
        cell_id = face_data.owner_cells[face_id]
        face_area = face_data.areas[face_id]
        
        # Add gradient contribution to RHS
        b[cell_id] += gradient * face_area
    end
end

function apply_robin_bc!(A, b, bc::RobinBC, face_data, field_data, time::Float64)
    # Robin BC: α·φ + β·(∂φ/∂n) = γ
    for face_id in face_data.face_ids
        cell_id = face_data.owner_cells[face_id]
        face_area = face_data.areas[face_id]
        distance = face_data.distances[face_id]
        
        # Modify matrix coefficients
        coeff_contribution = bc.β * face_area / distance
        A[cell_id, cell_id] += bc.α + coeff_contribution
        
        # Modify RHS
        b[cell_id] += bc.γ
    end
end

function apply_noslip_wall_bc!(A, b, bc::NoSlipWallBC, face_data, field_data)
    # No-slip: velocity = 0
    for face_id in face_data.face_ids
        cell_id = face_data.owner_cells[face_id]
        
        # Set velocity to zero
        A[cell_id, cell_id] = 1.0
        b[cell_id] = 0.0
        
        # Zero out other coefficients
        A[cell_id, :] .= 0.0
        A[cell_id, cell_id] = 1.0
    end
end

function apply_fixed_value_bc!(A, b, bc::FixedValueBC, face_data, field_data)
    # Fixed value boundary condition
    for face_id in face_data.face_ids
        cell_id = face_data.owner_cells[face_id]
        
        A[cell_id, cell_id] = 1.0
        b[cell_id] = bc.value
        
        A[cell_id, :] .= 0.0
        A[cell_id, cell_id] = 1.0
    end
end

function apply_zero_gradient_bc!(A, b, bc::ZeroGradientBC, face_data, field_data)
    # Zero gradient: ∂φ/∂n = 0
    # No additional contribution to matrix system
    # (Natural boundary condition)
end

"""
    evaluate_bc_value(bc, face_data, time)
    
Evaluate boundary condition value at specified time and location.
"""
function evaluate_bc_value(bc::DirichletBC, face_data, time::Float64)
    value = bc.value
    
    # Apply time dependence if present
    if bc.time_dependence !== nothing
        value = bc.time_dependence(time, value)
    end
    
    # Apply space dependence if present
    if bc.space_dependence !== nothing
        for (i, face_id) in enumerate(face_data.face_ids)
            center = face_data.centers[face_id]
            value = bc.space_dependence(center, value)
        end
    end
    
    return value
end

function evaluate_bc_value(bc::FixedValueBC, face_data, time::Float64)
    return bc.value
end

function evaluate_bc_value(bc::LinearRampBC, face_data, time::Float64)
    if time <= bc.start_time
        return bc.start_value
    elseif time >= bc.end_time
        return bc.end_value
    else
        # Linear interpolation
        t_norm = (time - bc.start_time) / (bc.end_time - bc.start_time)
        return bc.start_value + t_norm * (bc.end_value - bc.start_value)
    end
end

function evaluate_bc_value(bc::TableBC, face_data, time::Float64)
    # Find appropriate table entry
    for i in 1:length(bc.table_data)-1
        t1, val1 = bc.table_data[i]
        t2, val2 = bc.table_data[i+1]
        
        if t1 <= time <= t2
            if bc.interpolation_method == :linear
                # Linear interpolation
                t_norm = (time - t1) / (t2 - t1)
                return val1 + t_norm * (val2 - val1)
            elseif bc.interpolation_method == :nearest
                return time - t1 < t2 - time ? val1 : val2
            end
        end
    end
    
    # Outside table range - return closest value
    if time < bc.table_data[1][1]
        return bc.table_data[1][2]
    else
        return bc.table_data[end][2]
    end
end

"""
    evaluate_bc_gradient(bc, face_data, time)
    
Evaluate boundary condition gradient.
"""
function evaluate_bc_gradient(bc::NeumannBC, face_data, time::Float64)
    gradient = bc.gradient
    
    if bc.time_dependence !== nothing
        gradient = bc.time_dependence(time, gradient)
    end
    
    return gradient
end

"""
    validate_boundary_condition(bc, field_type, physics_type)
    
Validate that boundary condition is appropriate for field and physics types.
"""
function validate_boundary_condition(bc::AbstractBoundaryCondition, field_type::Symbol, physics_type::Symbol)
    # Basic validation rules
    
    if field_type == :vector && bc isa FixedTemperatureBC
        @warn "Temperature BC applied to vector field - this may not be intended"
        return false
    end
    
    if field_type == :scalar && bc isa NoSlipWallBC
        @warn "No-slip wall BC applied to scalar field - use zero gradient instead"
        return false
    end
    
    if physics_type == :incompressible && bc isa SubsonicInletBC
        @warn "Compressible BC used in incompressible flow - consider using fixed value instead"
        return false
    end
    
    # All other combinations are valid by default
    return true
end

"""
    update_boundary_values!(field, bc, mesh, time)
    
Update field boundary values based on boundary condition.
"""
function update_boundary_values!(field, bc::AbstractBoundaryCondition, mesh, time::Float64=0.0)
    # Update boundary field values
    for patch in mesh.boundary_patches
        if haskey(field.boundary_conditions, patch.name)
            patch_bc = field.boundary_conditions[patch.name]
            
            if patch_bc == bc
                # Update values for this patch
                for face_id in patch.faces
                    # Get face data
                    face_data = get_face_data(mesh, face_id)
                    
                    # Evaluate BC value
                    new_value = evaluate_bc_value(bc, face_data, time)
                    
                    # Update field boundary value
                    field.boundary_values[patch.name] = new_value
                end
            end
        end
    end
end

"""
    get_boundary_gradient(field, patch_name, mesh)
    
Calculate boundary gradient for a field at specified patch.
"""
function get_boundary_gradient(field, patch_name::Symbol, mesh)
    patch = mesh.boundary_patches[patch_name]
    gradients = Float64[]
    
    for face_id in patch.faces
        owner_cell = mesh.faces[face_id].owner
        neighbor_value = get(field.boundary_values, patch_name, 0.0)
        cell_value = field.data[owner_cell]
        
        # Calculate gradient
        distance = norm(mesh.faces[face_id].center - mesh.cells[owner_cell].center)
        gradient = (neighbor_value - cell_value) / distance
        
        push!(gradients, gradient)
    end
    
    return gradients
end

"""
    interpolate_boundary_value(field, patch_name, location, mesh)
    
Interpolate field value at boundary location.
"""
function interpolate_boundary_value(field, patch_name::Symbol, location::Vector{Float64}, mesh)
    patch = mesh.boundary_patches[patch_name]
    
    # Simple inverse distance weighting
    weights = Float64[]
    values = Float64[]
    
    for face_id in patch.faces
        face_center = mesh.faces[face_id].center
        distance = norm(location - face_center)
        
        if distance < 1e-12
            # Exact match
            return get(field.boundary_values, patch_name, 0.0)
        end
        
        weight = 1.0 / distance^2
        push!(weights, weight)
        push!(values, get(field.boundary_values, patch_name, 0.0))
    end
    
    # Weighted average
    total_weight = sum(weights)
    weighted_value = sum(weights .* values) / total_weight
    
    return weighted_value
end

# ============================================================================
# BOUNDARY CONDITION REGISTRY FUNCTIONS
# ============================================================================

"""
    @bc_register name bc_type info
    
Register a boundary condition type in the global registry.
"""
macro bc_register(name, bc_type, info)
    quote
        BC_REGISTRY.conditions[$(QuoteNode(name))] = $(esc(bc_type))
        BC_REGISTRY.info[$(QuoteNode(name))] = $(esc(info))
        
        # Add common aliases
        if $(QuoteNode(name)) == :DirichletBC
            BC_REGISTRY.aliases[:fixedValue] = :DirichletBC
            BC_REGISTRY.aliases[:fixed] = :DirichletBC
        elseif $(QuoteNode(name)) == :NeumannBC
            BC_REGISTRY.aliases[:zeroGradient] = :NeumannBC
            BC_REGISTRY.aliases[:gradient] = :NeumannBC
        end
    end
end

"""
    list_boundary_conditions()
    
List all available boundary condition types.
"""
function list_boundary_conditions()
    println("📋 Available Boundary Conditions ($(length(BC_REGISTRY.conditions)) types)")
    println("=" ^ 80)
    
    # Group by category
    categories = Dict(
        "Core Mathematical" => [:DirichletBC, :NeumannBC, :RobinBC, :MixedBC],
        "OpenFOAM Compatible" => [:FixedValueBC, :ZeroGradientBC, :InletOutletBC, :TotalPressureBC],
        "Wall Conditions" => [:NoSlipWallBC, :SlipWallBC, :MovingWallBC, :WallFunctionBC],
        "Symmetry & Periodicity" => [:SymmetryBC, :CyclicBC, :PeriodicBC],
        "Advanced" => [:LinearRampBC, :TableBC, :CodedBC, :CoupledBC],
        "Turbulence" => [:TurbulentInletBC, :KqRWallFunctionBC, :EpsilonWallFunctionBC],
        "Heat Transfer" => [:FixedTemperatureBC, :ConvectiveHeatFluxBC, :RadiationBC],
        "Multiphase" => [:AlphaInletBC, :SurfaceTensionBC, :ContactAngleBC],
        "Compressible Flow" => [:SubsonicInletBC, :SupersonicInletBC, :SubsonicOutletBC],
        "Particles" => [:ParticleWallBC, :ParticleInletBC]
    )
    
    for (category, bc_names) in categories
        println("\n$category:")
        for bc_name in bc_names
            if haskey(BC_REGISTRY.conditions, bc_name)
                info = get(BC_REGISTRY.info, bc_name, nothing)
                if info !== nothing
                    println("  • $bc_name - $(info.description)")
                else
                    println("  • $bc_name")
                end
            end
        end
    end
    
    println("\nTotal: $(length(BC_REGISTRY.conditions)) boundary condition types")
end

"""
    get_bc_info(bc_name)
    
Get detailed information about a boundary condition type.
"""
function get_bc_info(bc_name::Symbol)
    if haskey(BC_REGISTRY.info, bc_name)
        info = BC_REGISTRY.info[bc_name]
        
        println("🔍 Boundary Condition: $bc_name")
        println("=" ^ 50)
        println("Description: $(info.description)")
        println("Field Types: $(join(info.field_types, ", "))")
        println("Physics Types: $(join(info.physics_types, ", "))")
        println("OpenFOAM Equivalent: $(info.openfoam_equivalent)")
        
        if !isempty(info.examples)
            println("\nExamples:")
            for example in info.examples
                println("  $example")
            end
        end
    else
        @warn "Boundary condition $bc_name not found in registry"
    end
end

# ============================================================================
# INITIALIZATION AND REGISTRATION
# ============================================================================

function __init__()
    # Register core boundary conditions with metadata
    
    dirichlet_info = BoundaryConditionInfo(
        "DirichletBC",
        "Fixed value boundary condition: φ = specified_value",
        [:scalar, :vector, :tensor],
        [:incompressible, :compressible, :turbulent, :thermal],
        "fixedValue",
        [bc -> bc.value !== nothing],
        ["DirichletBC(1.0)", "DirichletBC([1.0, 0.0, 0.0])"]
    )
    
    neumann_info = BoundaryConditionInfo(
        "NeumannBC", 
        "Fixed gradient boundary condition: ∂φ/∂n = specified_gradient",
        [:scalar, :vector, :tensor],
        [:incompressible, :compressible, :turbulent, :thermal],
        "zeroGradient",
        [bc -> bc.gradient !== nothing],
        ["NeumannBC(0.0)", "NeumannBC([0.0, 0.1, 0.0])"]
    )
    
    @bc_register DirichletBC DirichletBC dirichlet_info
    @bc_register NeumannBC NeumannBC neumann_info
    
    println("✅ Boundary condition registry initialized with $(length(BC_REGISTRY.conditions)) types")
end

end # module BoundaryConditions
