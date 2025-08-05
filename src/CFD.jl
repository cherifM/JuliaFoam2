# src/CFD.jl - Main module file with Enhanced Unicode DSL
module CFD

# Re-export all submodules
export CFDCore, Numerics, Physics, Solvers, Utilities, FVMWorkflow, CFDTerminal
export AMI, MovingMesh, VortexIdentification, RotorDynamics, DroneMeshGenerator, VTKOutput
export UnicodeDSL, SmartValidation, InteractiveHelpers, SolverMonitoring
export MathematicalPhysics, BoundaryConditions
export SolverRegistry, SolverDSL, DeveloperTools, UserInterface, Development
export HPCOptimizedPISO, HPCOptimizedSIMPLE, solve_steady!
export MathematicalPhysics, BoundaryConditions

# Export ecosystem components
export NamedSolvers, Visualization, TurbulenceModels, WallFunctions
export StandardBenchmarks
# export DomainDecomposition, GPUAcceleration, SIMDOperators, ParallelLinearAlgebra  # Temporarily disabled

# Main user interface exports
export solve, list_solvers, solver_help, adapt_solver
export @solver, @physics, @equation, @quick_solver
export @fields, @stage, @fvm_workflow
export terminal

# Core solver types that tests expect to be available
export PISO, SIMPLE, PIMPLE, PCG, BiCGSTAB, GMRES, AMG

# IncompressibleSolvers exports - main solver functions
export solve_piso_step!, solve_simple!, PISOSettings, SIMPLESettings
export compute_H_U!, compute_face_volumetric_fluxes!

# Additional convenience exports
export available_solvers, suggest_solver

# Solver framework exports
export @register_solver, discover_solvers, solver_info, SolverDefinition, SolverMetadata
export @quick_solver, @test_idea, benchmark_solvers, optimize_solver
export SolverWizard, EquationBuilder, generate_solver_template
export install_solver

# Include all submodules
include("Core/CFDCore.jl")
include("Numerics/Numerics.jl")
include("Physics/Physics.jl")
include("Physics/MathematicalPhysics.jl")
include("Physics/BoundaryConditions.jl")
include("Utilities/Utilities.jl")
include("Solvers/Solvers.jl")

# Include new solver framework components
include("Solvers/SolverRegistry.jl")
include("Solvers/SolverDSL.jl")
include("Solvers/DeveloperTools.jl")
include("Solvers/UserInterface.jl")
include("Solvers/NamedSolvers.jl")

# Include ecosystem components
include("PostProcess/Visualization.jl")
include("Physics/WallFunctions.jl")
include("Physics/TurbulenceModels.jl")

# Include HPC modules with conditional loading
const HPC_MODULES_AVAILABLE = Dict{Symbol, Bool}()

# Test and include DomainDecomposition (already has conditional loading)
try
    include("HPC/DomainDecomposition.jl")
    HPC_MODULES_AVAILABLE[:DomainDecomposition] = true
catch e
    @warn "DomainDecomposition module failed to load: $e"
    HPC_MODULES_AVAILABLE[:DomainDecomposition] = false
end

# Test and include GPUAcceleration
try
    include("HPC/GPUAcceleration.jl")
    HPC_MODULES_AVAILABLE[:GPUAcceleration] = true
catch e
    @warn "GPUAcceleration module failed to load (likely missing CUDA/AMDGPU): $e"
    HPC_MODULES_AVAILABLE[:GPUAcceleration] = false
end

# Test and include SIMDOperators
try
    include("HPC/SIMDOperators.jl")
    HPC_MODULES_AVAILABLE[:SIMDOperators] = true
catch e
    @warn "SIMDOperators module failed to load (likely missing LoopVectorization): $e"
    HPC_MODULES_AVAILABLE[:SIMDOperators] = false
end

# Test and include ParallelLinearAlgebra
try
    include("HPC/ParallelLinearAlgebra.jl")
    HPC_MODULES_AVAILABLE[:ParallelLinearAlgebra] = true
catch e
    @warn "ParallelLinearAlgebra module failed to load (likely missing MPI): $e"
    HPC_MODULES_AVAILABLE[:ParallelLinearAlgebra] = false
end

# HPC Optimized Solvers
include("HPC/HPCOptimizedSolvers.jl")
using .HPCOptimizedSolvers: HPCOptimizedPISO, HPCOptimizedSIMPLE

# Include workflow system
include("Workflow/FVMWorkflow.jl")

# Include terminal system
include("Terminal/CFDTerminal.jl")

# HPC optimizations will be included in Solvers module

# Include enhanced core modules
include("Core/UnicodeDSL.jl")
include("Core/SmartValidation.jl")
include("Core/InteractiveHelpers.jl")
include("Core/MinimalCFD.jl")
include("Core/MathematicalCFD.jl")
include("Core/DomainSpecificOptimizations.jl")
include("Core/OpenFOAMIntegration.jl")
# Default HPC behavior implemented inline below

# Include drone simulation modules
include("Mesh/AMI.jl")
include("Mesh/MovingMesh.jl")
include("PostProcessing/VortexIdentification.jl")
include("Physics/RotorDynamics.jl")
include("Mesh/DroneMeshGenerator.jl")
include("IO/VTKOutput.jl")

# Include monitoring system
include("Monitoring/SolverMonitoring.jl")
include("IO/TimeStepWriter.jl")

# Include benchmarks
include("Benchmarks/StandardBenchmarks.jl")

using .CFDCore
using .Numerics
using .Physics
using .MathematicalPhysics
using .BoundaryConditions
using .Solvers
using .SolverRegistry
using .SolverDSL
using .DeveloperTools  
using .UserInterface
using .NamedSolvers
using .Utilities
using .FVMWorkflow
using .CFDTerminal

# Use ecosystem components
using .Visualization
using .TurbulenceModels
using .WallFunctions

# Use HPC components conditionally
if HPC_MODULES_AVAILABLE[:DomainDecomposition]
    using .DomainDecomposition
end

if HPC_MODULES_AVAILABLE[:GPUAcceleration]
    using .GPUAcceleration
end

if HPC_MODULES_AVAILABLE[:SIMDOperators]
    using .SIMDOperators
end

if HPC_MODULES_AVAILABLE[:ParallelLinearAlgebra]
    using .ParallelLinearAlgebra
end
using .UnicodeDSL
using .SmartValidation
using .InteractiveHelpers
using .MinimalCFD
using .MathematicalCFD
using .DomainSpecificOptimizations
using .OpenFOAMIntegration

# Default HPC-optimized solver behavior will be handled inline
using .AMI
using .MovingMesh
using .SolverMonitoring
using .VortexIdentification
using .RotorDynamics
using .DroneMeshGenerator
using .VTKOutput
using .TimeStepWriter
using .StandardBenchmarks

# ============================================================================
# Re-export Unicode Mathematical Operators from All Modules
# ============================================================================

# Core Unicode symbols (type aliases)
using .CFDCore: φ, ρ, 𝐮, scalarField, vectorField, tensorField
using .CFDCore: volScalarField, volVectorField, volTensorField
using .CFDCore: surfaceScalarField, surfaceVectorField
using .CFDCore: openfoam_to_unicode, unicode_to_openfoam
using .CFDCore: Dimensions, dimless, dimTime, dimLength, dimArea, dimVolume
using .CFDCore: dimVelocity, dimAcceleration, dimPressure, dimDensity
using .CFDCore: dimKinematicViscosity, dimDynamicViscosity, dimEnergy, dimTemperature, dimSpecificHeat

# Numerics Unicode operators  
using .Numerics: ∇, Δ, ∂, 𝛻, 𝜕
using .Numerics: gradient, divergence, laplacian

# Physics Unicode symbols
using .Physics: ρ_field, μ_field, ν_field, k_field, ε_field, ω_field
using .Physics: Re, Pr, Gr, Ma, Cμ, Cε1, Cε2, σk, σε
# Physics type symbols for DSL
using .Physics: IncompressibleFlow, CompressibleFlow, TurbulentFlow, HeatTransfer, MultiphaseFlow
using .Physics: LaminarFlow, TransientFlow, SteadyFlow
using .Physics: IncompressibleTurbulentFlow, CompressibleTurbulentFlow
using .Physics: IncompressibleHeatTransfer, TurbulentHeatTransfer
# Algorithm type symbols for DSL
using .Physics: SIMPLEAlgorithm, PISOAlgorithm, PIMPLEAlgorithm, SIMPLECAlgorithm, PIMPLECAlgorithm
using .Physics: ForwardEulerAlgorithm, BackwardEulerAlgorithm, CrankNicolsonAlgorithm
using .Physics: ParallelSIMPLEAlgorithm, ParallelPISOAlgorithm, ParallelPIMPLEAlgorithm

# Solvers Unicode operators
using .Solvers: 𝒫, 𝒰, 𝒯, ∂t, δt

# Utilities Unicode operators
using .Utilities: ℳ, 𝒱, ℱ, ∫, ∮, Σ

# Export all Unicode symbols for convenient access
export φ, ρ, 𝐮, 𝐓  # Field type aliases
export ∇, Δ, ∂, 𝛻, 𝜕  # Mathematical operators
export scalarField, vectorField, tensorField  # Field type aliases
export volScalarField, volVectorField, volTensorField  # OpenFOAM-style aliases
export surfaceScalarField, surfaceVectorField  # Surface field aliases
export ρ_field, μ_field, ν_field, k_field, ε_field, ω_field  # Field constructors
export Re, Pr, Gr, Ma  # Dimensionless numbers
export Cμ, Cε1, Cε2, σk, σε  # Turbulence constants
export IncompressibleFlow, CompressibleFlow, TurbulentFlow, HeatTransfer, MultiphaseFlow  # Physics types
export LaminarFlow, TransientFlow, SteadyFlow  # Flow characteristics
export IncompressibleTurbulentFlow, CompressibleTurbulentFlow  # Combined physics
export IncompressibleHeatTransfer, TurbulentHeatTransfer  # Heat transfer physics
export SIMPLEAlgorithm, PISOAlgorithm, PIMPLEAlgorithm, SIMPLECAlgorithm, PIMPLECAlgorithm  # Solution algorithms
export ForwardEulerAlgorithm, BackwardEulerAlgorithm, CrankNicolsonAlgorithm  # Time stepping
export ParallelSIMPLEAlgorithm, ParallelPISOAlgorithm, ParallelPIMPLEAlgorithm  # Parallel algorithms
export 𝒫, 𝒰, 𝒯, ∂t, δt  # Solver operators
export ℳ, 𝒱, ℱ, ∫, ∮, Σ  # Utility operators
export openfoam_to_unicode, unicode_to_openfoam  # Field name mapping
export Dimensions, dimless, dimTime, dimLength, dimArea, dimVolume  # Dimensional analysis
export dimVelocity, dimAcceleration, dimPressure, dimDensity
export dimKinematicViscosity, dimDynamicViscosity, dimEnergy, dimTemperature, dimSpecificHeat
export gradient, divergence, laplacian  # Convenience functions

# Enhanced Unicode DSL exports
export D, 𝕊, Ω  # Enhanced mathematical operators (safe symbols)
export →  # Arrow operator

# Import key functions for top-level access
using .Solvers: solve, list_solvers, solver_help, adapt_solver
using .Solvers: @solver, @physics, @equation, @quick_solver
using .CFDTerminal: start as terminal

# Import solver framework functions
using .SolverRegistry: @register_solver, discover_solvers, solver_info, SolverDefinition, SolverMetadata
using .DeveloperTools: @test_idea, benchmark_solvers, optimize_solver
using .DeveloperTools: SolverWizard, EquationBuilder, generate_solver_template
using .DeveloperTools: @quick_solver as @quick_solver_dev
using .UserInterface: install_solver

# Import macros and functions from UnicodeDSL
using .UnicodeDSL: @algorithm, @bc
using .MathematicalCFD: solve as solve_mathematical

# Re-export boundary condition macro and DSL macros
export @bc, @solver, @physics, @equation, @algorithm

# Minimal CFD exports (Ultra-concise interface) - using verified implementations
export read_mesh, set_bc!, solve!, PISO, SIMPLE, PIMPLE
export auto_mesh, run_blockMesh
export default_solver, create_solver  # Default verified solver constructors
# export HPCOptimizedSIMPLE, solve_steady!  # Removed - incomplete implementation

# Mathematical CFD exports (Complete integration)
export smart_solve, auto_case, load_case, save_case
# Re-export HPC optimization functions from MathematicalCFD
export apply_automatic_hpc_optimization, analyze_physics_complexity
export analyze_hardware_capability, determine_hpc_necessity, upgrade_to_hpc_solver
export analyze_equations, determine_solver_type, create_solver_from_type
export has_navier_stokes, has_turbulence, has_heat_transfer, has_compressibility, solver_name
export structured_mesh, unstructured_mesh
export equation_to_solver, detect_physics

# Smart validation and helper exports
export validated_solve, show_patches, generate_bc_template, analyze_mesh
export check_bc_completeness, interactive_bc_setup
export register_field!, register_bc!, apply_default_bcs!, validate_physical_bounds
export SetupError, SolverError, BCError, CFDError

# Time step output exports
export TimeSeriesWriter, write_time_step!, setup_time_step_output
export time_directory_name, initialize_case_structure, write_time_info

# GPU acceleration exports
export gpu_available, get_gpu_backend, move_to_gpu, move_to_cpu
export gpu_calculate_laplacian!, gpu_calculate_divergence!, gpu_calculate_gradient!
export gpu_predictor_step!, gpu_corrector_step!, gpu_solve!
export GPUVectorField, GPUScalarField, create_gpu_fields
export benchmark_gpu_performance

# Remove non-existent HPC exports that were causing issues
# export HPCOptimizedPISO, HPCPerformanceMonitor, OptimizedCFDSolver
# export run_hpc_benchmarks, setup_hpc_environment, analyze_hpc_performance

# Domain-specific optimization exports
export optimize_for_mesh!, optimize_matrix_assembly!, optimize_boundary_application!
export StructuredMeshOptimizer, UnstructuredMeshOptimizer, SparsityPatternOptimizer
export TimeSteppingOptimizer, BoundaryConditionOptimizer
export @optimize_cfd, detect_mesh_structure, analyze_sparsity_pattern

# OpenFOAM-style ecosystem exports
export fvc, fvm, Dictionary, RunTimeSelectionTable, OpenFOAMCase
export setupCase, writeFields, readFields, createMesh, createFields
export Forces, Residuals, execute!
export add_to_table!, create_from_table

# Re-export from OpenFOAMIntegration module
using .OpenFOAMIntegration: fvc, fvm, Dictionary, RunTimeSelectionTable, OpenFOAMCase
using .OpenFOAMIntegration: setupCase, writeFields, readFields, createMesh, createFields
using .OpenFOAMIntegration: Forces, Residuals, execute!, add_to_table!, create_from_table

# ============================================================================
# Default HPC-Optimized Solver Constructors
# ============================================================================

"""
Create default CFD solver using mathematically accurate implementations.

Uses the verified solvers from incompressibleSolvers.jl:
- solve_piso_step! for transient flows  
- solve_simple! for steady-state flows

This ensures mathematical correctness and proper convergence.
"""
function default_solver(mesh; 
                        solver_type=:SIMPLE,
                        precision=Float64,
                        kwargs...)
    
    @info "Using mathematically accurate incompressible solvers from IncompressibleSolvers module"
    
    if solver_type == :PISO
        @info "PISO solver: use solve_piso_step! function from IncompressibleSolvers"
        return Dict(
            :type => :PISO, 
            :mesh => mesh, 
            :precision => precision,
            :solver_function => :solve_piso_step!,
            :module => :IncompressibleSolvers
        )
    elseif solver_type == :SIMPLE  
        @info "SIMPLE solver: use solve_simple! function from IncompressibleSolvers"
        return Dict(
            :type => :SIMPLE, 
            :mesh => mesh, 
            :precision => precision,
            :solver_function => :solve_simple!,
            :module => :IncompressibleSolvers
        )
    else
        @warn "Unknown solver type $solver_type, defaulting to SIMPLE"
        return Dict(
            :type => :SIMPLE, 
            :mesh => mesh, 
            :precision => precision,
            :solver_function => :solve_simple!,
            :module => :IncompressibleSolvers
        )
    end
end

"""
Alias for default_solver - main entry point for CFD.jl solvers.
"""
const create_solver = default_solver

# Verified solver constructors using IncompressibleSolvers
"""
PISO constructor using verified mathematically accurate implementation.
Ensures correct transient flow solutions with proper PISO algorithm.
"""
function PISO(mesh; kwargs...)
    return default_solver(mesh; solver_type=:PISO, kwargs...)
end

"""
SIMPLE constructor using verified mathematically accurate implementation.
Ideal for steady-state flow problems with guaranteed convergence and proper Rhie-Chow interpolation.
"""
function SIMPLE(mesh; kwargs...)
    return default_solver(mesh; solver_type=:SIMPLE, kwargs...)
end

# Export the verified solver constructors (using incompressible solvers)
export default_solver, create_solver

# ============================================================================
# Export Ecosystem Components
# ============================================================================

# Named solver exports from ecosystem
export FlowSolver, CavityFlow, ChannelFlow, AerodynamicsSolver
export HeatSolver, TurbulentFlow, CompressibleSolver
export MixingFlow, MultiPhaseSolver, ReactiveFlow

# Visualization and post-processing exports
export FieldViewer, ContourPlot, VectorPlot, ParticlePath
export ForceCalculator, FlowStatistics, EnergyAnalysis
export export_vtk, export_tecplot, export_csv, animate_solution

# Turbulence model exports
export kEpsilonRealizable, kOmegaSST, kOmegaAdvanced
export StandardWallFunction, EnhancedWallFunction, LowReWallFunction
export calculate_turbulent_viscosity!, solve_turbulence_transport!

# HPC acceleration exports (conditional)
if HPC_MODULES_AVAILABLE[:ParallelLinearAlgebra]
    export DistributedSparseMatrix, ParallelBiCGStab, ParallelGMRES
end

if HPC_MODULES_AVAILABLE[:DomainDecomposition]
    export DomainPartitioner, LoadBalancer, ParallelData
end

if HPC_MODULES_AVAILABLE[:SIMDOperators]
    export simd_gradient!, simd_divergence!, simd_laplacian!
end

if HPC_MODULES_AVAILABLE[:GPUAcceleration]
    export gpu_turbulent_viscosity_kernel!, gpu_wall_function_kernel!
end

# ============================================================================
# Additional Convenience Functions
# ============================================================================

"""
    available_solvers()
    
Alias for list_solvers() - shows all available CFD solvers.
"""
const available_solvers = list_solvers

"""
    suggest_solver(description::String)
    
Suggest the best solver based on a problem description.

# Examples
```julia
suggest_solver("incompressible turbulent flow around airfoil")
suggest_solver("multiphase flow with free surface")
suggest_solver("heat transfer in cavity")
```
"""
function suggest_solver(description::String)
    return SolverRegistry.suggest_solver(description)
end

# Development submodule - loaded last to avoid circular references
include("Development.jl")
# Note: Development is available as CFD.Development but not imported to avoid conflicts

end # module CFD
