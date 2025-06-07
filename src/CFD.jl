# src/CFD.jl - Main module file with Enhanced Unicode DSL
module CFD

# Re-export all submodules
export CFDCore, Numerics, Physics, Solvers, Utilities
export AMI, MovingMesh, VortexIdentification, RotorDynamics, DroneMeshGenerator, VTKOutput
export UnicodeDSL, SmartValidation, InteractiveHelpers

# Include all submodules
include("Core/CFDCore.jl")
include("Numerics/Numerics.jl")
include("Physics/Physics.jl")
include("Utilities/Utilities.jl")
include("Solvers/Solvers.jl")

# Include enhanced core modules
include("Core/UnicodeDSL.jl")
include("Core/SmartValidation.jl")
include("Core/InteractiveHelpers.jl")
include("Core/MinimalCFD.jl")
include("Core/MathematicalCFD.jl")

# Include drone simulation modules
include("Mesh/AMI.jl")
include("Mesh/MovingMesh.jl")
include("PostProcessing/VortexIdentification.jl")
include("Physics/RotorDynamics.jl")
include("Mesh/DroneMeshGenerator.jl")
include("IO/VTKOutput.jl")
include("IO/TimeStepWriter.jl")

using .CFDCore
using .Numerics
using .Physics
using .Solvers
using .Utilities
using .UnicodeDSL
using .SmartValidation
using .InteractiveHelpers
using .MinimalCFD
using .MathematicalCFD
using .AMI
using .MovingMesh
using .VortexIdentification
using .RotorDynamics
using .DroneMeshGenerator
using .VTKOutput
using .TimeStepWriter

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
export 𝒫, 𝒰, 𝒯, ∂t, δt  # Solver operators
export ℳ, 𝒱, ℱ, ∫, ∮, Σ  # Utility operators
export openfoam_to_unicode, unicode_to_openfoam  # Field name mapping
export Dimensions, dimless, dimTime, dimLength, dimArea, dimVolume  # Dimensional analysis
export dimVelocity, dimAcceleration, dimPressure, dimDensity
export dimKinematicViscosity, dimDynamicViscosity, dimEnergy, dimTemperature, dimSpecificHeat
export gradient, divergence, laplacian  # Convenience functions

# Enhanced Unicode DSL exports
export D, 𝕊, Ω  # Enhanced mathematical operators (safe symbols)
export @equation, @solver, @physics, @algorithm  # Macros for defining equations and solvers
export solve, →  # Main solve function and arrow operator

# Import macros and functions from UnicodeDSL
using .UnicodeDSL: @equation, @solver, @physics, @algorithm, @bc
using .MathematicalCFD: solve

# Re-export boundary condition macro and solve function
export @bc

# Minimal CFD exports (Ultra-concise interface)
export read_mesh, set_bc!, solve!, PISO, SIMPLE, PIMPLE
export auto_mesh, run_blockMesh

# Mathematical CFD exports (Complete integration)
export smart_solve, auto_case, load_case, save_case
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

end # module CFD
