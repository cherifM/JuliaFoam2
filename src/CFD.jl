# src/CFD.jl - Main module file
module CFD

# Re-export all submodules
export CFDCore, Numerics, Physics, Solvers, Utilities
export AMI, MovingMesh, VortexIdentification, RotorDynamics, DroneMeshGenerator, VTKOutput

# Include all submodules
include("Core/CFDCore.jl")
include("Numerics/Numerics.jl")
include("Physics/Physics.jl")
include("Utilities/Utilities.jl")
include("Solvers/Solvers.jl")

# Include drone simulation modules
include("Mesh/AMI.jl")
include("Mesh/MovingMesh.jl")
include("PostProcessing/VortexIdentification.jl")
include("Physics/RotorDynamics.jl")
include("Mesh/DroneMeshGenerator.jl")
include("IO/VTKOutput.jl")

using .CFDCore
using .Numerics
using .Physics
using .Solvers
using .Utilities
using .AMI
using .MovingMesh
using .VortexIdentification
using .RotorDynamics
using .DroneMeshGenerator
using .VTKOutput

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
export φ, ρ, 𝐮  # Field type aliases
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

end # module CFD
