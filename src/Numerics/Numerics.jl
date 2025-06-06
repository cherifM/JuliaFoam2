# src/Numerics/Numerics.jl
module Numerics

export AbstractScheme, AbstractGradientScheme, AbstractDivergenceScheme
export AbstractInterpolationScheme, AbstractLaplacianScheme, AbstractConvectionScheme
export GaussGradient, LeastSquaresGradient, GreenGaussGradient, GaussDivergence
export LinearInterpolation, UpwindInterpolation, CentralDifferencing
export DefaultFvcLaplacian, GaussLaplacian, StandardConvectionScheme
export fvc, fvm

using ..CFDCore # To access CFD.CFDCore types like Field, ScalarField, AbstractMesh etc.
using LinearAlgebra
using SparseArrays
using StaticArrays # For SVector

# Abstract scheme types
abstract type AbstractScheme end
abstract type AbstractGradientScheme <: AbstractScheme end
abstract type AbstractDivergenceScheme <: AbstractScheme end
abstract type AbstractInterpolationScheme <: AbstractScheme end
abstract type AbstractLaplacianScheme <: AbstractScheme end
abstract type AbstractConvectionScheme <: AbstractScheme end

# Gradient schemes
struct GaussGradient <: AbstractGradientScheme end
struct GaussDivergence <: AbstractDivergenceScheme end
struct LeastSquaresGradient <: AbstractGradientScheme end
struct GreenGaussGradient <: AbstractGradientScheme end

# Interpolation schemes
struct LinearInterpolation <: AbstractInterpolationScheme end
struct UpwindInterpolation <: AbstractInterpolationScheme end
struct CentralDifferencing <: AbstractInterpolationScheme end

# Laplacian schemes (add concrete types as needed)
struct DefaultFvcLaplacian <: AbstractLaplacianScheme end # Placeholder for fvc.laplacian
struct GaussLaplacian <: AbstractLaplacianScheme end

# Convection schemes
struct StandardConvectionScheme{I<:AbstractInterpolationScheme} <: AbstractConvectionScheme
    interpolation_scheme::I # e.g., UpwindInterpolation or CentralDifferencing
end

include("fvc.jl")

include("fvm.jl")

end # module Numerics
