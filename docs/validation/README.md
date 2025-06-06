# CFD.jl Validation Framework

This validation framework provides a systematic way to verify the correctness and accuracy of the CFD.jl package functionality. It implements a series of tests that validate the core numerical algorithms and physical models.

## Test Phases

The validation is organized into six progressive phases:

1. **Basic Mesh and Field Operations**
   - Mesh construction and quality metrics
   - Scalar and vector field initialization 
   - Boundary condition assignment

2. **Gradient and Divergence Operators**
   - Gradient calculation with convergence analysis
   - Divergence calculation for various vector fields
   - Verification against analytical solutions

3. **Laplacian Operator and Diffusion**
   - Laplacian operator accuracy tests
   - Steady diffusion problem with analytical solution

4. **Time-Dependent Problems**
   - Unsteady diffusion with analytical solution
   - Time integration schemes validation

5. **Convection-Diffusion**
   - 1D convection-diffusion with varying Peclet numbers
   - Comparison with analytical solutions

6. **Navier-Stokes (Incompressible Flow)**
   - Taylor-Green vortex decay test
   - Validation of velocity and pressure fields against analytical solutions

## Running the Validation Tests

You can run all validation phases or specific ones:

```julia
using CFD
include("validation/ValidationWorkflow.jl")
using .ValidationWorkflow

# Run all tests
results = run_all_tests()

# Run a specific phase
phase2_results = run_phase(2)
```

## Expected Output

Each test produces detailed diagnostic output including:

- Mesh quality metrics
- Numerical errors compared to analytical solutions
- Convergence rates
- Summary of passed/failed test cases

## Visualization

Some tests create visualizations of the results. Run with Plots.jl activated in your environment:

```julia
using Plots
# After running tests, you can generate visualization plots
```

## Requirements

- CFD.jl package
- Julia 1.6 or newer
- Dependencies: LinearAlgebra, Test, Printf, Plots, Statistics
