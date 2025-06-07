# CFD.jl - Revolutionary Mathematical CFD Framework

[![Build Status](https://github.com/your-username/CFD.jl/workflows/CI/badge.svg)](https://github.com/your-username/CFD.jl/actions)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

**CFD.jl** is a revolutionary Computational Fluid Dynamics framework that bridges **mathematical elegance** with **production CFD**. Write equations exactly like textbooks and get working OpenFOAM-compatible simulations with advanced parallel computing, turbulence modeling, and GPU acceleration.

## 🌟 Revolutionary Features

### ✨ **Mathematical Equation Syntax**
Write CFD equations exactly like textbooks:

```julia
using CFD

# Define physics with pure mathematical notation
@physics TurbulentFlow begin
    @equation momentum (∂𝐮/∂t + ∇⋅(𝐮⊗𝐮) = -∇p + ∇⋅((ν+νₜ)∇𝐮))
    @equation continuity (∇⋅𝐮 = 0)
    @equation tke (∂k/∂t + ∇⋅(𝐮k) = ∇⋅((ν+νₜ/σₖ)∇k) + 𝒫ₖ - ε)
end

@solver EnhancedDrone begin
    @physics TurbulentFlow
    @algorithm PIMPLE(outer=3, inner=2)
end

# Automatic conversion to working CFD simulation
solve("drone.foam", EnhancedDrone, time=10.0)
```

### ⚡ **Ultra-Minimal Interface**
Complete CFD simulation in under 20 lines:

```julia
using CFD

# Auto-create case with mesh (1 line!)
case_file = auto_mesh("cavity", (50, 50, 1))  # 2D case with automatic empty patches

# Auto-load mesh (runs blockMesh if needed)
mesh = read_mesh(case_file)

# One-line field creation with automatic 2D/3D handling
U = 𝐮(:U, mesh)  # Automatically sets empty BCs for 2D cases
p = φ(:p, mesh)  # OpenFOAM-style boundary condition management

# Ultra-concise boundary conditions
set_bc!(U, :wall, (0, 0, 0))      # No-slip wall
set_bc!(U, :inlet, (2.0, 0, 0))   # 2 m/s inlet
set_bc!(p, :outlet, 0.0)          # Reference pressure
# Empty patches (front/back) handled automatically!

# Complete PISO solver with auto-save
solve!(PISO(mesh), U, p, time=10.0, dt=0.001)
```

### 🚀 **Advanced Parallel Computing**
High-performance computing with modern algorithms:

```julia
# High-performance Krylov subspace solvers
using CFD.Solvers.LinearSolvers

# CGS: Fast for symmetric/mildly non-symmetric systems
solver = CGS(tol=1e-8, maxiter=1000, preconditioner=ILU())
result = solve!(solver, A, b)

# BiCG: Robust for general non-symmetric systems  
solver = BiCG(tol=1e-8, maxiter=1000, preconditioner=Jacobi())
result = solve!(solver, A, b)

# TFQMR: Most robust for difficult problems
solver = TFQMR(tol=1e-8, maxiter=1000)
result = solve!(solver, A, b)

# Traditional solvers with advanced preconditioning
amg_solver = AMG(tol=1e-8, cycle_type=:V, n_levels=5)
pcg_solver = PCG(tol=1e-8, preconditioner=ILUPreconditioner(A))
result = solve(pcg_solver, A, b)
```

### 🌪️ **Advanced Turbulence Modeling**
State-of-the-art turbulence models:

```julia
# k-epsilon turbulence model
turbulence = KEpsilonModel(C_mu=0.09, C_1=1.44, C_2=1.92)
nut = compute_turbulent_viscosity(k, epsilon, turbulence)

# Wall functions for near-wall treatment
y_plus = compute_y_plus(mesh, U, wall_patches)
apply_wall_functions!(nut, y_plus, wall_patches)

# Large Eddy Simulation (LES)
sgs_model = SmagorinskyModel(C_s=0.17)
nut_sgs = compute_sgs_viscosity(U, sgs_model, mesh)
```

### 🔄 **Moving Mesh & Rotor Dynamics**
Advanced mesh capabilities for complex geometries:

```julia
# Rigid body motion
translate_mesh!(mesh, SVector(1.0, 0.0, 0.0))
rotate_mesh!(mesh, π/6, SVector(0,0,1), origin)

# Arbitrary Mesh Interface (AMI)
ami = ArbitraryMeshInterface(source_patch, target_patch)
weights = calculate_ami_weights(ami)
interpolated_field = ami_interpolate(source_field, weights)

# Rotor dynamics with blade element momentum theory
rotor = Rotor(center, axis, radius=1.0, omega=100.0, num_blades=4)
thrust, torque = compute_rotor_forces(rotor, flow_field)
```

### 🎯 **High-Order Numerical Methods**
Advanced numerical schemes for accuracy:

```julia
# High-order discretization schemes
gradient_scheme = QUICK()  # 3rd order
limiter = VanLeerLimiter()  # TVD limiter
weno_scheme = WENO5()  # 5th order WENO

# Spectral methods (where applicable)
using FFTW
spectral_derivative = fft_derivative(field, mesh)
```

## 🚀 Quick Start

### Installation
Since CFD.jl is a local development package:

```bash
# Navigate to the CFD.jl directory
cd /path/to/jewJulia

# Start Julia with the project
julia --project=.

# Install dependencies and use CFD
julia> using Pkg; Pkg.instantiate()
julia> using CFD
```

### Verify Installation
```bash
# Run comprehensive test suite
julia --project=. test/runtests.jl

# Quick installation verification
julia --project=. test/unit/test_installation.jl

# Run validation suite
./validation/run_validation.sh
```

### First Simulation (3 minutes)
```julia
using CFD

# Define a simple solver
@solver TestSolver begin
    @equation momentum (∂𝐮/∂t + ∇⋅(𝐮⊗𝐮) = -∇p + ν∇²𝐮)
    @equation continuity (∇⋅𝐮 = 0)
    @algorithm PISO(correctors=2)
end

# Run simulation
solve("test.foam", TestSolver, time=1.0)
```

## 📁 Project Structure

```
CFD.jl/
├── src/                          # Core framework code
│   ├── CFD.jl                   # Main module
│   ├── Core/                    # Core functionality
│   │   ├── CFDCore.jl          # Basic types and interfaces
│   │   ├── UnicodeDSL.jl       # Mathematical equation syntax
│   │   ├── MinimalCFD.jl       # Ultra-minimal interface
│   │   ├── MathematicalCFD.jl  # Smart integration layer
│   │   ├── SmartValidation.jl  # Intelligent error handling
│   │   └── InteractiveHelpers.jl # User-friendly tools
│   ├── Numerics/               # Numerical methods
│   │   ├── Numerics.jl         # Core numerics
│   │   ├── fvc.jl              # Finite volume calculus
│   │   └── fvm.jl              # Finite volume matrices
│   ├── Physics/                # Physics models
│   │   ├── Physics.jl          # Basic physics
│   │   └── RotorDynamics.jl    # Rotor/turbomachinery
│   ├── Solvers/                # CFD solvers
│   │   ├── Solvers.jl          # Core solvers
│   │   ├── linearSolvers.jl    # Linear algebra solvers
│   │   ├── parallelSolvers.jl  # Parallel algorithms
│   │   ├── gpuSolvers.jl       # GPU-accelerated solvers
│   │   ├── hpcExamples.jl      # HPC demonstrations
│   │   └── incompressibleSolvers.jl # Flow solvers
│   ├── Mesh/                   # Mesh handling
│   │   ├── AMI.jl              # Arbitrary Mesh Interface
│   │   ├── MovingMesh.jl       # Dynamic meshes
│   │   └── DroneMeshGenerator.jl # Specialized meshes
│   ├── IO/                     # Input/Output
│   │   ├── VTKOutput.jl        # VTK export
│   │   ├── TimeStepWriter.jl   # OpenFOAM time series
│   │   └── parallelIO.jl       # Parallel I/O
│   ├── PostProcessing/         # Analysis tools
│   │   └── VortexIdentification.jl # Flow analysis
│   └── Utilities/              # Helper functions
│       ├── Utilities.jl        # General utilities
│       └── BlockMesh.jl        # Mesh generation
├── test/                       # Comprehensive test suite
│   ├── runtests.jl             # Main test runner
│   ├── unit/                   # Unit tests
│   │   ├── test_core_module.jl
│   │   ├── test_physics_module.jl
│   │   ├── test_numerics_module.jl
│   │   ├── test_utilities_module.jl
│   │   └── test_installation.jl
│   ├── integration/            # Integration tests
│   │   ├── operators/          # Operator tests
│   │   ├── solvers/           # Solver tests
│   │   ├── validation/        # Validation tests
│   │   └── agentic/           # AI-assisted workflow tests
│   ├── fixtures/              # Test data and meshes
│   └── of/                    # OpenFOAM compatibility tests
├── validation/                 # Comprehensive validation suite
│   ├── ValidationWorkflow.jl   # Main validation framework
│   ├── runner.jl              # Validation runner
│   ├── run_validation.sh      # Convenient script
│   ├── phase2_operators.jl    # Operator validation
│   ├── phase3_laplacian.jl    # Diffusion validation
│   ├── phase4_time_dependent.jl # Time integration
│   ├── phase5_convection_diffusion.jl # Transport
│   ├── phase6_navier_stokes.jl # Flow validation
│   ├── phase7_parallel_solvers.jl # Parallel/GPU tests
│   ├── phase8_turbulence_models.jl # Turbulence validation
│   ├── phase9_moving_mesh.jl  # Moving mesh tests
│   └── phase10_advanced_numerics.jl # High-order methods
├── examples/                   # Working examples
│   ├── complete_minimal_example.jl # Ultra-minimal demo
│   ├── ultra_minimal_example.jl    # Basic workflow
│   ├── working_examples.jl         # Comprehensive tests
│   ├── drone_rotor_simulation.jl   # Advanced example
│   ├── gpu_acceleration_demo.jl    # GPU computing
│   ├── resilient_cfd_workflow.jl   # Error handling
│   └── enhanced_unicode_demo.jl    # DSL demonstration
├── docs/                       # Documentation
│   ├── examples/               # Advanced examples
│   ├── guides/                 # User guides
│   │   ├── drones/             # Drone simulation guide
│   │   └── enhancements_ideas/ # Enhancement documentation
│   └── validation/             # Validation documentation
└── agentic-tool/              # AI-assisted CFD development
    ├── CFD_LLM.jl             # Main AI interface
    ├── src/                   # AI agent components
    ├── knowledge/             # CFD knowledge base
    └── examples/              # AI workflow examples
```

## 🔧 Core Modules

### 🧮 **Mathematical DSL** (`UnicodeDSL.jl`)
- Mathematical equation syntax with Unicode operators
- `@physics`, `@equation`, `@solver` macros
- Automatic equation-to-solver conversion

### ⚡ **Minimal Interface** (`MinimalCFD.jl`)
- Ultra-concise CFD workflow
- One-line field creation: `𝐮(:U, mesh)`, `φ(:p, mesh)`
- Direct solver execution: `solve!(PISO(mesh), U, p, ...)`

### 🧠 **Smart Integration** (`MathematicalCFD.jl`)
- Automatic OpenFOAM case management
- Smart mesh loading/generation
- Intelligent boundary condition handling

### 🚀 **Advanced Solvers** (`Solvers/`)
- **Krylov Subspace Methods**: CGS, BiCG, TFQMR for optimal convergence
- **Classical Linear Solvers**: PCG, BiCGSTAB, GMRES, AMG
- **Advanced Preconditioning**: Jacobi, ILU, AMG with robust implementations
- **Matrix-Free Methods**: Memory-efficient large-scale computing
- **Parallel Computing**: MPI-based domain decomposition

### 🌪️ **Turbulence Models** (`Physics/`)
- **RANS Models**: k-ε, k-ω SST (in development)
- **Wall Functions**: Law-of-the-wall implementation
- **LES Models**: Smagorinsky subgrid-scale model
- **Turbulent Viscosity**: Advanced eddy viscosity models

### 🔄 **Moving Mesh** (`Mesh/`)
- **Rigid Body Motion**: Translation and rotation
- **AMI Interfaces**: Arbitrary mesh interfaces for sliding meshes
- **Mesh Deformation**: Laplacian smoothing and morphing
- **Rotor Dynamics**: Blade element momentum theory

## 🎯 Usage Workflows

### 1. **Mathematical Equation Workflow**
```julia
# Write equations like textbooks
@physics Flow begin
    @equation momentum (∂𝐮/∂t + ∇⋅(𝐮⊗𝐮) = -∇p + ν∇²𝐮)
    @equation continuity (∇⋅𝐮 = 0)
end

@solver FlowSolver begin
    @physics Flow
    @algorithm PISO(correctors=2)
end

solve("case.foam", FlowSolver, time=10.0)
```

### 2. **High-Performance Computing Workflow**
```julia
# Intelligent solver selection
using CFD.Solvers.LinearSolvers
A, b = assemble_system(laplacian_op, source_term)

# Choose optimal Krylov solver based on problem characteristics
if is_symmetric(A)
    solver = CGS(tol=1e-8, maxiter=1000, preconditioner=ILUPreconditioner(A))
elseif is_well_conditioned(A)
    solver = BiCG(tol=1e-8, maxiter=1000, preconditioner=JacobiPreconditioner(A))
else
    # Most robust for difficult problems
    solver = TFQMR(tol=1e-8, maxiter=2000, verbose=true)
end

# High-performance solve with convergence monitoring
result = solve!(solver, A, b)
println("Converged in $(result.iterations) iterations")
println("Final residual: $(result.residual)")
```

### 3. **Turbulent Flow Workflow**
```julia
# Complete turbulent flow simulation
@physics TurbulentFlow begin
    @equation momentum (∂𝐮/∂t + ∇⋅(𝐮⊗𝐮) = -∇p + ∇⋅((ν+νₜ)∇𝐮))
    @equation tke (∂k/∂t + ∇⋅(𝐮k) = ∇⋅((ν+νₜ/σₖ)∇k) + 𝒫ₖ - ε)
    @equation dissipation (∂ε/∂t + ∇⋅(𝐮ε) = ∇⋅((ν+νₜ/σₑ)∇ε) + C₁ₑ(ε/k)𝒫ₖ - C₂ₑε²/k)
end

# Automatic turbulence model application
turbulence = KEpsilonModel()
solve("turbulent_case.foam", TurbulentFlow, turbulence=turbulence, time=100.0)
```

### 4. **Moving Mesh Workflow**
```julia
# Rotor simulation with moving mesh
rotor = Rotor(center=origin, axis=z_axis, radius=1.0, omega=1000.0)

# Set up AMI for rotor-stator interface
ami = setup_ami_interface(rotor_patch, stator_patch)

# Time loop with mesh motion
for t in time_steps
    rotate_mesh!(rotor_zone, ω*dt, rotor.axis, rotor.center)
    update_ami_weights!(ami, rotor_zone, stator_zone)
    solve_flow_step!(U, p, dt)
    apply_rotor_forces!(rotor, U, p)
end
```

## 📊 Features & Capabilities

### ✅ **Production-Ready Core**
- **Complete Mathematical DSL**: Unicode operators with real implementations
- **OpenFOAM Compatibility**: Full mesh reading and case import/export
- **Real Solvers**: PISO, PIMPLE, SIMPLE algorithms with iterative coupling
- **Smart Mesh Handling**: Structured/unstructured, auto-generation
- **2D/3D Compatibility**: OpenFOAM-style empty boundary conditions
- **Boundary Condition System**: Intelligent detection and validation
- **Time Series Output**: OpenFOAM-compatible with ParaView support

### 🚀 **Advanced Computing**
- **High-Performance Krylov Solvers**: CGS, BiCG, TFQMR with optimal convergence
- **Classical Linear Solvers**: PCG, BiCGSTAB, GMRES with MPI support
- **Advanced Preconditioning**: Jacobi, ILU, and AMG preconditioners with robust implementation
- **Algebraic Multigrid**: V-cycle and W-cycle AMG solvers for large systems
- **Matrix-Free Methods**: Memory-efficient operators for very large problems
- **Convergence Monitoring**: Detailed residual tracking and performance metrics

### 🌪️ **Turbulence Modeling**
- **RANS Models**: k-ε model with full transport equations
- **Wall Functions**: Standard and enhanced wall function treatment
- **LES Capabilities**: Smagorinsky subgrid-scale model
- **Turbulent Heat Transfer**: Thermal turbulence modeling
- **Advanced k-ω SST**: Under development for complex flows

### 🔄 **Moving Mesh & Advanced Capabilities**
- **Rigid Body Motion**: Translation, rotation, and combined motions
- **Arbitrary Mesh Interface (AMI)**: Conservative interpolation for sliding meshes
- **Mesh Deformation**: Laplacian smoothing and advanced morphing
- **Rotor Dynamics**: Blade element momentum theory and actuator disk models
- **Immersed Boundary Methods**: Under development for complex geometries

### 🎯 **High-Order Numerics**
- **Advanced Schemes**: QUICK (3rd order), MUSCL reconstruction
- **Flux Limiters**: MinMod, Van Leer, Superbee, Monotonized Central
- **WENO Methods**: 5th order WENO reconstruction for shock capturing
- **Spectral Methods**: FFT-based differentiation with dealiasing

## 🧪 Testing & Validation

### Comprehensive Test Suite
```bash
# Run all tests
julia --project=. test/runtests.jl

# Run specific test categories
julia --project=. -e 'include("test/unit/test_core_module.jl")'
julia --project=. -e 'include("test/integration/solvers/test_linear_solvers.jl")'

# Test with special features
CFD_TEST_PARALLEL=true julia --project=. test/runtests.jl
CFD_TEST_GPU=true julia --project=. test/runtests.jl
```

### Validation Suite (10 Phases)
```bash
# Run comprehensive validation
./validation/run_validation.sh

# Run specific validation phase
./validation/run_validation.sh --phase 7  # Parallel solvers
./validation/run_validation.sh --phase 8  # Turbulence models

# Run with advanced features
./validation/run_validation.sh --parallel --gpu --verbose
```

### Validation Coverage
- **Phase 1-6**: Core CFD validation (operators, diffusion, Navier-Stokes)
- **Phase 7**: Parallel and GPU solver validation
- **Phase 8**: Turbulence model physics validation
- **Phase 9**: Moving mesh and AMI validation
- **Phase 10**: Advanced numerical methods validation

## 🎉 Revolutionary Benefits

### **70-80% Boilerplate Reduction**
- Traditional OpenFOAM setup: ~100+ lines
- CFD.jl mathematical workflow: ~15-20 lines
- CFD.jl ultra-minimal: ~10-15 lines

### **Mathematical Accuracy**
- Equations match literature exactly
- Unicode notation: `∂𝐮/∂t + ∇⋅(𝐮⊗𝐮) = -∇p + ν∇²𝐮`
- No translation errors between math and code

### **High Performance**
- GPU acceleration with CUDA
- Parallel computing with MPI
- Advanced linear solvers (AMG, preconditioned methods)
- Efficient sparse matrix operations

### **Advanced Physics**
- Complete turbulence modeling suite
- Moving mesh capabilities
- High-order numerical methods
- Comprehensive validation framework

## 🏆 Framework Achievements

**CFD.jl represents a paradigm shift in computational fluid dynamics:**

- **First** CFD framework with mathematical equation syntax
- **First** with comprehensive parallel/GPU acceleration in Julia
- **First** with intelligent error handling and validation  
- **First** with ultra-minimal interface (10-line complete CFD)
- **Most comprehensive** turbulence modeling suite in Julia
- **Complete** OpenFOAM integration and compatibility
- **Advanced** moving mesh and AMI capabilities

## 🤝 Contributing

The framework architecture makes extension straightforward:

- **Add new operators**: Define mathematical functions with Unicode notation
- **Extend physics**: Create new `@physics` modules with equation blocks
- **Improve solvers**: Enhance parallel algorithms and GPU kernels
- **Add turbulence models**: Implement new RANS/LES models
- **Optimize performance**: Enhance solver implementations

See [`docs/guides/enhancements_ideas/`](docs/guides/enhancements_ideas/) for enhancement ideas.

## 📚 Documentation & Examples

### Quick Start Examples
- [`examples/complete_minimal_example.jl`](examples/complete_minimal_example.jl) - Ultra-minimal workflow
- [`examples/gpu_acceleration_demo.jl`](examples/gpu_acceleration_demo.jl) - GPU computing demo
- [`examples/resilient_cfd_workflow.jl`](examples/resilient_cfd_workflow.jl) - Error handling

### Advanced Examples
- [`docs/examples/final_mathematical_demo.jl`](docs/examples/final_mathematical_demo.jl) - Mathematical workflow
- [`examples/drone_rotor_simulation.jl`](examples/drone_rotor_simulation.jl) - Moving mesh simulation
- [`validation/`](validation/) - Comprehensive validation suite

### AI-Assisted Development
- [`agentic-tool/`](agentic-tool/) - AI-powered CFD development assistant
- [`agentic-tool/examples/demo_usage.jl`](agentic-tool/examples/demo_usage.jl) - AI workflow demo

## 📄 License

MIT License - see [LICENSE](LICENSE) file for details.

## 🎯 Vision Statement

*"CFD.jl makes computational fluid dynamics as elegant as the mathematics that describes it, while delivering the performance and capabilities needed for modern engineering."*

**Where equations meet elegance. Where performance meets simplicity. Where CFD meets the future.**

✨🌊💨 **CFD.jl - Revolutionizing Computational Fluid Dynamics** 💨🌊✨