# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

JuliaFoam2 (CFD.jl) is a comprehensive Computational Fluid Dynamics framework in Julia with dual-mode architecture:
- **Mode 1 (End Users)**: Ultra-simple one-liner CFD execution
- **Mode 2 (Developers)**: Full mathematical control with sophisticated solver creation tools

## Common Development Commands

### Running the Project
```bash
# Start Julia with the project
julia --project=.

# Install dependencies
julia> using Pkg; Pkg.instantiate()

# Launch the enhanced terminal interface
julia> using CFD, CFD.CFDTerminal
julia> CFDTerminal.start()
```

### Testing
```bash
# Run all tests
julia --project=. test/runtests.jl

# Run specific test categories
./test/run_tests.sh unit          # Unit tests only
./test/run_tests.sh integration   # Integration tests only
./test/run_tests.sh -p            # Run with parallel tests
./test/run_tests.sh -g            # Run with GPU tests
./test/run_tests.sh -v            # Verbose output

# Quick installation verification
julia --project=. test/unit/test_installation.jl

# Test enhanced terminal
julia --project=. test/terminal/final_comprehensive_test.jl
```

### Validation Suite
```bash
# Run comprehensive validation (10 phases)
./validation/run_validation.sh

# Run specific validation phase
./validation/run_validation.sh --phase 7  # Parallel solvers
./validation/run_validation.sh --phase 8  # Turbulence models

# Run with advanced features
./validation/run_validation.sh --parallel --gpu --verbose
```

### Linting and Type Checking
Currently, there are no specific linting or type checking commands configured. If you add them, please update this section.

## High-Level Architecture

### Core Module Structure
```
src/
├── CFD.jl                    # Main module with exports and includes
├── Core/                     # Core functionality
│   ├── CFDCore.jl           # Basic types and interfaces
│   ├── UnicodeDSL.jl        # Mathematical equation syntax with Unicode
│   ├── MinimalCFD.jl        # Ultra-minimal interface for end users
│   └── MathematicalCFD.jl   # Smart integration layer
├── Numerics/                 # Numerical methods
│   ├── fvc.jl               # Finite volume calculus operators
│   └── fvm.jl               # Finite volume matrix assembly
├── Physics/                  # Physics models
│   ├── BoundaryConditions.jl # 50+ boundary condition types
│   └── TurbulenceModels.jl   # k-ε, wall functions, LES
├── Solvers/                  # CFD solvers
│   ├── SolverRegistry.jl    # Solver discovery and management
│   ├── SolverDSL.jl         # Mathematical solver creation DSL
│   └── incompressibleSolvers.jl # PISO, SIMPLE, PIMPLE implementations
├── Terminal/                 # Enhanced interactive terminal
│   └── CFDTerminal.jl       # Mathematical terminal with Unicode operators
└── HPC/                     # High-performance computing (conditional loading)
    ├── DomainDecomposition.jl
    ├── GPUAcceleration.jl
    └── ParallelLinearAlgebra.jl
```

### Key Design Patterns

1. **Dual-Mode Architecture**: The framework supports both simple end-user interface and advanced developer features through separate APIs.

2. **Solver Registry Pattern**: All solvers (13 built-in) are registered in a central registry that enables:
   - Auto-discovery of available solvers
   - Automatic case generation (mesh, fields, configuration)
   - Physics type validation

3. **Mathematical DSL**: Uses Unicode operators (∇, ∂t, etc.) that compile to real CFD algorithms through macros like `@solver`, `@physics`, `@equation`.

4. **Conditional Module Loading**: HPC modules (GPU, MPI) load conditionally to avoid dependency issues on systems without these capabilities.

5. **Boundary Condition Ecosystem**: 50+ production-ready boundary conditions with a unified interface for application and validation.

### Important Integration Points

1. **OpenFOAM Compatibility**: Full mesh reading and case import/export functionality in `Core/OpenFOAMIntegration.jl`.

2. **Mesh Pattern Recognition**: Intelligent analysis in `Core/DomainSpecificOptimizations.jl` that detects structured/unstructured patterns and optimizes accordingly.

3. **HPC Optimizations**: When available, provides 30-70% speedup through:
   - Ghost cell optimization (async, zero-copy)
   - Matrix assembly optimization (cache-friendly)
   - Field interpolation optimization (SIMD)

4. **Solver Monitoring**: Real-time convergence tracking in `Monitoring/SolverMonitoring.jl` with minimal overhead.

### Development Workflow

1. **Adding New Solvers**: Use the `@solver` macro in `SolverDSL.jl`:
   ```julia
   @solver CustomSolver begin
       @physics IncompressibleFlow
       @equation momentum (∂𝐮/∂t + ∇⋅(𝐮⊗𝐮) = -∇p + ν∇²𝐮)
       @algorithm PISO(correctors=2)
   end
   ```

2. **Adding Boundary Conditions**: Extend `BoundaryConditions.jl` following the existing pattern of 50+ implemented conditions.

3. **Testing New Features**: Add tests to appropriate directories under `test/` and ensure they're included in `runtests.jl`.

4. **Performance Optimization**: Use the HPC modules when available, following patterns in `HPCOptimizedPISO` and `HPCOptimizedSIMPLE`.

### Common Pitfalls to Avoid

1. **Circular Dependencies**: The module structure has been carefully designed to avoid circular dependencies. Always check module dependencies before adding new includes.

2. **HPC Module Assumptions**: Never assume HPC modules are loaded. Always check `HPC_MODULES_AVAILABLE` dictionary.

3. **Mock Implementations**: All functionality should be real CFD algorithms, not placeholder code.

4. **Unicode Operator Consistency**: When using mathematical notation, ensure it maps to actual implementations in the numerics modules.