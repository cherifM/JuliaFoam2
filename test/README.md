# CFD.jl Test Suite

## Directory Structure

```
test/
├── runtests.jl           # Main test runner
├── unit/                 # Unit tests for individual modules
│   ├── test_core_module.jl
│   ├── test_physics_module.jl
│   ├── test_numerics_module.jl
│   ├── test_utilities_module.jl
│   ├── test_installation.jl
│   └── test_missing_functions.jl
├── integration/          # Integration tests
│   ├── test_integration.jl
│   ├── test_openfoam_compatibility.jl
│   ├── operators/        # Operator tests
│   │   ├── numerics_fvc_tests.jl
│   │   └── test_fvc_operators.jl
│   ├── solvers/         # Solver tests
│   │   ├── test_linear_solvers.jl
│   │   ├── test_parallel_solvers.jl
│   │   └── test_parallel_solvers_simple.jl
│   ├── validation/      # Validation tests
│   │   └── test_validation_phase2.jl
│   └── agentic/         # Agentic tool tests
│       ├── test_methods.jl
│       ├── test_real.jl
│       └── test_simple.jl
└── fixtures/            # Test data and mesh files
    ├── test_2d_comparison/
    ├── test_2d_empty/
    ├── test_2d_simulation/
    ├── test_3d_comparison/
    ├── test_bc/
    ├── test_bc_fix/
    ├── test_case/
    ├── test_nan_fix/
    ├── test_operators/
    ├── test_piso/
    └── test_validation/
```

## Running Tests

### Run all tests
```bash
julia --project=. test/runtests.jl
```

### Run specific test categories
```bash
# Unit tests only
julia --project=. -e 'using Test; include("test/unit/test_core_module.jl")'

# Integration tests only
julia --project=. -e 'using Test; include("test/integration/test_integration.jl")'

# Solver tests only
julia --project=. -e 'using Test; include("test/integration/solvers/test_linear_solvers.jl")'
```

## Test Categories

### Unit Tests
- **Core Module**: Basic data structures, fields, meshes
- **Physics Module**: Physical models, turbulence, thermal
- **Numerics Module**: Numerical schemes, discretization
- **Utilities Module**: I/O, mesh generation, helpers

### Integration Tests
- **Basic Integration**: End-to-end workflows
- **OpenFOAM Compatibility**: File format compatibility
- **Operators**: FVC/FVM operator tests
- **Solvers**: Linear and nonlinear solver tests
- **Validation**: Comparison with analytical solutions
- **Agentic Tool**: AI-assisted CFD workflow tests

### Fixtures
Test meshes and cases used by various tests, organized by type:
- 2D/3D comparison cases
- Boundary condition test cases
- Operator validation cases
- PISO algorithm test cases