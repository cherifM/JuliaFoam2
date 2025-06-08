# CFD.jl Test Suite

## Directory Structure

```
test/
├── run_tests.jl          # Main test runner script
├── runtests.jl           # Julia test runner
├── unit/                 # Unit tests for individual modules
│   ├── test_core_module.jl
│   ├── test_physics_module.jl
│   ├── test_numerics_module.jl
│   ├── test_utilities_module.jl
│   ├── test_installation.jl
│   ├── test_missing_functions.jl
│   └── test_config.jl
├── integration/          # Integration tests
│   ├── test_integration.jl
│   ├── test_openfoam_compatibility.jl
│   ├── test_summary.jl
│   ├── operators/        # Operator tests
│   │   ├── numerics_fvc_tests.jl
│   │   └── test_fvc_operators.jl
│   ├── solvers/         # Solver tests
│   │   ├── run_core_solver_tests.jl
│   │   ├── run_solvers_tests.jl
│   │   ├── test_linear_solvers.jl
│   │   ├── test_parallel_solvers.jl
│   │   └── test_parallel_solvers_simple.jl
│   ├── validation/      # Validation tests
│   │   └── test_validation_phase2.jl
│   └── agentic/         # Agentic tool tests
│       ├── test_methods.jl
│       ├── test_real.jl
│       └── test_simple.jl
├── framework/           # Framework-level tests
│   ├── test_cfd_components.jl
│   ├── test_complete_framework.jl
│   └── test_solver_framework.jl
├── boundary_conditions/ # Boundary condition tests
│   └── test_boundary_fix.jl
├── hpc/                 # HPC optimization tests
│   ├── test_dsl_hpc_integration.jl
│   ├── test_hpc_framework.jl
│   ├── test_hpc_full_mesh_validation.jl
│   ├── test_hpc_performance_benchmarks.jl
│   ├── test_hpc_quick.jl
│   ├── test_hpc_simple_solver.jl
│   ├── test_real_hpc_implementations.jl
│   └── test_default_hpc_behavior.jl
├── monitoring/          # Solver monitoring tests
│   ├── test_monitoring_cavity_simple.jl
│   ├── test_monitoring_convergence.jl
│   ├── test_monitoring_integration.jl
│   ├── test_monitoring_minimal.jl
│   ├── test_monitoring_performance.jl
│   └── test_monitoring_simple.jl
├── performance/         # Performance and scaling tests
│   ├── test_krylov_fixed.jl
│   ├── test_krylov_performance.jl
│   ├── test_krylov_simple.jl
│   └── test_parallel_scaling_larger_problems.jl
├── numerical/           # Numerical accuracy tests
│   └── test_numerical_accuracy_validation.jl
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
    ├── test_validation/
    ├── complete_test/
    ├── test_hpc_validation/
    ├── test_patch_fix/
    └── resilient_cavity/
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

### Unit Tests (`unit/`)
- **Core Module**: Basic data structures, fields, meshes
- **Physics Module**: Physical models, turbulence, thermal
- **Numerics Module**: Numerical schemes, discretization
- **Utilities Module**: I/O, mesh generation, helpers
- **Installation**: Dependency and setup verification
- **Configuration**: System configuration tests

### Integration Tests (`integration/`)
- **Basic Integration**: End-to-end workflows
- **OpenFOAM Compatibility**: File format compatibility
- **Operators**: FVC/FVM operator tests
- **Solvers**: Linear and nonlinear solver tests
- **Validation**: Comparison with analytical solutions
- **Agentic Tool**: AI-assisted CFD workflow tests

### Framework Tests (`framework/`)
- **Complete Framework**: Full framework loading and validation
- **Solver Framework**: Solver development and registration system
- **CFD Components**: Core component integration testing

### Specialized Test Categories
- **Boundary Conditions** (`boundary_conditions/`): Comprehensive BC testing
- **HPC Optimization** (`hpc/`): High-performance computing features
- **Monitoring** (`monitoring/`): Solver convergence and progress tracking
- **Performance** (`performance/`): Scaling, parallel computing, and optimization
- **Numerical** (`numerical/`): Numerical accuracy and precision validation

### Fixtures (`fixtures/`)
Test meshes and cases used by various tests, organized by type:
- 2D/3D comparison cases
- Boundary condition test cases
- Operator validation cases
- PISO algorithm test cases
- HPC validation cases
- Complete framework test cases