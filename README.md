# CFD.jl - Revolutionary Mathematical CFD Framework

[![Build Status](https://github.com/your-username/CFD.jl/workflows/CI/badge.svg)](https://github.com/your-username/CFD.jl/actions)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

**CFD.jl** is a revolutionary Computational Fluid Dynamics framework that bridges **mathematical elegance** with **production CFD**. Write equations exactly like textbooks and get working OpenFOAM-compatible simulations.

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

### 🧠 **Smart Integration**
Automatic OpenFOAM case management:

```julia
# Smart solve: equation → solver → OpenFOAM results
result = smart_solve("case.foam", TurbulentFlow, time=5.0)

# Automatic features:
# ✓ Case detection/creation (0/, constant/, system/)
# ✓ Mesh generation (blockMesh) or loading
# ✓ Boundary condition auto-detection
# ✓ Complete OpenFOAM-compatible output
```

### 🌊 **2D/3D Compatibility** 
OpenFOAM-style empty boundary conditions for seamless 2D simulation:

```julia
# 2D case: Automatically creates empty patches for front/back faces
mesh_2d = auto_mesh("case_2d", (50, 50, 1))  # nz=1 → 2D with empty patches
U = 𝐮(:U, mesh_2d)  # ✓ Automatically applies "empty" BCs to front/back

# 3D case: Uses wall boundaries for all faces  
mesh_3d = auto_mesh("case_3d", (50, 50, 10))  # nz>1 → 3D with wall patches
U = 𝐮(:U, mesh_3d)  # ✓ Standard 3D boundary conditions

# Empty boundary condition features:
# ✓ Automatic detection of 2D cases (nz=1)
# ✓ Zero gradient in normal direction for empty patches
# ✓ Z-component constraint for 2D velocity fields
# ✓ Complete OpenFOAM compatibility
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
julia --project=. test_installation.jl
```
You should see all tests pass with ✅ symbols.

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
│   │   ├── parallelSolvers.jl  # Parallel algorithms
│   │   └── incompressibleSolvers.jl # Flow solvers
│   ├── Mesh/                   # Mesh handling
│   │   ├── AMI.jl              # Arbitrary Mesh Interface
│   │   ├── MovingMesh.jl       # Dynamic meshes
│   │   └── DroneMeshGenerator.jl # Specialized meshes
│   ├── IO/                     # Input/Output
│   │   ├── VTKOutput.jl        # VTK export
│   │   └── TimeStepWriter.jl   # OpenFOAM time series
│   ├── PostProcessing/         # Analysis tools
│   │   └── VortexIdentification.jl # Flow analysis
│   └── Utilities/              # Helper functions
│       ├── Utilities.jl        # General utilities
│       └── BlockMesh.jl        # Mesh generation
├── examples/                    # Working examples
│   ├── complete_minimal_example.jl     # Ultra-minimal demo
│   ├── ultra_minimal_example.jl        # Basic workflow
│   ├── working_examples.jl             # Comprehensive tests
│   ├── drone_rotor_simulation.jl       # Advanced example
│   └── enhanced_unicode_demo.jl        # DSL demonstration
├── docs/                       # Documentation
│   ├── examples/               # Advanced examples
│   │   ├── final_mathematical_demo.jl  # Complete workflow
│   │   ├── mathematical_equation_workflow.jl # DSL examples
│   │   ├── mesh_setup_example.jl       # Mesh control
│   │   └── simple_mesh_example.jl      # Basic mesh
│   ├── guides/                 # User guides
│   │   ├── drones/             # Drone simulation guide
│   │   └── enhancements_ideas/ # Enhancement documentation
│   └── validation/             # Validation studies
├── test/                       # Test suite
│   ├── runtests.jl             # Main test runner
│   ├── test_*.jl               # Component tests
│   └── of/                     # OpenFOAM compatibility tests
└── test_installation.jl        # Installation verification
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

### 🔍 **Smart Validation** (`SmartValidation.jl`)
- Intelligent error detection and helpful suggestions
- Automatic boundary condition validation
- Context-aware error messages

### 🛠️ **Interactive Helpers** (`InteractiveHelpers.jl`)
- Mesh analysis and quality assessment
- Boundary condition template generation
- Case setup assistance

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

### 2. **Ultra-Minimal Workflow**
```julia
# Complete CFD in minimal lines
mesh = read_mesh(auto_mesh("case", (50, 50, 1)))
U, p = 𝐮(:U, mesh), φ(:p, mesh)
set_bc!(U, :inlet, (1, 0, 0)); set_bc!(p, :outlet, 0.0)
solve!(PISO(mesh), U, p, time=5.0)
```

### 3. **Smart Integration Workflow**
```julia
# Automatic case management
result = smart_solve("case.foam", FlowSolver, time=10.0)
# ✓ Auto-detects existing cases or creates new ones
# ✓ Smart mesh loading with blockMesh fallback
# ✓ Intelligent boundary condition management
```

## 🔧 Domain Resolution Control

Set mesh resolution at multiple levels:

```julia
# Method 1: Direct mesh creation
auto_mesh("case", (100, 50, 1))  # 100×50×1 = 5,000 cells

# Method 2: Smart solve with resolution
smart_solve("case.foam", Solver, time=1.0, 
           mesh_params=(nx=50, ny=50, nz=1))

# Method 3: blockMeshDict integration
# Place blockMeshDict in system/ - automatically detected
```

## 📊 Features & Capabilities

### ✅ **Production-Ready**
- **Complete Mathematical DSL**: Unicode operators with real implementations
- **OpenFOAM Compatibility**: Full mesh reading and case import/export
- **Real Solvers**: PISO, PIMPLE, SIMPLE algorithms with iterative coupling
- **Smart Mesh Handling**: Structured/unstructured, auto-generation
- **2D/3D Compatibility**: OpenFOAM-style empty boundary conditions
- **Boundary Condition System**: Intelligent detection and validation
- **Time Series Output**: OpenFOAM-compatible with ParaView support

### 🚧 **Advanced Features**
- **Parallel Computing**: MPI domain decomposition (when available)
- **GPU Acceleration**: CUDA kernels for field operations (when available)
- **Turbulence Modeling**: k-ε, k-ω models with wall functions
- **Heat Transfer**: Thermal diffusion with buoyancy effects
- **Moving Mesh**: Rotor dynamics and arbitrary mesh interfaces

## 📚 Examples & Documentation

### Quick Examples
- [`examples/complete_minimal_example.jl`](examples/complete_minimal_example.jl) - Complete ultra-minimal workflow
- [`examples/working_examples.jl`](examples/working_examples.jl) - Comprehensive feature demonstration
- [`test_installation.jl`](test_installation.jl) - Installation verification

### Advanced Examples
- [`docs/examples/final_mathematical_demo.jl`](docs/examples/final_mathematical_demo.jl) - Complete mathematical workflow
- [`docs/examples/mesh_setup_example.jl`](docs/examples/mesh_setup_example.jl) - Domain resolution control
- [`examples/drone_rotor_simulation.jl`](examples/drone_rotor_simulation.jl) - Complex rotor dynamics

### Documentation
- [`docs/guides/drones/`](docs/guides/drones/) - Drone simulation guides
- [`docs/validation/`](docs/validation/) - Validation studies and benchmarks
- [`docs/guides/enhancements_ideas/`](docs/guides/enhancements_ideas/) - Enhancement documentation

## 🧪 Testing & Validation

### Run Tests
```bash
# Complete test suite
julia --project=. test/runtests.jl

# Installation verification
julia --project=. test_installation.jl

# Specific component tests
julia --project=. test/test_core_module.jl
julia --project=. test/test_numerics_module.jl
```

### Validation Studies
- **Lid-driven cavity**: Benchmark flow validation (`docs/validation/`)
- **Turbulent channel**: k-ε model verification
- **Heat transfer**: Thermal diffusion accuracy
- **OpenFOAM compatibility**: Mesh and field format verification

## 🎉 Revolutionary Benefits

### **70-80% Boilerplate Reduction**
- Traditional OpenFOAM setup: ~100+ lines
- CFD.jl mathematical workflow: ~15-20 lines
- CFD.jl ultra-minimal: ~10-15 lines

### **Mathematical Accuracy**
- Equations match literature exactly
- Unicode notation: `∂𝐮/∂t + ∇⋅(𝐮⊗𝐮) = -∇p + ν∇²𝐮`
- No translation errors between math and code

### **Production Ready**
- Complete OpenFOAM compatibility
- Real solver implementations (PISO/PIMPLE)
- Automatic mesh and case management
- Full validation suite

## 🏆 Framework Achievements

**CFD.jl represents a paradigm shift in computational fluid dynamics:**

- **First** CFD framework with mathematical equation syntax
- **First** with intelligent error handling and validation  
- **First** with ultra-minimal interface (10-line complete CFD)
- **Most concise** CFD code while maintaining full functionality
- **Complete** OpenFOAM integration and compatibility

## 🤝 Contributing

The framework architecture makes extension straightforward:

- **Add new operators**: Define mathematical functions with Unicode notation
- **Extend physics**: Create new `@physics` modules with equation blocks
- **Improve validation**: Add smart error detection and suggestions
- **Optimize performance**: Enhance solver implementations

See [`docs/guides/enhancements_ideas/`](docs/guides/enhancements_ideas/) for enhancement ideas.

## 📄 License

MIT License - see [LICENSE](LICENSE) file for details.

## 🎯 Vision Statement

*"CFD.jl makes computational fluid dynamics as elegant as the mathematics that describes it."*

**Where equations meet elegance. Where performance meets simplicity. Where CFD meets the future.**

✨🌊💨 **CFD.jl - Revolutionizing Computational Fluid Dynamics** 💨🌊✨