# CFD.jl - Modern Computational Fluid Dynamics Framework in Julia

[![Build Status](https://github.com/your-username/CFD.jl/workflows/CI/badge.svg)](https://github.com/your-username/CFD.jl/actions)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)

CFD.jl is a modern, high-performance Computational Fluid Dynamics framework written entirely in Julia. It combines the ease of use of high-level languages with the performance of low-level implementations, making it ideal for both research and engineering applications.

## 🌟 Key Features

### ✨ Unicode Mathematical Operators
CFD.jl features comprehensive Unicode mathematical notation that mirrors CFD literature, making code more intuitive and readable:

```julia
using CFD

# Mathematical operators using Unicode notation
φ = ScalarField(:pressure, mesh, data, bcs)
𝐮 = VectorField(:velocity, mesh, data, bcs)

# Gradient operator: ∇φ (Type \nabla<Tab>)
velocity_field = ∇φ

# Laplacian operator: Δφ (Type \Delta<Tab>)  
laplacian_phi = Δφ

# Divergence: Use divergence(𝐮) function
div_u = divergence(𝐮)

# Field type aliases
ρ_field = ρ{Float64,3,Mesh}(...)  # Density field
pressure = φ{Float64,3,Mesh}(...) # Generic scalar field
velocity = 𝐮{Float64,3,Mesh}(...)  # Velocity field
```

#### Available Unicode Operators:
- **∇** (nabla) - Gradient operator - Type `\nabla<Tab>`
- **Δ** (delta) - Laplacian operator - Type `\Delta<Tab>`
- **∂** (partial) - Partial derivative - Type `\partial<Tab>`
- **φ** (phi) - Scalar field type - Type `\phi<Tab>`
- **ρ** (rho) - Density field type - Type `\rho<Tab>`
- **𝐮** (bold u) - Velocity field type - Type `\bfu<Tab>`

### 🏗️ Modular Architecture

CFD.jl is designed with a clean, modular architecture:

- **CFDCore**: Fundamental data structures (meshes, fields, boundary conditions)
- **Numerics**: Discretization schemes and finite volume operators (fvc, fvm)
- **Physics**: Physical models (incompressible flow, turbulence, heat transfer)
- **Solvers**: Linear equation solvers and time integration schemes
- **Utilities**: I/O operations, mesh generation, and helper tools

### 🚀 High Performance Computing

- **Type Safety**: Leverages Julia's type system for performance and correctness
- **Parallel Processing**: Built with MPI support for domain decomposition
- **GPU Acceleration**: CUDA.jl integration for GPU computing
- **Sparse Matrix Support**: Efficient handling of large linear systems
- **Memory Efficiency**: Optimized data structures and memory layouts

### 🔧 Advanced Numerical Capabilities

- **Finite Volume Calculus (fvc)**: Explicit operators for gradient, divergence, interpolation
- **Finite Volume Method (fvm)**: Implicit operators for matrix assembly
- **Multiple Schemes**: GaussGradient, UpwindInterpolation, CentralDifferencing, and more
- **Time Integration**: Explicit and implicit time-stepping schemes
- **Linear Solvers**: PCG, BiCGSTAB, GMRES with preconditioning

### 🌊 Physical Models

- **Incompressible Flow**: PISO and SIMPLE algorithms for pressure-velocity coupling
- **Turbulence Modeling**: k-ε, k-ω SST, and Large Eddy Simulation (LES)
- **Heat Transfer**: Thermal diffusion and buoyancy-driven flows
- **Multiphase Flow**: (In development)

### 🔗 OpenFOAM Compatibility

- **Mesh Reading**: Native support for OpenFOAM mesh formats
- **Case File Parsing**: Read OpenFOAM dictionary files
- **Field Mapping**: Automatic translation between OpenFOAM and Unicode field names

## 📦 Installation

```julia
using Pkg
Pkg.add("CFD")
```

Or for development:

```julia
using Pkg
Pkg.develop(url="https://github.com/your-username/CFD.jl.git")
```

## 🚀 Quick Start

### Basic Example with Unicode Operators

```julia
using CFD

# Create a simple 2D mesh
mesh = create_unit_square_mesh(32, 32)

# Define scalar field with Unicode notation
φ = ScalarField(:temperature, mesh, zeros(length(mesh.cells)))

# Set boundary conditions
φ.boundary_conditions["left"] = DirichletBC((x,y,z,t) -> 1.0)
φ.boundary_conditions["right"] = DirichletBC((x,y,z,t) -> 0.0)

# Compute gradient using Unicode operator
∇φ_field = ∇(φ)

# Compute Laplacian using Unicode operator
Δφ_field = Δ(φ)

# Assemble diffusion equation: ∇²φ = 0
A, b = fvm.laplacian(1.0, φ)
result = solve(PCG(), A, b)
```

### Incompressible Flow Example

```julia
using CFD

# Load OpenFOAM case
mesh = read_openfoam_mesh("cavity/constant/polyMesh")

# Initialize fields with Unicode notation
𝐮 = VectorField(:U, mesh, boundary_conditions)
p = ScalarField(:p, mesh, boundary_conditions)
ρ = ρ_field(1.0, mesh)  # Constant density

# Physical properties
Re = 1000  # Reynolds number
ν = 1.0 / Re

# PISO solver setup
model = Incompressible(ρ, ν)
solver = PISO(
    pressure_solver=PCG(tol=1e-8),
    velocity_solver=BiCGSTAB(tol=1e-8)
)

# Time loop
for step in 1:n_steps
    solve_timestep(solver, model, 𝐮, p, mesh, dt)
end
```

## 🧪 Testing and Validation

CFD.jl includes comprehensive test suites and validation cases:

```julia
# Run all tests
using Pkg; Pkg.test("CFD")

# Run specific test modules
include("test/test_numerics_module.jl")
include("test/test_physics_module.jl")

# Validation workflows
include("validation/runner.jl")
```

Current test status: **190 passed, 3 failed, 9 errored, 4 broken** (Total: 206 tests)

## 📚 Documentation

### Unicode Operator Reference

| Symbol | Name | Julia Input | Function | Example |
|--------|------|-------------|----------|---------|
| ∇ | Nabla | `\nabla<Tab>` | Gradient | `∇φ` |
| Δ | Delta | `\Delta<Tab>` | Laplacian | `Δφ` |
| ∂ | Partial | `\partial<Tab>` | Partial derivative | `∂(φ, :time)` |
| φ | Phi | `\phi<Tab>` | Scalar field type | `φ{Float64,3,M}` |
| ρ | Rho | `\rho<Tab>` | Density field type | `ρ{Float64,3,M}` |
| 𝐮 | Bold u | `\bfu<Tab>` | Velocity field type | `𝐮{Float64,3,M}` |

### Physics Constants

| Symbol | Value | Description |
|--------|-------|-------------|
| Cμ | 0.09 | k-ε model constant |
| σk | 1.0 | Turbulent Prandtl number for k |
| σε | 1.3 | Turbulent Prandtl number for ε |

### Dimensionless Numbers

```julia
Re = Re(ρ, U, L, μ)  # Reynolds number
Pr = Pr(ν, α)        # Prandtl number  
Gr = Gr(g, β, ΔT, L³, ν²)  # Grashof number
```

## 🤝 Contributing

Contributions are welcome! Please read our [Contributing Guidelines](CONTRIBUTING.md) for details on:

- Code style and conventions
- Testing requirements
- Pull request process
- Unicode operator naming conventions

## 📄 License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

## 🙏 Acknowledgments

- Inspired by OpenFOAM's finite volume framework
- Built on Julia's excellent scientific computing ecosystem
- Unicode mathematical notation enhances code readability and matches CFD literature

## 📊 Project Status

CFD.jl is under active development. Current capabilities include:

- ✅ Core mesh and field data structures
- ✅ Unicode mathematical operator system
- ✅ Finite volume calculus (fvc) operators
- ✅ Basic turbulence models
- ✅ Linear solvers (PCG, BiCGSTAB, GMRES)
- ✅ OpenFOAM mesh compatibility
- 🚧 Finite volume method (fvm) operators (in progress)
- 🚧 Complete PISO/SIMPLE algorithms (in progress)
- 🚧 Advanced turbulence models (in progress)

## 📞 Support

- 📖 Documentation: [Coming Soon]
- 🐛 Bug Reports: [GitHub Issues](https://github.com/your-username/CFD.jl/issues)
- 💬 Discussions: [GitHub Discussions](https://github.com/your-username/CFD.jl/discussions)
- 📧 Contact: [your-email@example.com]

---

*CFD.jl: Bringing the beauty of mathematical notation to computational fluid dynamics.* ✨