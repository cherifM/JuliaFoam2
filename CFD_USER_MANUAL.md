# CFD.jl User Manual

**Comprehensive Computational Fluid Dynamics Framework for Julia**

Version 1.0.0

---

## 🌊 Table of Contents

1. [Introduction](#introduction)
2. [Installation](#installation)
3. [Quick Start](#quick-start)
4. [Ecosystem Overview](#ecosystem-overview)
5. [Solver Guide](#solver-guide)
6. [Mesh Generation](#mesh-generation)
7. [Case Setup](#case-setup)
8. [Running Simulations](#running-simulations)
9. [Post-Processing](#post-processing)
10. [Advanced Features](#advanced-features)
11. [API Reference](#api-reference)
12. [Examples](#examples)
13. [Troubleshooting](#troubleshooting)

---

## Introduction

CFD.jl is a comprehensive computational fluid dynamics framework designed for exceptional performance and outstanding user experience. The integrated ecosystem combines validated numerical methods, intuitive named solvers, powerful visualization tools, and high-performance computing capabilities.

### Key Features

- **🚀 Named Solvers**: Intuitive solver names like `FlowSolver`, `CavityFlow`, `TurbulentFlow`
- **⚡ High Performance**: HPC-optimized with GPU acceleration and parallel computing
- **🎨 Visualization**: Built-in post-processing and interactive visualization tools
- **🔧 Complete Ecosystem**: From mesh generation to advanced analysis
- **📊 Production Ready**: Thoroughly tested and validated against analytical solutions
- **🌐 CLI Tools**: Command-line interface for complete workflow management

---

## Installation

### Requirements

- Julia 1.9 or later
- Linux, macOS, or Windows
- Optional: CUDA-capable GPU for acceleration

### Installation Steps

```julia
# Install CFD.jl
julia> import Pkg
julia> Pkg.add(url="https://github.com/your-org/CFD.jl")

# Load the framework
julia> using CFD

# Verify installation
julia> CFD.available_solvers()
```

### Command-Line Tools Setup

```bash
# Make CLI tools executable
chmod +x /path/to/CFD.jl/tools/cfd-cli.jl

# Add to PATH (optional)
export PATH=$PATH:/path/to/CFD.jl/tools
```

---

## Quick Start

### 30-Second Cavity Flow

```julia
julia> using CFD

# Create and solve lid-driven cavity
julia> quick_cavity(Re=1000)
🚀 Running lid-driven cavity (Re=1000)
✅ Simulation complete! View results with plot_solution()

julia> plot_solution()
```

### Command-Line Quick Start

```bash
# Create a case
cfd create --template cavity-2d --name my_cavity

# Generate mesh
cfd mesh --case my_cavity --size 50x50

# Run simulation
cfd solve --case my_cavity --solver FlowSolver

# Visualize results
cfd post --case my_cavity --field U --interactive
```

---

## Ecosystem Overview

### Architecture

```
CFD.jl Ecosystem
├── 🔧 Named Solvers        # User-friendly solver interfaces
├── 🎯 Core Framework       # Mathematical foundation
├── 🚀 HPC Acceleration     # Parallel and GPU computing
├── 🔺 Mesh Generation      # BlockMesh and advanced meshing
├── 🎨 Visualization        # Post-processing and analysis
├── 🖥️  CLI Tools           # Command-line interface
└── 📚 Documentation       # Comprehensive guides
```

### Component Integration

| Component | Purpose | Integration |
|-----------|---------|-------------|
| **NamedSolvers** | Intuitive solver interfaces | Automatic algorithm selection |
| **SolverRegistry** | Solver discovery and management | Unified solver access |
| **Visualization** | Interactive post-processing | Real-time analysis |
| **HPC Modules** | High-performance computing | Transparent acceleration |
| **BlockMesh** | Structured mesh generation | OpenFOAM compatibility |
| **CLI Tools** | Complete workflow management | Ecosystem integration |

---

## Solver Guide

### Named Solvers

CFD.jl provides intuitive named solvers that automatically select the best algorithms:

#### Flow Solvers

```julia
# General-purpose incompressible flow
solver = FlowSolver(mesh, physics)

# Lid-driven cavity flows
solver = CavityFlow(mesh, lid_velocity=[1,0,0], Re=1000)

# Pipe and channel flows
solver = ChannelFlow(mesh, inlet_velocity=1.0)

# External aerodynamics
solver = AerodynamicsSolver(mesh, freestream_conditions)
```

#### Specialized Solvers

```julia
# Heat transfer
solver = HeatSolver(mesh, thermal_properties, coupled_flow=true)

# Turbulent flows
solver = TurbulentFlow(mesh, model=:k_omega_sst)

# Compressible flows
solver = CompressibleSolver(mesh, gas_properties, Mach=0.8)

# Multiphase flows
solver = MultiPhaseSolver(mesh, phase_properties)
```

### Solver Selection Guide

| Application | Recommended Solver | Notes |
|-------------|-------------------|-------|
| **Learning CFD** | `CavityFlow` | Well-documented, stable |
| **Pipe Flow** | `ChannelFlow` | Optimized inlet conditions |
| **Aircraft Design** | `AerodynamicsSolver` | Force coefficient calculation |
| **Heat Exchangers** | `HeatSolver` | Conjugate heat transfer |
| **Industrial Mixing** | `MixingFlow` | Rotating machinery support |
| **Two-Phase Flow** | `MultiPhaseSolver` | VOF method implementation |

### Algorithm Selection

Solvers automatically choose algorithms based on physics:

```julia
# Automatic algorithm selection
solver = FlowSolver(mesh, physics, algorithm=:auto)

# Manual algorithm specification
solver = FlowSolver(mesh, physics, algorithm=:SIMPLE)  # Steady-state
solver = FlowSolver(mesh, physics, algorithm=:PISO)    # Transient
solver = FlowSolver(mesh, physics, algorithm=:PIMPLE) # Turbulent transient
```

---

## Mesh Generation

### BlockMesh Integration

CFD.jl includes a complete BlockMesh implementation compatible with OpenFOAM:

#### CLI Mesh Generation

```bash
# 2D structured mesh
cfd mesh --type structured --size 50x50 --case my_case

# 3D structured mesh
cfd mesh --type structured --size 100x50x20 --case my_case

# With quality checking
cfd mesh --type structured --size 50x50 --quality --case my_case
```

#### Programmatic Mesh Generation

```julia
using CFD.BlockMesh

# Create blockMeshDict
dict = BlockMeshDict()
add_vertices!(dict, [
    [0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0],
    [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]
])

add_block!(dict, [0, 1, 2, 3, 4, 5, 6, 7], [20, 20, 1])

# Generate mesh
mesh = generate_mesh(dict)
```

### Mesh Quality

```julia
using CFD.MeshValidation

# Check mesh quality
quality_report = check_mesh_quality(mesh)
println("Orthogonality: $(quality_report.orthogonality)")
println("Aspect ratio: $(quality_report.aspect_ratio)")
```

---

## Case Setup

### Interactive Case Creation

```julia
# Case wizard
julia> case = CaseWizard()
🧙‍♂️ CFD.jl Case Setup Wizard
─────────────────────────────
1. Problem Type: [Incompressible Flow]
2. Geometry: [2D Cavity] 
3. Grid: [50x50 structured]
4. Solver: [FlowSolver]
5. Turbulence: [Laminar]
Ready to create case! ✨
```

### Fluent API

```julia
# Chainable configuration
case = CFDCase("cavity")
    |> set_geometry(width=1.0, height=1.0)
    |> set_mesh(type=:structured, resolution=50)
    |> set_physics(fluid=:air, turbulence=:laminar)
    |> set_boundary("top", MovingWall(velocity=[1,0,0]))
    |> set_boundary("walls", NoSlip())
    |> set_solver(FlowSolver, timestep=0.01)
    |> solve(time=1.0)
```

### Template-Based Setup

```bash
# Available templates
cfd create --template cavity-2d --name my_cavity
cfd create --template channel-flow --name my_channel
cfd create --template cylinder-flow --name my_cylinder
cfd create --template airfoil --name my_airfoil
```

---

## Running Simulations

### Command-Line Execution

```bash
# Basic run
cfd solve --case my_cavity --solver FlowSolver

# Parallel execution
cfd solve --case my_cavity --solver FlowSolver --parallel 4

# With monitoring
cfd solve --case my_cavity --solver FlowSolver --monitor

# Performance profiling
cfd solve --case my_cavity --solver FlowSolver --profile
```

### Programmatic Execution

```julia
# Load case
case = load_case("my_cavity")

# Create and configure solver
solver = FlowSolver(case.mesh, case.physics)

# Solve
result = solve!(solver, case)

# Check convergence
if result[:converged]
    println("✅ Simulation completed successfully!")
    println("Iterations: $(result[:iterations])")
end
```

### Monitoring and Control

```julia
# Real-time monitoring
monitor = CFDMonitor(case)
start_dashboard(monitor, port=8080)
# Visit http://localhost:8080 for live monitoring

# Convergence control
settings = SolverSettings(
    max_iterations = 1000,
    tolerance = 1e-6,
    relaxation_factors = Dict(:U => 0.7, :p => 0.3)
)
```

---

## Post-Processing

### Interactive Visualization

```julia
using CFD.Visualization

# 3D field visualization
viewer = FieldViewer("my_cavity", "U")
visualize!(viewer)

# Contour plots
contour = ContourPlot("my_cavity", "p", plane=:xy)
plot!(contour)

# Vector plots and streamlines
vector_plot = VectorPlot("my_cavity", "U", type=:streamlines)
plot!(vector_plot)

# Particle tracking
tracker = ParticlePath("my_cavity", release_points)
trajectories = track_particles!(tracker)
```

### Analysis Tools

```julia
# Force calculation
calculator = ForceCalculator("my_cavity", ["airfoil"], 
                           reference_area=1.0, 
                           reference_velocity=10.0)
forces = calculate_forces!(calculator)
println("Drag coefficient: $(forces[:total][:Cd])")

# Flow statistics
stats = FlowStatistics("my_cavity", variables=["U", "p"])
results = calculate_statistics!(stats)

# Energy analysis
energy = EnergyAnalysis("my_cavity", time_range)
energy_results = calculate_energy!(energy)
```

### Export Options

```bash
# Export to different formats
cfd post --case my_cavity --field U --format vtk
cfd post --case my_cavity --field p --format tecplot  
cfd post --case my_cavity --field U --format csv

# Create animations
cfd post --case my_cavity --field U --format mp4 --fps 10
```

```julia
# Programmatic export
export_vtk("my_cavity", "results.vtk", fields=["U", "p"])
export_tecplot("my_cavity", "results.dat", fields=["U", "p"])
animate_solution("my_cavity", "animation.mp4", field="U", fps=10)
```

---

## Advanced Features

### High-Performance Computing

#### Parallel Execution

```julia
using CFD.DomainDecomposition

# Automatic domain decomposition
partitioner = DomainPartitioner(mesh, num_cores=4)
parallel_mesh = partition_mesh(partitioner)

# Parallel solver
parallel_solver = ParallelFlowSolver(parallel_mesh)
result = solve!(parallel_solver, case)
```

#### GPU Acceleration

```julia
using CFD.GPUAcceleration

# Check GPU availability
if gpu_available()
    println("GPU backend: $(get_gpu_backend())")
    
    # Move fields to GPU
    U_gpu = move_to_gpu(U_field)
    p_gpu = move_to_gpu(p_field)
    
    # GPU-accelerated solve
    gpu_solve!(U_gpu, p_gpu, mesh_gpu)
end
```

#### SIMD Optimization

```julia
using CFD.SIMDOperators

# SIMD-optimized operations
simd_gradient!(grad_U, U, mesh)
simd_divergence!(div_U, U, mesh)
simd_laplacian!(lapl_U, U, mesh)
```

### Turbulence Modeling

```julia
using CFD.TurbulenceModels, CFD.WallFunctions

# Advanced turbulence models
k_epsilon = kEpsilonRealizable(Cμ=0.09, C1ε=1.44, C2ε=1.9)
k_omega = kOmegaSST(β_star=0.09, σk1=0.85)

# Wall functions
wall_func = EnhancedWallFunction(κ=0.41, E=9.8)
apply_wall_function!(wall_func, U_field, turbulence_fields, mesh)
```

### Custom Solver Development

```julia
# Define custom solver
@solver MySolver begin
    @physics incompressible
    @discretization finite_volume  
    @time_scheme implicit
    @turbulence k_epsilon
    
    function solve_step!(solver, fields, dt)
        # Custom implementation
        momentum_equation!(fields.U, fields.p, dt)
        pressure_correction!(fields.p, fields.U)
        return true
    end
end

# Register solver
register_solver(MySolver)
```

---

## API Reference

### Core Functions

```julia
# Solver management
available_solvers()                 # List all available solvers
solver_info(solver_name)           # Get detailed solver information
suggest_solver(description)        # AI-powered solver suggestion

# Case management
create_case(name, template)        # Create new case
load_case(path)                    # Load existing case
save_case(case, path)              # Save case configuration

# Mesh operations
generate_mesh(blockmesh_dict)      # Generate structured mesh
import_mesh(filename, format)     # Import external mesh
validate_mesh(mesh)                # Check mesh quality

# Solving
solve!(solver, case)               # Run simulation
monitor_convergence(solver)        # Track convergence
estimate_time_remaining(solver)    # Predict completion time
```

### Named Solver Constructors

```julia
# Flow solvers
FlowSolver(mesh; algorithm=:auto, kwargs...)
CavityFlow(mesh; lid_velocity=[1,0,0], Re=1000, kwargs...)
ChannelFlow(mesh; inlet_velocity=1.0, hydraulic_diameter=0.1, kwargs...)
AerodynamicsSolver(mesh; freestream_conditions=Dict(), kwargs...)

# Specialized solvers
HeatSolver(mesh; thermal_properties=Dict(), coupled_flow=false, kwargs...)
TurbulentFlow(mesh; model=:k_omega_sst, wall_treatment=:wall_functions, kwargs...)
CompressibleSolver(mesh; gas_properties=Dict(), mach_number=0.5, kwargs...)
MultiPhaseSolver(mesh; phase_properties=Dict(), surface_tension=0.07, kwargs...)
```

### Visualization Functions

```julia
# Interactive visualization
FieldViewer(case_path, field_name)
ContourPlot(case_path, field_name; plane=:xy, levels=20)
VectorPlot(case_path, field_name; type=:streamlines, density=1.0)
ParticlePath(case_path, release_points)

# Analysis tools
ForceCalculator(case_path, surfaces; reference_values...)
FlowStatistics(case_path; variables=["U", "p"], time_range=nothing)
EnergyAnalysis(case_path, time_range, fluid_properties)

# Export functions
export_vtk(case_path, output_path; fields=nothing, time=nothing)
export_tecplot(case_path, output_path; fields=nothing, time=nothing)
export_csv(case_path, output_path; fields=nothing, time=nothing)
animate_solution(case_path, output_path; field="U", fps=10)
```

---

## Examples

### Example 1: Lid-Driven Cavity

```julia
using CFD

# Create cavity case
case = CFDCase("cavity_re1000")
    |> set_geometry(width=1.0, height=1.0)
    |> set_mesh(type=:structured, resolution=50)
    |> set_physics(fluid=:air, Re=1000)
    |> set_boundary("top", MovingWall(velocity=[1,0,0]))
    |> set_boundary("walls", NoSlip())

# Solve
solver = CavityFlow(case.mesh, Re=1000)
result = solve!(solver, case)

# Visualize
viewer = FieldViewer("cavity_re1000", "U")
visualize!(viewer)
```

### Example 2: Turbulent Channel Flow

```julia
using CFD

# Set up turbulent channel
case = CFDCase("channel_turbulent")
    |> set_geometry(length=10.0, height=2.0)
    |> set_mesh(type=:structured, resolution=[200, 50])
    |> set_physics(fluid=:air, turbulence=:k_omega_sst)
    |> set_boundary("inlet", FixedVelocity([1,0,0]))
    |> set_boundary("outlet", ZeroGradient())
    |> set_boundary("walls", NoSlip())

# Solve with turbulence
solver = TurbulentFlow(case.mesh, model=:k_omega_sst, y_plus=30.0)
result = solve!(solver, case)

# Calculate wall shear stress
wall_forces = ForceCalculator("channel_turbulent", ["walls"])
forces = calculate_forces!(wall_forces)
```

### Example 3: Heat Transfer

```julia
using CFD

# Conjugate heat transfer
case = CFDCase("heat_exchanger")
    |> set_geometry_from_file("heat_exchanger.geo")
    |> set_mesh(type=:unstructured)
    |> set_physics(fluid=:water, solid=:steel, coupled_heat_transfer=true)
    |> set_boundary("inlet", FixedTemperature(300.0))
    |> set_boundary("walls", HeatFlux(1000.0))

# Solve coupled problem
solver = HeatSolver(case.mesh, coupled_flow=true)
result = solve!(solver, case)

# Analyze heat transfer
heat_analysis = EnergyAnalysis("heat_exchanger", time_range)
heat_results = calculate_energy!(heat_analysis)
println("Heat transfer rate: $(heat_results[:heat_flux]) W")
```

### Example 4: Parallel Simulation

```julia
using CFD, MPI

# Initialize MPI
MPI.Init()

# Large-scale aerodynamics
case = CFDCase("aircraft_simulation")
    |> load_geometry("aircraft.stl")
    |> set_mesh(type=:unstructured, target_cells=10_000_000)
    |> set_physics(fluid=:air, compressible=true, Mach=0.8)

# Parallel solver
num_cores = MPI.Comm_size(MPI.COMM_WORLD)
partitioner = DomainPartitioner(case.mesh, num_cores)
parallel_solver = AerodynamicsSolver(partitioner.parallel_mesh)

# Solve on multiple cores
result = solve!(parallel_solver, case)

# Calculate aerodynamic coefficients
if MPI.Comm_rank(MPI.COMM_WORLD) == 0
    forces = calculate_forces!(parallel_solver)
    println("Drag coefficient: $(forces[:Cd])")
end
```

---

## Troubleshooting

### Common Issues

#### Mesh Quality Problems

```julia
# Check and fix mesh quality
using CFD.MeshValidation

quality = check_mesh_quality(mesh)
if quality.orthogonality < 0.1
    @warn "Poor mesh orthogonality: $(quality.orthogonality)"
    # Suggestions for improvement
    suggest_mesh_improvements(quality)
end
```

#### Convergence Issues

```julia
# Debug convergence problems
using CFD.SIMPLEDebugger, CFD.PressureMatrixDebugger

# Check pressure matrix
pressure_debug = PressureMatrixDebugger(case)
diagnose_pressure_matrix!(pressure_debug)

# SIMPLE algorithm debugging
simple_debug = SIMPLEDebugger(solver)
diagnose_simple_convergence!(simple_debug)
```

#### Performance Optimization

```julia
# Profile solver performance
@time result = solve!(solver, case)

# Memory usage analysis
using CFD.MemoryProfiler
memory_report = profile_memory_usage(solver)
println("Peak memory: $(memory_report.peak_mb) MB")

# GPU acceleration check
if gpu_available() && solver.settings[:use_gpu]
    gpu_performance = benchmark_gpu_performance(solver)
    println("GPU speedup: $(gpu_performance.speedup)x")
end
```

### Error Messages

| Error | Cause | Solution |
|-------|-------|----------|
| `BoundsError in mesh` | Invalid cell indexing | Check mesh generation |
| `Convergence failed` | Poor initial conditions | Improve relaxation factors |
| `GPU memory error` | Insufficient VRAM | Reduce problem size or use CPU |
| `MPI communication error` | Network issues | Check MPI configuration |

### Performance Guidelines

- **Mesh Size**: Start with coarse meshes for debugging
- **Time Steps**: Use adaptive time stepping for transient problems
- **Relaxation**: Conservative relaxation factors for stability
- **Parallel Scaling**: Test scaling before large production runs
- **GPU Memory**: Monitor VRAM usage for large problems

### Getting Help

1. **Documentation**: Check this manual and API reference
2. **Examples**: Review example cases in `/examples` directory
3. **Issues**: Report bugs on GitHub repository
4. **Community**: Join CFD.jl user forum
5. **Support**: Commercial support available

---

## Conclusion

CFD.jl provides a complete, high-performance computational fluid dynamics framework with an exceptional user experience. The integrated ecosystem enables users to go from problem definition to publication-quality results with minimal effort while maintaining full control over numerical methods and performance optimization.

### Next Steps

1. **Explore Examples**: Run the provided example cases
2. **Create Your Case**: Use the case wizard for your application  
3. **Optimize Performance**: Enable parallel and GPU acceleration
4. **Extend Framework**: Develop custom solvers and models
5. **Contribute**: Join the CFD.jl development community

For the latest updates and community discussions, visit the CFD.jl project repository.

---

*CFD.jl User Manual v1.0.0 - Making Computational Fluid Dynamics Accessible to Everyone*