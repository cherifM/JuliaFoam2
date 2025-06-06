# CFD_LLM: Agentic CFD Tool

An intelligent agentic system for computational fluid dynamics (CFD) that dynamically interfaces with CFD.jl and provides AI-powered assistance for boundary condition generation, solver configuration, and physics analysis.

## 🌟 Features

- **Multi-Agent Architecture**: Specialized agents for physics understanding, code synthesis, and orchestration
- **Physics-Aware RAG**: Retrieval system with deep CFD domain knowledge
- **Dynamic CFD.jl Integration**: Seamless interface with your existing CFD.jl installation
- **Intelligent Code Generation**: AI-powered boundary condition and solver code creation
- **Physics Validation**: Automatic checking of conservation laws and physics consistency
- **LLM Flexibility**: Support for both OpenRouter (cloud) and local LLM models
- **Learning System**: Continuously improves based on user interactions and outcomes

## 🚀 Quick Start

### Prerequisites

- Julia 1.9+
- CFD.jl (optional but recommended for full integration)
- OpenRouter API key OR local LLM server (Ollama, etc.)

### Installation

1. Clone this repository into your CFD.jl project:
```bash
cd /path/to/your/CFD.jl/project
git clone <this-repo> agentic-tool
```

2. Install dependencies:
```julia
using Pkg
Pkg.activate("agentic-tool")
Pkg.instantiate()
```

### Basic Usage

```julia
using CFD_LLM

# Option 1: Initialize with OpenRouter (recommended)
initialize_with_openrouter("your-api-key", model="anthropic/claude-3-sonnet")

# Option 2: Initialize with local LLM
initialize_with_local("http://localhost:11434/api/generate", model="llama2:70b")

# Generate boundary conditions
wall_bc = @extend """
Create a no-slip wall boundary condition with sinusoidal temperature variation:
T = 300 + 50*sin(2π*t/10) where t is time in seconds
"""

# Ask for physics advice
advice = @ask """
My turbulent flow simulation is not converging. The k-ε model shows 
unrealistic turbulence levels near the wall. What could be wrong?
"""

# Generate solver configuration
solver = @extend """
Configure a PISO solver for LES of flow around a cylinder at Re=3900
with proper subgrid-scale modeling and adaptive time stepping
"""
```

## 🏗️ Architecture

### Core Components

1. **Physics Ontology**: Knowledge graph of CFD concepts and relationships
2. **Base Agent System**: LLM integration with memory and learning capabilities
3. **Specialist Agents**:
   - Physics Agent: Understands flow physics and validates consistency
   - Code Synthesis Agent: Generates CFD code and boundary conditions
   - Orchestrator Agent: Coordinates multi-agent workflows

4. **RAG System**: Physics-aware retrieval with CFD domain knowledge
5. **CFD Integration**: Dynamic interface with CFD.jl

### Agent Workflow

```mermaid
graph TD
    A[User Request] --> B[Orchestrator Agent]
    B --> C[Physics Agent]
    B --> D[Code Synthesis Agent]
    B --> E[RAG System]
    C --> F[Physics Analysis]
    D --> G[Code Generation]
    E --> H[Relevant Knowledge]
    F --> I[Validation]
    G --> I
    H --> I
    I --> J[Final Response]
```

## 📚 Examples

### Boundary Condition Generation

```julia
# Heated wall with time-varying temperature
@extend """
Create a wall BC for a combustion chamber wall:
- Base temperature: 800K
- Cyclic variation: ±100K with period 0.1s
- Include conjugate heat transfer effects
"""

# Supersonic inlet
@extend """
Generate inlet conditions for Mach 2.5 flow:
- Total pressure: 500 kPa
- Total temperature: 600K
- Flow angle: 10° from horizontal
"""
```

### Solver Configuration

```julia
# LES setup
@extend """
Configure LES solver for wind turbine wake:
- Smagorinsky SGS model
- Wall-adapting local eddy viscosity
- Second-order time stepping
- CFL adaptive time step control
"""

# Multiphase solver
@extend """
Set up VOF solver for dam break:
- Water-air interface tracking
- Surface tension included
- PIMPLE algorithm with 3 outer correctors
"""
```

### Physics Analysis

```julia
# Flow regime analysis
@ask """
For flow over a NACA 0012 airfoil at 15° angle of attack and Re=1e6,
what turbulence model would you recommend and why?
"""

# Troubleshooting
@ask """
My compressible flow solver diverges when Mach number exceeds 0.8.
The mesh has y+ < 1 everywhere. What could cause this instability?
"""
```

## 🔧 Configuration

### LLM Configuration

```julia
# OpenRouter with specific model
config = create_llm_config(
    provider="openrouter",
    model="anthropic/claude-3-opus",  # High-quality for complex physics
    temperature=0.3,  # Lower for code generation
    max_tokens=6000
)
initialize!(config)

# Local LLM with custom endpoint
config = create_llm_config(
    provider="local",
    endpoint="http://localhost:8000/v1/generate",
    model="codellama:34b",
    temperature=0.4
)
initialize!(config)
```

### Task-Specific Configurations

```julia
# Optimized for different tasks
code_config = create_config_for_task(:code_generation)
physics_config = create_config_for_task(:physics_reasoning)
general_config = create_config_for_task(:general)
```

## 🧠 Knowledge Base

The system includes extensive CFD knowledge:

- **Physics Rules**: Conservation laws, dimensional analysis, turbulence constraints
- **BC Templates**: Wall conditions, inlets/outlets, symmetry planes
- **Solver Components**: SIMPLE, PISO, PIMPLE algorithms with best practices
- **Validation Tests**: Physics consistency checks and common error patterns

## 🔌 CFD.jl Integration

### Automatic Detection

The system automatically detects and integrates with CFD.jl when available:

```julia
# Check integration status
status = CFD_LLM.CFDInterface.get_cfd_integration_status()
println(status)

# Create CFD.jl compatible fields
velocity_field = CFD_LLM.CFDInterface.create_cfd_field(:velocity, :vector, mesh)
pressure_field = CFD_LLM.CFDInterface.create_cfd_field(:pressure, :scalar, mesh)
```

### Fallback Mode

When CFD.jl is not available, the system operates in proxy mode, generating code that's compatible but doesn't execute CFD.jl functions directly.

## 🎯 Use Cases

### Research & Development
- Rapid prototyping of boundary conditions
- Physics model validation and selection
- Custom solver development
- Educational physics explanations

### Production CFD
- Automated BC generation for parametric studies
- Solver optimization and troubleshooting
- Quality assurance through physics validation
- Code review and best practice recommendations

### Learning & Education
- Interactive CFD physics explanations
- Step-by-step solver setup guidance
- Common mistake identification and correction
- Best practice recommendations

## 🔍 Advanced Features

### Learning and Adaptation

The system learns from successful interactions:

```julia
# Simulate successful outcome
outcome = SimulationOutcome(
    success=true,
    metrics=Dict("convergence_rate" => 0.95),
    errors=String[],
    performance_data=Dict("cpu_time" => 120.5),
    physics_validation=Dict("conservation_error" => 1e-8)
)

# System learns from this outcome
learn_from_outcome(orchestrator, request, response, outcome)
```

### Custom Knowledge Integration

Add domain-specific knowledge:

```julia
# Add custom boundary condition template
add_document!(retriever, 
    "Custom rotating wall BC with heat transfer...",
    :template,
    Dict(:category => "rotating_machinery"),
    [:wall_bc, :heat_transfer, :rotation]
)
```

## 🤝 Contributing

1. Fork the repository
2. Create a feature branch
3. Add tests for new functionality
4. Ensure all physics validation tests pass
5. Submit a pull request

## 📖 Documentation

- **API Reference**: See docstrings in source code
- **Physics Knowledge**: `knowledge/` directory contains YAML files with CFD concepts
- **Examples**: `examples/` directory with comprehensive usage examples
- **Templates**: `knowledge/bc_templates/` for boundary condition patterns

## ⚠️ Important Notes

- Always validate generated code before use in production
- Physics validation is advisory - final responsibility lies with the user
- LLM responses may occasionally contain inaccuracies
- Test generated boundary conditions thoroughly before deployment

## 📄 License

[Your chosen license here]

## 🙏 Acknowledgments

- CFD.jl community for the excellent computational framework
- OpenRouter for accessible LLM APIs
- Julia community for the robust ecosystem