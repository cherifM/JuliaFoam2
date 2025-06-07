# Turbulence Modeling in CFD.jl

CFD.jl provides a comprehensive suite of turbulence models for engineering applications, from RANS models to Large Eddy Simulation capabilities.

## 🌪️ RANS Models

### k-ε Turbulence Model
Industry-standard two-equation model for engineering flows:

```julia
using CFD.Physics

# Standard k-epsilon model
turbulence = KEpsilonModel(
    C_mu = 0.09,    # Turbulent viscosity constant
    C_1 = 1.44,     # Production constant
    C_2 = 1.92,     # Dissipation constant
    sigma_k = 1.0,  # k diffusion constant
    sigma_e = 1.3   # ε diffusion constant
)

# Compute turbulent viscosity
nut = compute_turbulent_viscosity(k, epsilon, turbulence)

# Apply to momentum equation
momentum_eq = ∂𝐮/∂t + ∇⋅(𝐮⊗𝐮) = -∇p + ∇⋅((ν+νₜ)∇𝐮)
```

### Enhanced k-ε with Buoyancy
For natural convection and mixed convection flows:

```julia
# k-epsilon with buoyancy effects
turbulence_buoyant = KEpsilonModel(
    buoyancy = true,
    beta = 2.1e-4,      # Thermal expansion coefficient
    Pr_t = 0.85,        # Turbulent Prandtl number
    g = SVector(0, 0, -9.81)  # Gravity vector
)

# Buoyancy production term
G_k = compute_buoyancy_production(nut, T, turbulence_buoyant)

# Modified k equation: ∂k/∂t + ∇⋅(𝐮k) = ∇⋅((ν+νₜ/σₖ)∇k) + 𝒫ₖ + Gₖ - ε
```

### k-ω SST Model (Advanced)
More accurate for adverse pressure gradients and separation:

```julia
# k-omega SST model (in development)
sst_model = KOmegaSSTModel(
    beta_star = 0.09,
    sigma_k1 = 0.85,
    sigma_k2 = 1.0,
    sigma_w1 = 0.5,
    sigma_w2 = 0.856,
    beta1 = 0.075,
    beta2 = 0.0828
)

# Solve coupled k-ω system
solve_turbulence!(U, k, omega, sst_model)
```

## 🧱 Wall Treatment

### Standard Wall Functions
Law-of-the-wall implementation for near-wall regions:

```julia
# Compute y+ values
y_plus = compute_y_plus(mesh, U, wall_patches)

# Apply wall functions where y+ > 30
apply_wall_functions!(nut, y_plus, wall_patches)

# Enhanced wall function treatment
enhanced_wf = EnhancedWallFunction(
    kappa = 0.41,        # von Karman constant
    E = 9.8,             # Wall function constant
    y_plus_lam = 11.06   # Laminar sublayer limit
)

apply_enhanced_wall_functions!(nut, U, y_plus, enhanced_wf)
```

### Low-Reynolds Number Models
For refined near-wall resolution:

```julia
# Low-Re k-epsilon model
low_re_ke = LowReynoldsKEpsilon(
    C_mu = 0.09,
    f_mu = true,    # Enable viscous damping function
    f_1 = true,     # Enable wall damping in ε equation
    f_2 = true      # Enable wall reflection term
)

# Damping functions
f_mu = compute_mu_damping(Re_t, y_plus)
nut_effective = nut * f_mu
```

## 🌊 Large Eddy Simulation (LES)

### Smagorinsky Subgrid-Scale Model
Classic LES model for isotropic turbulence:

```julia
using CFD.Physics

# Smagorinsky SGS model
sgs_model = SmagorinskyModel(
    C_s = 0.17,          # Smagorinsky constant
    van_driest = true,   # Van Driest damping near walls
    A_plus = 25.0        # Van Driest constant
)

# Compute subgrid-scale viscosity
nut_sgs = compute_sgs_viscosity(U, sgs_model, mesh)

# LES filtered equations
@physics LES_Flow begin
    @equation momentum (∂𝐮/∂t + ∇⋅(𝐮⊗𝐮) = -∇p + ∇⋅((ν+νₜ)∇𝐮))
    @equation continuity (∇⋅𝐮 = 0)
end
```

### Dynamic Smagorinsky Model
Adaptive model coefficient:

```julia
# Dynamic Smagorinsky (in development)
dynamic_sgs = DynamicSmagorinsky(
    test_filter_ratio = 2.0,  # Test/grid filter ratio
    averaging = :planar       # Spatial averaging method
)

# Dynamically computed model coefficient
C_s_dynamic = compute_dynamic_coefficient(U, dynamic_sgs, mesh)
```

### Wall-Adapting Local Eddy-Viscosity (WALE)
Improved near-wall behavior:

```julia
# WALE SGS model
wale_model = WALEModel(
    C_w = 0.325,     # WALE constant
    n = 3.0          # Exponent in strain rate tensor
)

nut_wale = compute_wale_viscosity(U, wale_model, mesh)
```

## 🔥 Heat Transfer with Turbulence

### Turbulent Thermal Diffusion
Heat transfer in turbulent flows:

```julia
# Turbulent heat transfer
@physics TurbulentHeatTransfer begin
    @equation momentum (∂𝐮/∂t + ∇⋅(𝐮⊗𝐮) = -∇p + ∇⋅((ν+νₜ)∇𝐮) + 𝐠β(T-T₀))
    @equation energy (∂T/∂t + ∇⋅(𝐮T) = ∇⋅((α+αₜ)∇T) + Q̇)
    @equation tke (∂k/∂t + ∇⋅(𝐮k) = ∇⋅((ν+νₜ/σₖ)∇k) + 𝒫ₖ + Gₖ - ε)
    @equation dissipation (∂ε/∂t + ∇⋅(𝐮ε) = ∇⋅((ν+νₜ/σₑ)∇ε) + C₁ₑ(ε/k)(𝒫ₖ+C₃ₑGₖ) - C₂ₑε²/k)
end

# Turbulent thermal diffusivity
alpha_t = nut / Pr_t  # Pr_t = turbulent Prandtl number

# Buoyancy production in k equation
G_k = -g⃗ ⋅ (ρβαₜ∇T)
```

### Conjugate Heat Transfer
Solid-fluid heat transfer coupling:

```julia
# Conjugate heat transfer setup
solid_region = SolidRegion(thermal_conductivity=50.0, density=7800.0, cp=460.0)
fluid_region = FluidRegion(turbulence_model=turbulence)

# Interface coupling
interface = ConjugateInterface(solid_region, fluid_region)
setup_conjugate_coupling!(interface, T_solid, T_fluid)
```

## 🎯 Turbulence Model Selection

### Automatic Model Selection
Choose optimal model based on flow characteristics:

```julia
function select_turbulence_model(flow_conditions)
    Re = flow_conditions.reynolds_number
    y_plus_avg = flow_conditions.average_y_plus
    
    if Re < 1000
        return LaminarModel()
    elseif y_plus_avg > 30 && flow_conditions.attached_flow
        return KEpsilonModel(wall_functions=true)
    elseif flow_conditions.separation_expected
        return KOmegaSSTModel()
    elseif flow_conditions.requires_unsteady_detail
        return SmagorinskyModel(C_s=0.17)
    else
        return KEpsilonModel()
    end
end

# Use automatic selection
turbulence = select_turbulence_model(flow_analysis)
```

### Model Comparison
Compare different turbulence models:

```julia
# Define test models
models = [
    ("Laminar", LaminarModel()),
    ("k-ε Standard", KEpsilonModel()),
    ("k-ε RNG", KEpsilonRNGModel()),
    ("k-ω SST", KOmegaSSTModel()),
    ("LES Smagorinsky", SmagorinskyModel(C_s=0.17))
]

# Run comparison study
results = Dict()
for (name, model) in models
    @info "Running $name model..."
    results[name] = solve_turbulent_flow(case_setup, model)
end

# Analyze results
compare_turbulence_models(results, reference_data)
```

## 🧪 Turbulence Model Validation

### Standard Test Cases
Validate against experimental data:

```julia
# Flat plate boundary layer validation
function validate_flat_plate_boundary_layer()
    # Set up flat plate case
    mesh = generate_flat_plate_mesh(Re_theta=1000)
    
    # k-epsilon simulation
    ke_model = KEpsilonModel()
    U_ke, cf_ke = solve_flat_plate(mesh, ke_model)
    
    # Compare with Blasius solution
    cf_blasius = 0.664 / sqrt(Re_x)
    error = abs(cf_ke - cf_blasius) / cf_blasius
    
    @test error < 0.05  # 5% tolerance
end

# Backward-facing step validation
function validate_backward_step()
    mesh = generate_backward_step_mesh(expansion_ratio=2.0)
    
    models_to_test = [
        KEpsilonModel(),
        KOmegaSSTModel(),
        SmagorinskyModel(C_s=0.17)
    ]
    
    for model in models_to_test
        result = solve_backward_step(mesh, model)
        validate_reattachment_length(result, experimental_data)
    end
end
```

### Convergence Studies
Verify spatial and temporal convergence:

```julia
# Grid convergence study for turbulence models
function grid_convergence_study(base_mesh_size)
    mesh_sizes = [base_mesh_size, base_mesh_size/2, base_mesh_size/4]
    results = []
    
    for size in mesh_sizes
        mesh = generate_test_mesh(size)
        result = solve_turbulent_flow(mesh, KEpsilonModel())
        push!(results, result)
    end
    
    # Analyze convergence order
    order = compute_convergence_order(results)
    @test order > 1.8  # Nearly second-order convergence
end
```

## 🔧 Advanced Turbulence Features

### Transitional Flows
Models for laminar-turbulent transition:

```julia
# γ-Re_θ transition model (in development)
transition_model = GammaReThetaModel(
    correlation = "Langtry-Menter",
    Tu_ref = 0.03  # Reference turbulence intensity
)

# Intermittency equation
# ∂γ/∂t + ∇⋅(𝐮γ) = ∇⋅((ν+νₜ/σᵧ)∇γ) + Pᵧ - Eᵧ
```

### Compressible Turbulence
High-speed flow turbulence modeling:

```julia
# Compressible k-epsilon model
compressible_ke = CompressibleKEpsilon(
    dilatation_dissipation = true,  # Include dilatational dissipation
    pressure_dilatation = true,     # Pressure-dilatation correlation
    gradient_mach_correction = true # High Mach number corrections
)

# Modified dissipation: ε_total = ε_solenoidal + ε_dilatational
```

### Multiphase Turbulence
Turbulence in multiphase flows:

```julia
# Mixture turbulence model
mixture_turbulence = MixtureKEpsilon(
    phases = [water_phase, air_phase],
    mixture_viscosity = :volume_averaged,
    buoyancy_effects = true
)

# Phase-specific turbulent viscosity
nut_water = compute_phase_turbulent_viscosity(k, epsilon, water_phase)
nut_air = compute_phase_turbulent_viscosity(k, epsilon, air_phase)
```

## 📊 Performance Optimization

### Turbulence Solver Efficiency
Optimize turbulence equation solution:

```julia
# Efficient turbulence solver
turbulence_solver = TurbulenceSolver(
    coupling = :segregated,        # Segregated vs coupled solution
    under_relaxation = 0.7,        # Under-relaxation factors
    max_iterations = 10,           # Inner iterations
    convergence_tolerance = 1e-4   # Residual tolerance
)

# Adaptive under-relaxation
if residual_increasing()
    reduce_under_relaxation!(turbulence_solver, factor=0.8)
elseif residual_decreasing_fast()
    increase_under_relaxation!(turbulence_solver, factor=1.1)
end
```

### GPU Acceleration for Turbulence
GPU-accelerated turbulence computations:

```julia
using CUDA

if CUDA.functional()
    # GPU turbulent viscosity computation
    nut_gpu = compute_turbulent_viscosity_gpu(k_gpu, epsilon_gpu)
    
    # GPU wall function application
    apply_wall_functions_gpu!(nut_gpu, y_plus_gpu, wall_masks_gpu)
    
    @info "Using GPU acceleration for turbulence calculations"
else
    @warn "CUDA not available, using CPU for turbulence calculations"
end
```

## 🎯 Best Practices

### 1. Model Selection Guidelines
- **External aerodynamics**: k-ε with wall functions
- **Internal flows**: k-ω SST for better near-wall treatment
- **Separated flows**: k-ω SST or LES
- **Natural convection**: k-ε with buoyancy
- **Transition flows**: γ-Re_θ transition models

### 2. Mesh Requirements
```julia
# Check mesh quality for turbulence models
function check_turbulence_mesh_quality(mesh, turbulence_model)
    if isa(turbulence_model, KEpsilonModel) && turbulence_model.wall_functions
        # Wall function requirements
        y_plus = compute_y_plus(mesh)
        @assert 30 < mean(y_plus) < 300 "y+ should be between 30-300 for wall functions"
    elseif isa(turbulence_model, LowReynoldsModel)
        # Low-Re requirements
        @assert maximum(y_plus) < 1.0 "y+ < 1 required for low-Re models"
    end
end
```

### 3. Initialization Strategies
```julia
# Proper turbulence initialization
function initialize_turbulence_fields(U_inlet, turbulence_intensity=0.05)
    k_inlet = 1.5 * (turbulence_intensity * norm(U_inlet))^2
    epsilon_inlet = C_mu^0.75 * k_inlet^1.5 / (0.07 * hydraulic_diameter)
    
    # Initialize with reasonable values everywhere
    k_field = ScalarField(:k, mesh, k_inlet * 0.1)  # Start low
    epsilon_field = ScalarField(:epsilon, mesh, epsilon_inlet * 0.1)
    
    return k_field, epsilon_field
end
```

## 🧪 Testing and Validation

Run turbulence model validation:
```bash
# Test all turbulence models
./validation/run_validation.sh --phase 8

# Test specific model
CFD_TURBULENCE_MODEL=ke julia --project=. validation/phase8_turbulence_models.jl

# Compare models
julia --project=. examples/turbulence_model_comparison.jl
```

## 📚 Further Reading

- [Turbulence Theory](turbulence_theory.md)
- [Wall Function Implementation](wall_functions.md)
- [LES Guidelines](les_best_practices.md)
- [Validation Test Cases](validation_cases.md)