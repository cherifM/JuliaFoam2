# Real CFD Implementation Plan for Ahmed Body

## Problem Analysis

From the simulation output, we identified these critical issues:

1. **Continuity Error Explosion**: 2.75e-04 → 1.85e+233
   - Root cause: Improper pressure-velocity coupling
   - No real Rhie-Chow interpolation
   - Incorrect divergence calculation

2. **Turbulence Fields Divergence**: k, ω → NaN after 200 iterations
   - Root cause: No limiters on turbulence quantities
   - Missing source term linearization
   - No under-relaxation in turbulence equations

3. **Stuck Residuals**: U and p residuals = 0.666
   - Root cause: Oversimplified matrix assembly
   - No proper discretization of convection/diffusion terms

## Implementation Plan

### Phase 1: Core Discretization (Critical)

#### 1.1 Implement Real Gradient Operator
```julia
function calculate_gradient_gauss(field, mesh)
    # For each cell, calculate gradient using Gauss theorem
    # ∇φ = (1/V) ∑_f φ_f S_f
    gradients = Vector{SVector{3,Float64}}(undef, length(mesh.cells))
    
    for cell_id in 1:length(mesh.cells)
        grad = SVector(0.0, 0.0, 0.0)
        cell = mesh.cells[cell_id]
        
        for face_id in cell.faces
            face = mesh.faces[face_id]
            # Interpolate field to face
            φ_f = interpolate_to_face(field, face, mesh)
            # Add contribution
            if face.owner == cell_id
                grad += φ_f * face.area
            else
                grad -= φ_f * face.area
            end
        end
        
        gradients[cell_id] = grad / cell.volume
    end
    
    return gradients
end
```

#### 1.2 Implement Real Laplacian Operator
```julia
function assemble_laplacian_matrix(mesh, diffusivity)
    # Build sparse matrix for ∇·(Γ∇φ)
    n = length(mesh.cells)
    I, J, V = Int[], Int[], Float64[]
    
    for face in mesh.faces
        owner = face.owner
        neighbour = face.neighbour
        
        # Face interpolation factor
        gDiff = face.area * diffusivity / distance(owner, neighbour)
        
        # Owner contribution
        push!(I, owner); push!(J, owner); push!(V, gDiff)
        
        if neighbour > 0  # Internal face
            push!(I, owner); push!(J, neighbour); push!(V, -gDiff)
            push!(I, neighbour); push!(J, owner); push!(V, -gDiff)
            push!(I, neighbour); push!(J, neighbour); push!(V, gDiff)
        end
    end
    
    return sparse(I, J, V, n, n)
end
```

### Phase 2: SIMPLE Algorithm Fix

#### 2.1 Proper Momentum Predictor
```julia
function solve_momentum_equation(U, p, mesh, ν, Δt)
    # Assemble momentum matrix with real discretization
    # [∂U/∂t + ∇·(UU) - ∇·(ν∇U)] = -∇p
    
    for dim in 1:3
        # Extract velocity component
        u = [U[i][dim] for i in 1:length(U)]
        
        # Convection matrix
        C = assemble_convection_matrix(U, mesh)
        
        # Diffusion matrix  
        D = assemble_laplacian_matrix(mesh, ν)
        
        # Time derivative
        M = (1/Δt) * sparse(I, length(u), length(u))
        
        # Pressure gradient
        ∇p = calculate_gradient_gauss(p, mesh)
        source = -[∇p[i][dim] for i in 1:length(∇p)]
        
        # Solve: (M + C - D)u = Mu_old + source
        A = M + C - D
        b = M * u + source
        
        u_new = A \ b
        
        # Update velocity component
        for i in 1:length(U)
            U[i] = setindex(U[i], u_new[i], dim)
        end
    end
end
```

#### 2.2 Pressure Correction with Rhie-Chow
```julia
function solve_pressure_correction(U, p, mesh, Δt)
    # Build pressure Laplacian with Rhie-Chow interpolation
    # ∇²p' = (ρ/Δt)∇·U*
    
    # Calculate face velocities with Rhie-Chow
    U_f = Vector{SVector{3,Float64}}(undef, length(mesh.faces))
    
    for (f_id, face) in enumerate(mesh.faces)
        # Linear interpolation
        U_linear = interpolate_to_face(U, face, mesh)
        
        # Pressure gradient at face
        ∇p_f = interpolate_gradient_to_face(p, face, mesh)
        
        # Rhie-Chow correction
        d_f = Δt / ρ  # Simplified - should use momentum AP coefficients
        U_f[f_id] = U_linear - d_f * ∇p_f
    end
    
    # Calculate divergence
    div_U = calculate_divergence_from_faces(U_f, mesh)
    
    # Solve pressure correction
    A_p = assemble_laplacian_matrix(mesh, 1.0)
    p_correction = A_p \ (ρ/Δt * div_U)
    
    return p_correction
end
```

### Phase 3: Turbulence Model Stabilization

#### 3.1 Add Limiters and Source Linearization
```julia
function solve_k_omega_equations(k, ω, U, mesh, ν)
    # Production term with limiter
    Pk = calculate_production_limited(U, k, ω, mesh, ν)
    
    # k equation with source linearization
    for i in 1:length(k)
        # Limit production
        Pk[i] = min(Pk[i], 10.0 * β_star * k[i] * ω[i])
        
        # Source terms
        Sp = Pk[i]
        Su = -β_star * ω[i]  # Linearized dissipation
        
        # Under-relaxed update
        k_new = (k[i] + Δt * Sp) / (1.0 - Δt * Su)
        k[i] = α_k * max(k_new, k_min) + (1 - α_k) * k[i]
    end
    
    # ω equation with cross-diffusion
    for i in 1:length(ω)
        # Cross-diffusion term
        CDkω = calculate_cross_diffusion(k, ω, mesh)
        
        # Source terms with limiter
        Sω = α * Pk[i] / max(k[i], k_min) - β * ω[i]
        
        # Under-relaxed update
        ω_new = ω[i] + Δt * (Sω + CDkω[i])
        ω[i] = α_ω * max(ω_new, ω_min) + (1 - α_ω) * ω[i]
    end
end
```

### Phase 4: Boundary Conditions

#### 4.1 Implement Proper BC Enforcement
```julia
function apply_boundary_conditions!(U, p, k, ω, mesh, patches)
    for (patch_name, cell_ids) in patches
        if patch_name == "inlet"
            for id in cell_ids
                U[id] = U_inlet
                k[id] = k_inlet
                ω[id] = ω_inlet
            end
        elseif patch_name == "walls"
            for id in cell_ids
                U[id] = SVector(0.0, 0.0, 0.0)  # No-slip
                # Wall functions for k-ω
                y_plus = calculate_yplus(id, mesh, ν)
                ω[id] = 6*ν / (β * y_plus^2)  # ω wall function
                k[id] = 0.0  # k=0 at wall
            end
        elseif patch_name == "outlet"
            # Zero gradient - do nothing
        end
    end
end
```

### Phase 5: Testing Strategy

1. **Unit Tests for Operators**
   - Test gradient operator on linear field
   - Test Laplacian on analytical solution
   - Verify conservation properties

2. **Simple Test Cases**
   - 2D channel flow (should get parabolic profile)
   - Flow over backward-facing step
   - 2D cylinder (verify drag coefficient)

3. **Gradual Complexity**
   - Start with laminar flow
   - Add turbulence model
   - Finally attempt Ahmed body

### Phase 6: Numerical Stability Measures

1. **Add CFL-based time stepping**
```julia
function calculate_timestep(U, mesh, CFL=0.5)
    Δt_min = Inf
    for (i, cell) in enumerate(mesh.cells)
        U_mag = norm(U[i])
        Δx = cell.volume^(1/3)  # Characteristic length
        Δt_local = CFL * Δx / max(U_mag, 1e-10)
        Δt_min = min(Δt_min, Δt_local)
    end
    return Δt_min
end
```

2. **Add divergence limiters**
3. **Implement adaptive under-relaxation**

## Implementation Order

1. Start with core operators (gradient, Laplacian)
2. Test on simple Laplace equation
3. Implement proper momentum equation
4. Fix pressure-velocity coupling
5. Test on 2D channel flow
6. Add turbulence model with limiters
7. Test on backward-facing step
8. Finally attempt Ahmed body

## Success Criteria

- Channel flow: Achieve parabolic velocity profile
- Backward-facing step: Correct reattachment length
- 2D cylinder: Cd within 10% of experimental
- Ahmed body: Stable convergence, Cd within 20% of experimental