# Mathematical Corrections Implementation Guide for CFD.jl

This guide provides step-by-step instructions for fixing the mathematical issues in the FVM implementation.

## 🔴 Critical Issues Identified

1. **Sign Convention Error**: Laplacian matrix had wrong signs (negative diagonal, positive off-diagonal)
2. **Missing Rhie-Chow Interpolation**: Pressure-velocity decoupling in SIMPLE algorithm
3. **Incorrect Boundary Handling**: Boundary conditions not properly integrated into operators
4. **Non-Conservative Operators**: Gradient/divergence operators didn't satisfy discrete conservation
5. **Incorrect Under-relaxation**: Applied incorrectly in SIMPLE algorithm

## ✅ Corrections Required

### 1. Fix Laplacian Matrix Assembly (`src/Numerics/fvm.jl`)

**Current Issue**: Lines ~154-159 and ~180-185 have wrong signs

**Fix Required**:
```julia
# BEFORE (WRONG):
push!(I, owner_cell_idx); push!(J, owner_cell_idx); push!(V, -coeff_orthogonal)
push!(I, owner_cell_idx); push!(J, neighbor_cell_idx); push!(V, coeff_orthogonal)

# AFTER (CORRECT):
push!(I, owner_cell_idx); push!(J, owner_cell_idx); push!(V, coeff_orthogonal)    # Positive diagonal
push!(I, owner_cell_idx); push!(J, neighbor_cell_idx); push!(V, -coeff_orthogonal) # Negative off-diagonal
```

**Verification**: The matrix should satisfy:
- Diagonal entries > 0
- Off-diagonal entries ≤ 0
- Row sums ≈ 0 (for internal cells with Neumann BC)

### 2. Fix Gradient Operator (`src/Numerics/fvc.jl`)

**Current Issue**: Boundary contributions not properly handled

**Fix Required**:
```julia
# Add proper boundary handling in grad() function
for (patch_name, faces_indices) in mesh.boundaries
    if haskey(field.boundary_conditions, patch_name)
        bc = field.boundary_conditions[patch_name]
        for f_idx in faces_indices
            face = mesh.faces[f_idx]
            owner_idx = face.owner
            
            # Get boundary value based on BC type
            phi_b = if bc isa DirichletBC
                bc.value(face.center..., current_time)
            elseif bc isa NeumannBC
                field.data[owner_idx] + bc.gradient * norm(face.center - mesh.cells[owner_idx].center)
            else
                field.data[owner_idx]
            end
            
            S_f_vec = face.normal * face.area
            grad_data[owner_idx] += phi_b * S_f_vec / mesh.cells[owner_idx].volume
        end
    end
end
```

### 3. Implement Rhie-Chow Interpolation (`src/Numerics/fvc.jl`)

**Current Issue**: Missing pressure-velocity coupling

**Add to divergence calculation**:
```julia
function rhie_chow_flux(U, face, owner, neighbor, mesh, rhie_chow_data)
    # Linear interpolation of velocity
    g_f = face_distance_weight(face, mesh.cells[owner], mesh.cells[neighbor])
    U_f = g_f * U[:, owner] + (1 - g_f) * U[:, neighbor]
    
    # Pressure gradient correction
    p = rhie_chow_data[:p]
    aP = rhie_chow_data[:aP]
    
    # Distance and face normal
    d_vec = mesh.cells[neighbor].center - mesh.cells[owner].center
    δ = norm(d_vec)
    n = normalize(face.normal)
    
    # Average 1/aP at face (harmonic mean)
    aP_f = 2.0 / (1.0/aP[owner] + 1.0/aP[neighbor])
    
    # Pressure difference
    Δp = p[neighbor] - p[owner]
    
    # Rhie-Chow correction
    correction = (1.0/aP_f) * (Δp/δ) * n * face.area
    
    # Corrected flux
    return dot(U_f - correction, face.normal * face.area)
end
```

### 4. Fix SIMPLE Algorithm (`src/Solvers/incompressibleSolvers.jl`)

**Current Issues**:
- Incorrect under-relaxation
- Missing Rhie-Chow in pressure equation
- Wrong face flux correction

**Key Fixes**:

```julia
# 1. Correct under-relaxation in momentum predictor
for i in 1:num_cells
    A_diag_original = A_U_component[i, i]
    A_U_component[i, i] = A_diag_original / alpha_u
    b_U_component[i] += (1.0 - alpha_u) / alpha_u * A_diag_original * U_old[i]
end

# 2. Store diagonal coefficients for Rhie-Chow
A_U_diag[i] = A_U_component[i, i]

# 3. Apply Rhie-Chow in pressure correction equation
for face_idx in 1:num_faces
    # ... face setup ...
    
    # Rhie-Chow corrected flux
    flux = rhie_chow_face_flux(U_star, p, A_U_diag, face, mesh)
    
    # Add to continuity equation
    b_p[owner] += flux
    b_p[neighbor] -= flux
end

# 4. Correct velocity with pressure gradient
for i in 1:num_cells
    U_new[i] = U_star[i] - (1/A_U_diag[i]) * grad_p_prime[i]
end
```

### 5. Boundary Condition Integration

**For all operators, ensure**:

1. **Dirichlet BC**: Add contribution to matrix diagonal and source
2. **Neumann BC**: Add flux contribution to source only
3. **Mixed/Robin BC**: Handle both value and gradient parts

Example for Laplacian:
```julia
if bc isa DirichletBC
    # Matrix contribution
    push!(I, owner); push!(J, owner); push!(V, D_boundary)
    # Source contribution
    b[owner] += D_boundary * bc.value
elseif bc isa NeumannBC
    # Source contribution only
    b[owner] += gamma * bc.gradient * face.area
end
```

## 🧪 Validation Tests

### Test 1: Matrix Sign Convention
```julia
# Create simple laplacian matrix
A = fvm.laplacian(1.0, field)

# Check signs
@test all(diag(A.A) .> 0)  # Positive diagonal
@test all(A.A[i,j] <= 0 for i,j in pairs if i != j)  # Non-positive off-diagonal
```

### Test 2: Conservation
```julia
# Divergence of constant should be zero
U_const = ones(3, n_cells)
divU = fvc.div(U_const)
@test maximum(abs.(divU)) < 1e-12
```

### Test 3: Accuracy
```julia
# Solve ∇²φ = f with known solution
# For φ = sin(πx), f = π²sin(πx)
solution = solve_laplacian(f)
analytical = sin.(π .* x_centers)
@test norm(solution - analytical) / norm(analytical) < 0.01
```

### Test 4: SIMPLE Convergence
```julia
# Lid-driven cavity at Re=100
solver = SIMPLESolver(mesh, U, p, 0.7, 0.3)
converged = solve_timestep!(solver, nu, dt, bc)
@test converged
@test maximum(abs.(divergence(U))) < 1e-5
```

## 📊 Expected Improvements

After implementing these corrections:

1. **Stability**: No more diverging solutions
2. **Accuracy**: Second-order convergence on structured meshes
3. **Conservation**: Machine-precision mass conservation
4. **Robustness**: Handles non-orthogonal meshes correctly
5. **Physical**: No pressure-velocity decoupling

## 🚀 Implementation Order

1. **Phase 1**: Fix matrix signs in laplacian (immediate stability improvement)
2. **Phase 2**: Fix gradient/divergence operators (conservation)
3. **Phase 3**: Add Rhie-Chow interpolation (pressure-velocity coupling)
4. **Phase 4**: Fix SIMPLE algorithm (convergence)
5. **Phase 5**: Comprehensive testing and validation

## ⚠️ Common Pitfalls to Avoid

1. **Don't forget face orientation**: Normal should point from owner to neighbor
2. **Use consistent interpolation**: Same scheme for all operators
3. **Handle boundaries explicitly**: Don't rely on ghost cells
4. **Check matrix symmetry**: For pure diffusion problems
5. **Verify conservation**: Sum of fluxes = 0 for closed domain

## 📝 Code Review Checklist

- [ ] All diagonal entries positive in diffusion matrices
- [ ] All off-diagonal entries non-positive in diffusion matrices
- [ ] Boundary conditions properly applied to matrix AND source
- [ ] Rhie-Chow interpolation used for face velocities
- [ ] Under-relaxation applied correctly (modify diagonal, not solution)
- [ ] Conservation verified (sum of fluxes = 0)
- [ ] Convergence tested on standard problems
- [ ] Non-orthogonal correction included for skewed meshes

This guide ensures mathematically correct FVM implementation that matches established CFD theory and practice.