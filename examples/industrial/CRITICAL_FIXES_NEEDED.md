# Critical Fixes Needed for Real CFD Implementation

## Priority 1: Fix Laplacian Operator (CRITICAL)

The Laplacian operator is giving 95% error on a simple test. Investigation needed:

### Diagnostic Steps:
1. Print the assembled matrix for a simple 3-cell case
2. Verify face areas and normals are correct
3. Check distance calculations between cell centers
4. Verify boundary condition contributions

### Likely Issues:
- Face area calculation might be wrong
- Distance between cells might be computed incorrectly
- Boundary face handling might be flipped
- Matrix assembly might have sign errors

### Test Case:
```julia
# 1D Laplacian test: d²u/dx² with u=sin(πx)
# Should give -π²sin(πx)
# Currently gives ~10% of expected value
```

## Priority 2: Implement Rhie-Chow Interpolation

Current implementation uses simple linear interpolation for face velocities, causing checkerboard oscillations.

### Required Implementation:
```julia
function rhie_chow_interpolation(U, p, mesh, dt)
    U_f = Vector{SVector{3,Float64}}(undef, length(mesh.faces))
    
    for face in mesh.faces
        # Linear interpolation
        U_bar = 0.5 * (U[face.owner] + U[face.neighbor])
        
        # Pressure gradient at face
        ∇p_f = (p[face.neighbor] - p[face.owner]) / distance
        
        # Rhie-Chow correction
        d_f = dt * face.area / (0.5 * (Vol_P + Vol_N))
        U_f[face.id] = U_bar - d_f * ∇p_f * face.normal
    end
    
    return U_f
end
```

## Priority 3: Fix Pressure-Velocity Coupling

### Current Issues:
1. Velocity correction applied to cells but not faces
2. No flux correction after pressure correction
3. Missing pressure reference point

### Required Sequence:
```julia
# 1. Momentum predictor
U_star = solve_momentum(U_old, p_old)

# 2. Face fluxes with Rhie-Chow
phi = calculate_face_fluxes_RC(U_star, p_old)

# 3. Pressure correction equation
div_phi = calculate_divergence(phi)
solve(∇²p' = ρ/dt * div_phi)

# 4. Correct fluxes FIRST
phi_corrected = phi - (dt/ρ) * ∇p'_f * A_f

# 5. Then correct velocities
U_new = U_star - (dt/ρ) * ∇p'
```

## Priority 4: Boundary Condition Consistency

### Issues Found:
- BC functions called with varying arguments (2, 3, or 4)
- No consistent interface for 2D vs 3D

### Fix Required:
```julia
# Standardize BC interface
struct DirichletBC{T}
    value::T  # Can be constant or function
    
    function DirichletBC(val::T) where T
        new{T}(val)
    end
    
    function DirichletBC(f::Function)
        new{Function}(f)
    end
end

# Add evaluation method
function evaluate_bc(bc::DirichletBC, x, y, z, t)
    if bc.value isa Function
        # Handle variable args
        try
            return bc.value(x, y, z, t)
        catch
            try
                return bc.value(x, y, t)
            catch
                return bc.value(x, y)
            end
        end
    else
        return bc.value
    end
end
```

## Priority 5: Stabilization Measures

### Add Under-Relaxation:
```julia
# Field under-relaxation
U = α_U * U_new + (1 - α_U) * U_old
p = α_p * p_new + (1 - α_p) * p_old

# Flux under-relaxation (CRITICAL)
phi = α_phi * phi_new + (1 - α_phi) * phi_old
```

### Add Pressure Reference:
```julia
# Fix pressure at one point
p[1] = 0.0  # or use mean pressure = 0
```

### Add Divergence Limiter:
```julia
# Limit divergence to prevent explosion
div_U = clamp.(div_U, -max_div, max_div)
```

## Test Strategy

### Level 1: Unit Tests
1. Test Laplacian on 1D with Dirichlet BCs
2. Test gradient on linear field
3. Test divergence on uniform flow

### Level 2: Simple Physics
1. 1D steady heat conduction
2. 2D Laplace equation
3. 2D steady heat with source

### Level 3: Flow Tests
1. 1D convection-diffusion
2. 2D lid-driven cavity (Re=100)
3. 2D channel flow

### Level 4: Complex Cases
1. 2D backward-facing step
2. 2D cylinder
3. Finally: Ahmed body

## Implementation Order

1. **Week 1**: Fix Laplacian operator
   - Debug matrix assembly
   - Fix boundary handling
   - Achieve <1% error on test cases

2. **Week 2**: Implement Rhie-Chow
   - Add face velocity interpolation
   - Test on checkered pressure field
   - Verify divergence-free

3. **Week 3**: Fix SIMPLE algorithm
   - Correct flux correction sequence
   - Add pressure reference
   - Test on lid-driven cavity

4. **Week 4**: Add stabilization
   - Implement proper under-relaxation
   - Add limiters
   - Test on channel flow

5. **Week 5**: Complex geometries
   - Test backward-facing step
   - Debug any remaining issues
   - Attempt Ahmed body

## Success Criteria

- Laplacian test: <1% error
- Channel flow: Parabolic profile within 5%
- Lid-driven cavity: Correct vortex structure
- Mass conservation: <1e-10 error
- Ahmed body: Stable convergence (even if Cd/Cl off)