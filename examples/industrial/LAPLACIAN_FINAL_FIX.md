# Final Fix for Laplacian Operator

## Issue Summary
The Laplacian operator matrix assembly is correct (negative diagonal, positive off-diagonal for -∇²), but the solutions have the wrong sign. This indicates the boundary condition source term is incorrect.

## Root Cause Analysis

### Current Implementation
For Dirichlet BC at boundary face:
```julia
# Line 89: Diagonal contribution (CORRECT)
push!(I, owner_cell_idx); push!(J, owner_cell_idx); push!(V, -coeff_bc)

# Line 92: Source term (WRONG SIGN)
b[owner_cell_idx] += coeff_bc * bc.value(face.center..., current_time)
```

### The Problem
The discretization for a boundary cell with Dirichlet BC should be:

For cell P with boundary face f where φ_f = φ_bc:
```
-∇²φ_P ≈ -(φ_f - φ_P)/(δ²/2) - (φ_E - φ_P)/δ²
        = -2(φ_bc - φ_P)/δ² - (φ_E - φ_P)/δ²
```

Rearranging:
```
[2/δ² + 1/δ²]φ_P - [1/δ²]φ_E = 2φ_bc/δ²
```

In matrix form for -∇²:
- Diagonal: -(2/δ² + 1/δ²) = -3/δ² ✓ (CORRECT)
- Off-diagonal: 1/δ² ✓ (CORRECT)
- RHS: -2φ_bc/δ² (WRONG - we have +2φ_bc/δ²)

## Solution
The boundary condition source term needs to be negated.

## Test Results
With current (wrong) implementation:
- Solving ∇²T = 0 with T(0)=0, T(1)=1 gives T=-x instead of T=x
- All solutions have wrong sign

## Required Change
In `fvm.jl` line 92, change:
```julia
b[owner_cell_idx] += coeff_bc * bc.value(face.center..., current_time)
```
to:
```julia
b[owner_cell_idx] -= coeff_bc * bc.value(face.center..., current_time)
```

This will make the Laplacian operator fully consistent with the -∇² formulation.