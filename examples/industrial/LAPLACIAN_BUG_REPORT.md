# Laplacian Operator Bug Report

## Issue Identified
The `CFD.Numerics.fvm.laplacian` function implements **-∇²φ** (negative Laplacian) instead of **∇²φ** (positive Laplacian).

## Evidence

### Test Results
- 1D test of d²/dx²(x²) = 2:
  - Expected: 2.0
  - Got: 0.667 (factor of 3 error due to wrong sign + BC handling)
  - Error: 72%

### Matrix Analysis
For a 3-cell 1D mesh, the assembled matrix is:
```
[-9   3   0]
[ 3  -6   3]
[ 0   3  -9]
```

This represents **-∇²** because:
- Diagonal entries are negative
- Off-diagonal entries are positive

Standard FVM discretization should give:
```
[+9  -3   0]
[-3  +6  -3]
[ 0  -3  +9]
```

## Root Cause

In `src/Numerics/fvm.jl`:

### Lines 131-136 (Internal faces):
```julia
# Owner cell (P) contributions - orthogonal part
push!(I, owner_cell_idx); push!(J, owner_cell_idx); push!(V, -coeff_orthogonal)
push!(I, owner_cell_idx); push!(J, neighbor_cell_idx); push!(V, coeff_orthogonal)

# Neighbor cell (N) contributions - orthogonal part
push!(I, neighbor_cell_idx); push!(J, neighbor_cell_idx); push!(V, -coeff_orthogonal)
push!(I, neighbor_cell_idx); push!(J, owner_cell_idx); push!(V, coeff_orthogonal)
```

The signs are inverted. Should be:
- Diagonal: **positive** coefficient
- Off-diagonal: **negative** coefficient

### Line 89 (Dirichlet BC):
```julia
push!(I, owner_cell_idx); push!(J, owner_cell_idx); push!(V, -coeff_bc)
```

Should be **positive** for standard Laplacian.

## Mathematical Explanation

Finite Volume discretization of ∇²φ:
```
∫∫∫_V ∇²φ dV = ∫∫_S ∇φ·n dS
```

For cell P with neighbors N:
```
V_P (∇²φ)_P = Σ_f A_f (∇φ·n)_f
```

Using linear interpolation for gradient:
```
(∇φ·n)_f ≈ (φ_N - φ_P) / d_PN
```

This gives the discretization:
```
(∇²φ)_P = Σ_N [A_f/(V_P d_PN)] (φ_N - φ_P)
```

Which in matrix form is:
```
a_P φ_P - Σ_N a_N φ_N = 0
```

Where:
- `a_N = A_f / d_PN` (positive)
- `a_P = Σ a_N` (positive)

## Impact

This bug affects:
1. All diffusion problems
2. Pressure Poisson equation in SIMPLE
3. Any use of the Laplacian operator

## Fix Required

1. Change signs in matrix assembly
2. Update boundary condition handling
3. Verify with test cases

## Workaround

Until fixed, users must:
- Negate the matrix after assembly
- Adjust RHS accordingly
- Be aware that solving `-∇²φ = f` gives correct results