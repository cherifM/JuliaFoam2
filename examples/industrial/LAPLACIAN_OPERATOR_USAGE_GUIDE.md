# CFD.jl Laplacian Operator Usage Guide

## Summary
The `fvm.laplacian` function implements the finite volume discretization of `-∇·(γ∇φ)` (negative Laplacian), following standard CFD conventions used in PyFVTool and OpenFOAM.

## Key Points

1. **Sign Convention**: The matrix `A` from `fvm.laplacian` represents `-∇²φ`, not `+∇²φ`
2. **Matrix Structure**: 
   - Diagonal entries: negative
   - Off-diagonal entries: positive
3. **Includes Volume Normalization**: The matrix coefficients already include cell volume normalization

## Correct Usage Examples

### Example 1: Solve Poisson Equation ∇²u = f

```julia
# Problem: ∇²u = f with Dirichlet BCs
# Since fvm.laplacian returns matrix for -∇², we solve: A*u = -f

# Get Laplacian matrix
M = fvm.laplacian(1.0, u_field)

# Solve
u_solution = M.A \ (-f + M.b)  # Note the negative sign on f!
```

### Example 2: Solve Laplace Equation ∇²T = 0

```julia
# Problem: ∇²T = 0 with mixed BCs
# This becomes: -∇²T = 0, so A*T = 0

# Get Laplacian matrix (BCs are in M.b)
M = fvm.laplacian(1.0, T_field)

# Solve
T_solution = M.A \ M.b
```

### Example 3: Transient Diffusion ∂u/∂t = α∇²u

```julia
# Following PyFVTool convention
# Rearranged: ∂u/∂t - α∇²u = 0

# Time derivative
Mt = I/dt
RHSt = u_old/dt

# Diffusion term (represents -α∇²)
Mdiff = fvm.laplacian(α, u_field)

# Combined system: (I/dt + Mdiff)*u_new = RHSt + Mdiff.b
u_new = (Mt + Mdiff.A) \ (RHSt + Mdiff.b)
```

## Common Mistakes to Avoid

1. **Wrong Sign**: Don't treat the matrix as positive Laplacian
2. **Double Negation**: Don't negate the matrix thinking it's wrong
3. **Volume Scaling**: Don't multiply by cell volumes - it's already included

## Verification
The implementation has been validated against:
- Wikipedia discrete Laplace operator formulation
- PyFVTool diffusion term implementation  
- OpenFOAM fvm::laplacian operator

## Note on Coefficients
For a uniform 1D grid with spacing h:
- Interior cell matrix entries scale as 1/h (not 1/h²)
- This is because FVM integrates over cell volumes
- The discrete Laplacian emerges naturally from the flux balance