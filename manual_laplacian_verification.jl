#!/usr/bin/env julia

"""
Manual verification of Laplacian computation step by step
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using Printf

function manual_laplacian_verification()
    println("="^60)
    println("MANUAL LAPLACIAN VERIFICATION")
    println("="^60)
    
    # Test function: u(x,y) = x² + y²
    # Expected: ∇²u = 2 + 2 = 4, so -∇²u = -4 everywhere
    
    # Let's work with a single cell first - Cell 1 at (0.25, 0.25)
    # Cell 1 is connected to:
    # - Face 1: to Cell 3 (north)
    # - Face 3: to Cell 2 (east)  
    # - Face 5: bottom boundary
    # - Face 9: left boundary
    
    println("Cell 1 analysis:")
    cell_center = SVector(0.25, 0.25)
    u_cell = sum(cell_center .^ 2)  # u(0.25, 0.25) = 0.125
    println("  Center: $cell_center")
    println("  u value: $u_cell")
    
    # Manual computation of -∇²u using finite differences
    dx = 0.5
    dy = 0.5
    
    # For cell 1, we need values at neighboring locations
    # North: Cell 3 at (0.25, 0.75), u = 0.625
    # East:  Cell 2 at (0.75, 0.25), u = 0.625  
    # South: Boundary at (0.25, 0.0), u = 0.0625 (from BC)
    # West:  Boundary at (0.0, 0.25), u = 0.0625 (from BC)
    
    u_north = 0.625    # Cell 3
    u_east = 0.625     # Cell 2  
    u_south = 0.0625   # Boundary: 0² + 0.25² = 0.0625
    u_west = 0.0625    # Boundary: 0² + 0.25² = 0.0625
    
    println("  Neighbor values:")
    println("    North (Cell 3): $u_north") 
    println("    East  (Cell 2): $u_east")
    println("    South (boundary): $u_south")
    println("    West  (boundary): $u_west")
    
    # Compute second derivatives using central differences
    # ∂²u/∂x² ≈ (u_east - 2*u_center + u_west) / dx²
    # ∂²u/∂y² ≈ (u_north - 2*u_center + u_south) / dy²
    
    d2u_dx2 = (u_east - 2*u_cell + u_west) / (dx^2)
    d2u_dy2 = (u_north - 2*u_cell + u_south) / (dy^2)
    laplacian_manual = d2u_dx2 + d2u_dy2
    
    println("  Manual finite difference calculation:")
    println("    ∂²u/∂x² = ($u_east - 2*$u_cell + $u_west) / $(dx^2) = $d2u_dx2")
    println("    ∂²u/∂y² = ($u_north - 2*$u_cell + $u_south) / $(dy^2) = $d2u_dy2")
    println("    ∇²u = $d2u_dx2 + $d2u_dy2 = $laplacian_manual")
    println("    -∇²u = $(-laplacian_manual)")
    println("    Expected: -∇²u = -4")
    println("    Error: $(abs(-laplacian_manual - (-4)))")
    
    # Now let's see what our FVM operator actually computes
    println("\n" * "="^60)
    println("FVM OPERATOR ANALYSIS")
    println("="^60)
    
    # Let's manually build what the FVM operator should give us for Cell 1
    # The FVM discretization for -∇²u is:
    # -∇²u ≈ (1/V) * Σ_faces (γ * ∇u·n * A_f)
    # For diffusion: A*u + b where A has coefficients and b has boundary contributions
    
    # For Cell 1, we have:
    # Face 1 (north, to Cell 3): area=0.5, distance=0.5
    # Face 3 (east, to Cell 2):  area=0.5, distance=0.5  
    # Face 5 (south, boundary):  area=0.5, distance=0.25
    # Face 9 (west, boundary):   area=0.5, distance=0.25
    
    println("Cell 1 FVM coefficients:")
    
    # Internal faces contribute to matrix A
    coeff_north = 1.0 * 0.5 / 0.5  # γ * area / distance = 1.0
    coeff_east = 1.0 * 0.5 / 0.5   # γ * area / distance = 1.0
    
    # Boundary faces contribute to both A (diagonal) and b (source)
    coeff_south = 1.0 * 0.5 / 0.25  # γ * area / distance = 2.0
    coeff_west = 1.0 * 0.5 / 0.25   # γ * area / distance = 2.0
    
    println("  Internal face coefficients:")
    println("    North (to Cell 3): $coeff_north")
    println("    East  (to Cell 2): $coeff_east")
    println("  Boundary face coefficients:")
    println("    South: $coeff_south")
    println("    West:  $coeff_west")
    
    # Total diagonal coefficient
    a_diag = coeff_north + coeff_east + coeff_south + coeff_west
    println("  Total diagonal coefficient: $a_diag")
    
    # Off-diagonal coefficients (negative)
    a_off_north = -coeff_north  # -1.0
    a_off_east = -coeff_east    # -1.0
    
    println("  Off-diagonal coefficients:")
    println("    North: $a_off_north")
    println("    East:  $a_off_east")
    
    # Boundary source contributions
    bc_south = coeff_south * u_south  # 2.0 * 0.0625 = 0.125
    bc_west = coeff_west * u_west     # 2.0 * 0.0625 = 0.125
    b_total = bc_south + bc_west
    
    println("  Boundary source contributions:")
    println("    South: $bc_south")
    println("    West:  $bc_west")  
    println("    Total b: $b_total")
    
    # Manual FVM result for Cell 1
    # A[1,1]*u[1] + A[1,2]*u[2] + A[1,3]*u[3] + b[1]
    manual_fvm = a_diag*u_cell + a_off_north*u_north + a_off_east*u_east + b_total
    
    println("  Manual FVM calculation:")
    println("    Result = $a_diag*$u_cell + $a_off_north*$u_north + $a_off_east*$u_east + $b_total")
    println("    Result = $manual_fvm")
    println("    Expected: -4")
    println("    Error: $(abs(manual_fvm - (-4)))")
    
    # Compare with analytical expectation
    println("\n" * "="^60)
    println("COMPARISON WITH ANALYTICAL")
    println("="^60)
    
    println("For u(x,y) = x² + y², the analytical Laplacian is:")
    println("  ∇²u = ∂²(x²)/∂x² + ∂²(y²)/∂y² = 2 + 2 = 4")
    println("  So -∇²u = -4 everywhere")
    println("")
    println("Our finite difference approximation gives: $(-laplacian_manual)")
    println("Our FVM approximation gives: $manual_fvm")  
    println("")
    println("The issue appears to be that finite differences on this coarse mesh")
    println("do not accurately represent the analytical Laplacian for this function.")
    
    return manual_fvm, -laplacian_manual
end

# Run the verification
if abspath(PROGRAM_FILE) == @__FILE__
    manual_laplacian_verification()
end