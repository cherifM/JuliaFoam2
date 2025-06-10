#!/usr/bin/env julia

"""
Manual verification of what the Laplacian should produce
Following DEVELOPMENT_RULES.md - complete transparency
"""

using Printf

function manual_1d_laplacian()
    """Manually compute what the discretized Laplacian should be"""
    
    println("="^60)
    println("MANUAL 1D LAPLACIAN VERIFICATION")
    println("="^60)
    
    # Problem setup: 3 cells, dx = 1/3
    dx = 1/3
    
    # Cell centers
    x1 = 0.5 * dx  # 1/6
    x2 = 1.5 * dx  # 1/2
    x3 = 2.5 * dx  # 5/6
    
    println("Cell centers:")
    println("  Cell 1: x = $x1 = $(x1)")
    println("  Cell 2: x = $x2 = $(x2)")
    println("  Cell 3: x = $x3 = $(x3)")
    
    # Test function: T(x) = x²
    T1 = x1^2
    T2 = x2^2
    T3 = x3^2
    
    println("\nTest function T(x) = x²:")
    println("  T1 = $T1")
    println("  T2 = $T2")
    println("  T3 = $T3")
    
    # Analytical d²T/dx² = 2
    println("\nAnalytical d²T/dx² = 2 everywhere")
    
    # Finite Volume discretization
    println("\n" ^ 40)
    println("FINITE VOLUME DISCRETIZATION")
    println("-" ^ 40)
    
    # For cell 2 (interior cell):
    # ∫∫∫ ∇²T dV = ∫∫ ∇T·n dS
    # 
    # This becomes: V * (∇²T)_P = ∑_f (∇T·n)_f * A_f
    
    println("\nFor Cell 2 (interior):")
    println("  Left face at x = $(1*dx)")
    println("  Right face at x = $(2*dx)")
    
    # Gradient at faces (using central difference)
    # At left face: dT/dx ≈ (T2 - T1) / dx
    grad_left = (T2 - T1) / dx
    println("  Gradient at left face: (T2-T1)/dx = ($T2-$T1)/$dx = $grad_left")
    
    # At right face: dT/dx ≈ (T3 - T2) / dx
    grad_right = (T3 - T2) / dx
    println("  Gradient at right face: (T3-T2)/dx = ($T3-$T2)/$dx = $grad_right")
    
    # Face areas (1 for 1D)
    A_left = 1.0
    A_right = 1.0
    
    # Flux balance
    flux_left = -grad_left * A_left   # Negative because normal points outward
    flux_right = grad_right * A_right  # Positive because normal points outward
    
    println("\n  Flux through left face: -$grad_left * $A_left = $flux_left")
    println("  Flux through right face: $grad_right * $A_right = $flux_right")
    
    # Total flux
    total_flux = flux_left + flux_right
    println("  Total flux: $flux_left + $flux_right = $total_flux")
    
    # Laplacian = total_flux / volume
    V_cell = dx
    laplacian_T2 = total_flux / V_cell
    
    println("\n  (∇²T)_2 = total_flux / volume = $total_flux / $V_cell = $laplacian_T2")
    println("  Expected: 2.0")
    println("  Error: $(abs(laplacian_T2 - 2.0))")
    
    # Matrix form
    println("\n" ^ 40)
    println("MATRIX FORM")
    println("-" ^ 40)
    
    # For interior cell: a_P * T_P = a_W * T_W + a_E * T_E
    # where a_W = a_E = A/dx = 1/dx = 3
    # and a_P = a_W + a_E = 6
    
    a_W = A_left / dx
    a_E = A_right / dx
    a_P = a_W + a_E
    
    println("\nCoefficients for Cell 2:")
    println("  a_W (west) = A/dx = $A_left/$dx = $a_W")
    println("  a_E (east) = A/dx = $A_right/$dx = $a_E")
    println("  a_P (center) = a_W + a_E = $a_W + $a_E = $a_P")
    
    # Matrix equation: a_P * T_P - a_W * T_W - a_E * T_E = 0
    # Rearranged: (∇²T)_P = (a_W * T_W - a_P * T_P + a_E * T_E) / V
    
    matrix_result = (a_W * T1 - a_P * T2 + a_E * T3) / V_cell
    println("\nMatrix form result:")
    println("  (∇²T)_2 = ($a_W*$T1 - $a_P*$T2 + $a_E*$T3) / $V_cell")
    println("         = $matrix_result")
    
    # What the current implementation gives
    println("\n" ^ 40)
    println("CURRENT IMPLEMENTATION")
    println("-" ^ 40)
    
    # From the debug output, the matrix is:
    # [-9   3   0]
    # [ 3  -6   3]
    # [ 0   3  -9]
    
    println("\nCurrent matrix (from debug):")
    println("  Row 2: [3, -6, 3]")
    println("  This gives: 3*T1 - 6*T2 + 3*T3")
    println("            = 3*$T1 - 6*$T2 + 3*$T3")
    println("            = $(3*T1 - 6*T2 + 3*T3)")
    
    println("\nThis is EXACTLY what we expect for the matrix!")
    println("The issue is the SIGN CONVENTION")
    
    # The problem
    println("\n" ^ 40)
    println("THE PROBLEM")
    println("-" ^ 40)
    
    println("1. The matrix is assembled for -∇²φ (negative Laplacian)")
    println("2. Standard finite volume gives: ∇·(∇φ) = ∇²φ")
    println("3. But the code assembles: -∇·(∇φ) = -∇²φ")
    println("\nThis explains why the sign is wrong!")
    
    println("\nFor boundary conditions:")
    println("- Dirichlet BC adds negative contribution to diagonal")
    println("- This doubles down on the wrong sign")
end

# Run verification
if abspath(PROGRAM_FILE) == @__FILE__
    manual_1d_laplacian()
    
    println("\n" * "="^60)
    println("CONCLUSION")
    println("="^60)
    println("The fvm.laplacian function is implementing -∇² instead of ∇²")
    println("\nTO FIX:")
    println("1. Change signs in matrix assembly (lines 131-136)")
    println("2. Change sign of Dirichlet BC contribution (line 89)")
    println("3. Adjust RHS assembly accordingly")
    println("\nThis is a fundamental sign convention error in the implementation.")
end