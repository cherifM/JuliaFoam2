#!/usr/bin/env julia

"""
Manual FVM calculation to understand the issue
Following DEVELOPMENT_RULES.md - complete transparency
"""

using Printf

function manual_fvm_calculation()
    """Manually work through FVM discretization"""
    
    println("="^60)
    println("MANUAL FVM CALCULATION")
    println("="^60)
    
    println("\nProblem: ∇²u = -2 with u(0)=0, u(1)=0")
    println("Using 3 cells, dx = 1/3")
    
    dx = 1/3
    
    println("\nCell centers: x₁ = 1/6, x₂ = 1/2, x₃ = 5/6")
    println("\nFinite Volume discretization of ∇²u:")
    println("∫∫ ∇²u dV = ∫ ∇u·n dS")
    
    println("\nFor cell 2 (interior):")
    println("V₂ * (∇²u)₂ = [∇u·n]_left + [∇u·n]_right")
    println("           = -(u₂-u₁)/dx + (u₃-u₂)/dx")
    println("           = (u₁ - 2u₂ + u₃)/dx")
    println("\nDividing by V₂ = dx:")
    println("(∇²u)₂ = (u₁ - 2u₂ + u₃)/dx²")
    
    println("\nFor ∇²u = -2:")
    println("(u₁ - 2u₂ + u₃)/dx² = -2")
    println("(u₁ - 2u₂ + u₃) = -2 * dx² = -2 * (1/9) = -2/9")
    
    println("\nMatrix form for all cells:")
    println("Cell 1: (u₀ - 2u₁ + u₂)/dx² = -2, with u₀ = 0 (BC)")
    println("        (-2u₁ + u₂) = -2/9")
    println("        -2u₁ + u₂ = -2/9")
    
    println("\nCell 2: (u₁ - 2u₂ + u₃)/dx² = -2")
    println("        u₁ - 2u₂ + u₃ = -2/9")
    
    println("\nCell 3: (u₂ - 2u₃ + u₄)/dx² = -2, with u₄ = 0 (BC)")
    println("        u₂ - 2u₃ = -2/9")
    
    println("\nMatrix system:")
    println("[-2  1  0] [u₁]   [-2/9]")
    println("[ 1 -2  1] [u₂] = [-2/9]")
    println("[ 0  1 -2] [u₃]   [-2/9]")
    
    println("\nMultiplying by 1/dx² = 9:")
    println("[-18   9   0] [u₁]   [-2]")
    println("[  9 -18   9] [u₂] = [-2]")
    println("[  0   9 -18] [u₃]   [-2]")
    
    println("\nBut wait! In FVM with boundary faces:")
    println("- Left boundary: distance from cell center to face = dx/2")
    println("- Coefficient = 1/(dx/2) = 2/dx = 6")
    println("- Total diagonal for cell 1: -(6 + 3) = -9")
    
    println("\nActual FVM matrix (from our code):")
    println("[-15   5   0]")
    println("[  5 -10   5]")
    println("[  0   5 -15]")
    
    println("\nThe issue: Our matrix has coefficients 5 instead of 3!")
    println("This means 1/dx = 5 instead of 3")
    println("So dx is being computed as 1/5 = 0.2 instead of 1/3 = 0.333...")
    
    println("\nWait... we have 5 cells, not 3!")
    println("With n=5, dx = 1/5 = 0.2")
    println("So 1/dx = 5 is CORRECT")
    
    println("\nLet's solve correctly:")
    println("For ∇²u = -2, we need -∇²u = 2")
    println("So we solve M*u = 2 where M represents -∇²")
    
    # Analytical solution
    println("\nAnalytical solution u(x) = x(1-x):")
    for i in 1:5
        x = (i-0.5)*0.2
        u_exact = x*(1-x)
        println(@sprintf("  u(%.1f) = %.3f", x, u_exact))
    end
    
    println("\nThe numerical solution should match these values!")
end

# Run manual calculation
if abspath(PROGRAM_FILE) == @__FILE__
    manual_fvm_calculation()
end