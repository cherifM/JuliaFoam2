# Debug the analytical solution for the test problem

# Problem: d²φ/dx² = -2 with φ(0) = 0, φ(1) = 1
# Let's solve this step by step

println("Analytical Solution Analysis")
println("=" ^ 40)

# For d²φ/dx² = -2
# Integrating once: dφ/dx = -2x + C₁  
# Integrating twice: φ = -x² + C₁x + C₂

# Apply boundary conditions:
# φ(0) = 0 → 0 = 0 + 0 + C₂ → C₂ = 0
# φ(1) = 1 → 1 = -1 + C₁ + 0 → C₁ = 2

# So the analytical solution is: φ = -x² + 2x

println("Analytical solution: φ = -x² + 2x")

# Check boundary conditions:
phi_at_0 = -0^2 + 2*0
phi_at_1 = -1^2 + 2*1
println("φ(0) = $phi_at_0 (should be 0)")
println("φ(1) = $phi_at_1 (should be 1)")

# Check that d²φ/dx² = -2:
# dφ/dx = -2x + 2
# d²φ/dx² = -2 ✓

println("d²φ/dx² = -2 ✓")

# Values at cell centers for n_cells = 4 (dx = 0.25):
# Cell centers at x = 0.125, 0.375, 0.625, 0.875
n_cells = 4
dx = 1.0 / n_cells

analytical_values = []
for i in 1:n_cells
    x = (i - 0.5) * dx
    phi_x = -x^2 + 2*x
    push!(analytical_values, phi_x)
    println("Cell $i: x = $x, φ = $phi_x")
end

println("\nCorrect analytical values: $analytical_values")
println("Previous wrong values: [0.015625, 0.140625, 0.390625, 0.765625]")

# The previous analytical calculation was φ = x², which is wrong!
# It should be φ = -x² + 2x