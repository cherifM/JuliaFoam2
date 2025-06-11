# Analyze the finite volume discretization step by step

println("Finite Volume Discretization Analysis")
println("=" ^ 50)

# Problem: ∇²φ = -2 with φ(0) = 0, φ(1) = 1
# FV discretization: ∫_V ∇²φ dV = ∫_V (-2) dV
# Using divergence theorem: ∫_∂V ∇φ·n dA = -2 * V

# For our 1D case with 4 cells:
# Cell 1: center at x=0.125, volume=0.25, faces at x=0 (boundary) and x=0.25 (internal)
# Cell 2: center at x=0.375, volume=0.25, faces at x=0.25 and x=0.5 (both internal)  
# Cell 3: center at x=0.625, volume=0.25, faces at x=0.5 and x=0.75 (both internal)
# Cell 4: center at x=0.875, volume=0.25, faces at x=0.75 (internal) and x=1.0 (boundary)

dx = 0.25
gamma = 1.0
area = 1.0

println("Mesh parameters:")
println("  dx = $dx")
println("  cell volume = $dx")  
println("  face area = $area")
println("  gamma = $gamma")

# For internal faces: flux = gamma * area * (φ_neighbor - φ_owner) / distance
# Distance between cell centers = dx = 0.25
# So: flux = 1 * 1 * (φ_neighbor - φ_owner) / 0.25 = 4 * (φ_neighbor - φ_owner)

println("\nInternal face flux calculation:")
println("  flux = gamma * area * (φ_N - φ_P) / dx")
println("  flux = $gamma * $area * (φ_N - φ_P) / $dx")
println("  flux = 4 * (φ_N - φ_P)")

# Cell 1 equation: flux_right - flux_left = -2 * V
# flux_right = 4 * (φ[2] - φ[1]) (internal face to cell 2)
# flux_left = ? (boundary face)
# For Dirichlet BC φ(0) = 0:
#   flux_left = gamma * area * (φ_boundary - φ[1]) / (0.125 - 0)
#   flux_left = 1 * 1 * (0 - φ[1]) / 0.125 = -8 * φ[1]

println("\nCell 1 equation:")
println("  flux_right - flux_left = -2 * 0.25")
println("  4 * (φ[2] - φ[1]) - (-8 * φ[1]) = -0.5")
println("  4 * φ[2] - 4 * φ[1] + 8 * φ[1] = -0.5")  
println("  4 * φ[1] + 4 * φ[2] = -0.5")
println("  Matrix row 1: [4, 4, 0, 0] * φ = -0.5")

# But this doesn't match our matrix! Our matrix has [12, -4, 0, 0]
# The issue is that I'm thinking about fluxes wrong.

println("\nLet me reconsider the finite volume discretization...")
println("For the divergence theorem: ∫_∂V ∇φ·n dA = ∫_V ∇²φ dV")
println("So: Σ_faces (∇φ·n * A_f) = ∇²φ * V")

# The gradient normal to the face is approximated as:
# ∇φ·n ≈ (φ_neighbor - φ_owner) / distance_centers

# For cell 1:
# Face at x=0 (boundary): ∇φ·n ≈ (φ_boundary - φ[1]) / (0.125 - 0) = (0 - φ[1]) / 0.125
# Face at x=0.25 (internal): ∇φ·n ≈ (φ[2] - φ[1]) / (0.375 - 0.125) = (φ[2] - φ[1]) / 0.25

# The sign depends on the face normal direction!
# If face normal points outward from the cell:
# For cell 1:
#   Left face (x=0): normal points left (negative), so ∇φ·n = -(φ[1] - 0) / 0.125 = -φ[1] / 0.125
#   Right face (x=0.25): normal points right (positive), so ∇φ·n = +(φ[2] - φ[1]) / 0.25

println("\nWith proper face normals:")
println("Cell 1:")
println("  Left face: ∇φ·n = -(φ[1] - 0) / 0.125 = -8*φ[1]")
println("  Right face: ∇φ·n = +(φ[2] - φ[1]) / 0.25 = 4*(φ[2] - φ[1])")
println("  Sum: -8*φ[1] + 4*(φ[2] - φ[1]) = -8*φ[1] + 4*φ[2] - 4*φ[1] = -12*φ[1] + 4*φ[2]")
println("  Equation: -12*φ[1] + 4*φ[2] = -2 * 0.25 = -0.5")
println("  Matrix form: [-12, 4, 0, 0] * φ = -0.5")

# But we want positive diagonal! So if we rearrange:
# 12*φ[1] - 4*φ[2] = 0.5
# Matrix: [12, -4, 0, 0] * φ = 0.5

println("\nRearranged for positive diagonal:")
println("  12*φ[1] - 4*φ[2] = 0.5")
println("  Matrix: [12, -4, 0, 0] * φ = 0.5")

# This matches our matrix row 1: [12, -4, 0, 0]!
# But our RHS has 0, not 0.5. Let me check where the 0.5 went...

println("\nThe issue might be in how I'm setting up the RHS...")
println("Our current matrix equation represents: A*φ = rhs")
println("Where A*φ should equal: ∇²φ * V = -2 * 0.25 = -0.5")
println("But with positive diagonal convention, we get: -A*φ = -0.5, so A*φ = 0.5")

println("\nSo the correct RHS should be [0.5, 0.5, 0.5, 0.5] PLUS boundary contributions")
println("This is the opposite sign from what we're using!")

correct_rhs_no_bc = [0.5, 0.5, 0.5, 0.5]
println("Correct RHS (no boundary): $correct_rhs_no_bc")
println("Current RHS (no boundary): [-0.5, -0.5, -0.5, -0.5]")
println("We have the wrong sign!")