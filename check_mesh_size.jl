# Check actual mesh dimensions
using CFD

mesh = CFD.Utilities.create_unit_cube_mesh(2, 1, 1)

println("Mesh bounding box analysis:")
println("Number of cells: $(length(mesh.cells))")

# Find mesh bounds
min_coords = [Inf, Inf, Inf]
max_coords = [-Inf, -Inf, -Inf]

for cell in mesh.cells
    for i in 1:3
        min_coords[i] = min(min_coords[i], cell.center[i])
        max_coords[i] = max(max_coords[i], cell.center[i])
    end
end

println("Cell centers range:")
println("  X: $(min_coords[1]) to $(max_coords[1])")
println("  Y: $(min_coords[2]) to $(max_coords[2])")  
println("  Z: $(min_coords[3]) to $(max_coords[3])")

# Check if this is really a unit cube or something else
dx = max_coords[1] - min_coords[1] + (max_coords[1] - min_coords[1])/(2-1)  # Add cell width
dy = max_coords[2] - min_coords[2] + (max_coords[2] - min_coords[2])/(1-1)  # Would be 0 for single cell
dz = max_coords[3] - min_coords[3] + (max_coords[3] - min_coords[3])/(1-1)  # Would be 0 for single cell

println("Estimated domain size:")
println("  X: cell width = $(mesh.cells[1].volume / (1.0 * 1.0)) ≈ $((max_coords[1] - min_coords[1]) + 0.5)")
println("  Total domain appears to be: X∈[0, 1], Y∈[0, ?], Z∈[0, ?]")

# Check face coordinates to understand domain
face_coords_x = [f.center[1] for f in mesh.faces]
face_coords_y = [f.center[2] for f in mesh.faces]
face_coords_z = [f.center[3] for f in mesh.faces]

println("Face coordinate ranges:")
println("  X: $(minimum(face_coords_x)) to $(maximum(face_coords_x))")
println("  Y: $(minimum(face_coords_y)) to $(maximum(face_coords_y))")
println("  Z: $(minimum(face_coords_z)) to $(maximum(face_coords_z))")

# So if the domain is [0,1] × [0,1] × [0,1] and we have 2×1×1 cells:
# Each cell should have volume = (1/2) × (1/1) × (1/1) = 0.5
theoretical_volume = (1.0/2) * (1.0/1) * (1.0/1)
actual_volume = mesh.cells[1].volume

println("Theoretical cell volume: $theoretical_volume")
println("Actual cell volume: $actual_volume")
println("Volume ratio: $(actual_volume / theoretical_volume)")

# The gradient of φ=x in a unit cube should be ∇φ = (1, 0, 0)
# With Gauss theorem: ∇φ = (1/V) ∫φ n̂ dS
# For cell 1: ∫φ n̂ dS = 0.5 (from x-faces), so ∇φ = 0.5/V
theoretical_gradient_magnitude = 0.5 / actual_volume
println("Theoretical gradient magnitude: $theoretical_gradient_magnitude")
println("This should equal 1.0 for ∇(x) = (1,0,0)")

if abs(theoretical_gradient_magnitude - 1.0) > 0.1
    println("❌ ISSUE: The mesh or gradient calculation has a scaling problem")
    println("Expected: 1.0, Got: $theoretical_gradient_magnitude")
else
    println("✅ Gradient calculation appears correct")
end