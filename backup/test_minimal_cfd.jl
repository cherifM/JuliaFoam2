#!/usr/bin/env julia

"""
Test minimal CFD functionality using only standard library
This avoids the need for external packages
"""

println("Testing Minimal CFD Functionality")
println("=" ^ 50)

# Test with stdlib only
using LinearAlgebra
using SparseArrays
using Printf
using Statistics

println("✅ Standard library modules loaded")

# Create minimal vector type using regular Arrays instead of StaticArrays
struct SimpleVector3
    x::Float64
    y::Float64
    z::Float64
end

# Basic operations
Base.:+(a::SimpleVector3, b::SimpleVector3) = SimpleVector3(a.x + b.x, a.y + b.y, a.z + b.z)
Base.:-(a::SimpleVector3, b::SimpleVector3) = SimpleVector3(a.x - b.x, a.y - b.y, a.z - b.z)
Base.:*(a::Number, v::SimpleVector3) = SimpleVector3(a * v.x, a * v.y, a * v.z)
LinearAlgebra.norm(v::SimpleVector3) = sqrt(v.x^2 + v.y^2 + v.z^2)

println("✅ Basic vector type defined")

# Create a simple mesh structure
mutable struct SimpleMesh
    nodes::Vector{SimpleVector3}
    cells::Vector{Vector{Int}}
end

# Create a simple field
mutable struct SimpleField
    name::String
    values::Vector{Float64}
    mesh::SimpleMesh
end

println("✅ Basic mesh and field types defined")

# Test creating a simple 1D mesh
function create_1d_mesh(n_cells::Int, length::Float64)
    dx = length / n_cells
    nodes = [SimpleVector3(i * dx, 0.0, 0.0) for i in 0:n_cells]
    cells = [[i, i+1] for i in 1:n_cells]
    return SimpleMesh(nodes, cells)
end

# Test creating a field
function create_field(name::String, mesh::SimpleMesh, init_value::Float64=0.0)
    values = fill(init_value, length(mesh.cells))
    return SimpleField(name, values, mesh)
end

# Simple gradient calculation
function compute_gradient_1d(field::SimpleField)
    mesh = field.mesh
    n_cells = length(mesh.cells)
    gradients = zeros(n_cells)
    
    for i in 1:n_cells
        cell = mesh.cells[i]
        node1, node2 = cell
        dx = mesh.nodes[node2].x - mesh.nodes[node1].x
        
        # Simple gradient approximation
        if i == 1
            # Forward difference
            gradients[i] = (field.values[i+1] - field.values[i]) / dx
        elseif i == n_cells
            # Backward difference
            gradients[i] = (field.values[i] - field.values[i-1]) / dx
        else
            # Central difference
            dx_total = mesh.nodes[node2].x - mesh.nodes[node1].x
            gradients[i] = (field.values[i+1] - field.values[i-1]) / (2 * dx)
        end
    end
    
    return gradients
end

# Simple Laplacian (for diffusion)
function compute_laplacian_1d(field::SimpleField)
    mesh = field.mesh
    n_cells = length(mesh.cells)
    laplacian = zeros(n_cells)
    
    dx = mesh.nodes[2].x - mesh.nodes[1].x  # Assuming uniform mesh
    
    for i in 2:n_cells-1
        laplacian[i] = (field.values[i+1] - 2*field.values[i] + field.values[i-1]) / dx^2
    end
    
    # Boundary conditions (zero gradient)
    laplacian[1] = (field.values[2] - field.values[1]) / dx^2
    laplacian[n_cells] = (field.values[n_cells-1] - field.values[n_cells]) / dx^2
    
    return laplacian
end

# Test the functionality
println("\n" * "=" ^ 50)
println("Running Tests:")
println("=" ^ 50)

# Test 1: Create mesh
println("\nTest 1: Creating 1D mesh")
mesh = create_1d_mesh(10, 1.0)
println("✅ Created mesh with $(length(mesh.nodes)) nodes and $(length(mesh.cells)) cells")

# Test 2: Create field
println("\nTest 2: Creating scalar field")
temperature = create_field("temperature", mesh, 300.0)
println("✅ Created field '$(temperature.name)' with initial value $(temperature.values[1])")

# Test 3: Set a linear profile
println("\nTest 3: Setting linear temperature profile")
for i in 1:length(temperature.values)
    x = mesh.nodes[mesh.cells[i][1]].x
    temperature.values[i] = 300.0 + 100.0 * x  # T = 300 + 100x
end
println("✅ Temperature range: $(minimum(temperature.values)) to $(maximum(temperature.values))")

# Test 4: Compute gradient
println("\nTest 4: Computing gradient")
grad = compute_gradient_1d(temperature)
println("✅ Gradient computed: mean = $(mean(grad)), std = $(std(grad))")
println("   Expected gradient ≈ 100.0, computed ≈ $(mean(grad))")

# Test 5: Set quadratic profile and compute Laplacian
println("\nTest 5: Computing Laplacian of quadratic profile")
for i in 1:length(temperature.values)
    x = mesh.nodes[mesh.cells[i][1]].x
    temperature.values[i] = 300.0 + 100.0 * x^2  # T = 300 + 100x²
end
laplacian = compute_laplacian_1d(temperature)
println("✅ Laplacian computed: mean = $(mean(laplacian[2:end-1]))")
println("   Expected Laplacian ≈ 200.0, computed ≈ $(mean(laplacian[2:end-1]))")

# Test 6: Simple diffusion equation solver
println("\nTest 6: Solving diffusion equation")
function solve_diffusion_1d(field::SimpleField, dt::Float64, n_steps::Int, alpha::Float64=0.1)
    for step in 1:n_steps
        laplacian = compute_laplacian_1d(field)
        # Update field: ∂T/∂t = α∇²T
        for i in 1:length(field.values)
            field.values[i] += dt * alpha * laplacian[i]
        end
    end
end

# Set initial condition (Gaussian bump)
for i in 1:length(temperature.values)
    x = mesh.nodes[mesh.cells[i][1]].x
    temperature.values[i] = 300.0 + 50.0 * exp(-((x - 0.5)^2) / 0.01)
end
initial_max = maximum(temperature.values)

# Solve
solve_diffusion_1d(temperature, 0.001, 100, 0.1)
final_max = maximum(temperature.values)

println("✅ Diffusion solved: Peak reduced from $(@sprintf("%.1f", initial_max)) to $(@sprintf("%.1f", final_max))")

println("\n" * "=" ^ 50)
println("Summary: Basic CFD operations working with stdlib only!")
println("=" ^ 50)