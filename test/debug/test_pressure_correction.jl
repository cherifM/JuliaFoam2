"""
Test the pressure correction equation in SIMPLE solver.
Verify that the pressure Poisson equation handles singularity correctly.
"""

using Pkg
Pkg.activate(".")

include("../../src/CFD.jl")
using .CFD

using LinearAlgebra
using Printf
using StaticArrays

println("🧪 TESTING PRESSURE CORRECTION EQUATION")
println("="^50)

# Create test case
nx, ny, nz = 4, 4, 1
mesh = CFD.Utilities.create_unit_cube_mesh(nx, ny, nz)
num_cells = length(mesh.cells)
num_faces = length(mesh.faces)

println("Mesh: $(num_cells) cells, $(num_faces) faces")

# Physical properties
rho = 1.0
nu = 0.01
mu = rho * nu

# Create test fields
U_data = [SVector{3,Float64}(0.1, 0.0, 0.0) for _ in 1:num_cells]
p_data = zeros(num_cells)

# Simple boundary conditions
wall_bc = CFD.CFDCore.DirichletBC((x, y, z, t) -> SVector{3,Float64}(0.0, 0.0, 0.0))
velocity_bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
    "inlet" => wall_bc,
    "outlet" => wall_bc,
    "walls" => wall_bc
)

U_field = CFD.CFDCore.VectorField(:U, mesh, U_data, velocity_bcs)
p_field = CFD.CFDCore.ScalarField(:p, mesh, p_data, Dict{String, CFD.CFDCore.AbstractBoundaryCondition}())

# Mock momentum diagonal coefficients (uniform for simplicity)
A_U_diag = fill(5.0, num_cells)

println("\n🔧 Testing pressure correction equation assembly:")
println("-"^50)

# Calculate diffusivity field (1/A_U_diag)
gamma_p_prime_cell = 1.0 ./ A_U_diag
println("Pressure diffusivity range: [$(minimum(gamma_p_prime_cell)), $(maximum(gamma_p_prime_cell))]")

# Create pressure correction field with homogeneous Neumann BCs
p_prime_data = zeros(Float64, num_cells)
p_prime_bc = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}()
for patch_name in keys(velocity_bcs)
    p_prime_bc[patch_name] = CFD.CFDCore.NeumannBC((x,y,z,t) -> 0.0)
end
p_prime_field = CFD.CFDCore.ScalarField(:p_prime, mesh, p_prime_data, p_prime_bc)

# Create diffusivity field
gamma_p_field = CFD.CFDCore.ScalarField(:gamma_p, mesh, gamma_p_prime_cell, 
                                       Dict{String, CFD.CFDCore.AbstractBoundaryCondition}())

println("\nAssembling pressure correction matrix...")
try
    A_p_prime, b_p_prime = CFD.Numerics.fvm.laplacian(gamma_p_field, p_prime_field)
    
    println("  Matrix size: $(size(A_p_prime))")
    println("  Matrix condition number: $(cond(Matrix(A_p_prime)))")
    
    # Create mock RHS (divergence of predicted velocity)
    # For test: assume non-zero divergence that needs correction
    mock_divergence = [sin(π * mesh.cells[i].center[1]) * cos(π * mesh.cells[i].center[2]) for i in 1:num_cells]
    
    for i in 1:num_cells
        b_p_prime[i] = -mock_divergence[i] * mesh.cells[i].volume
    end
    
    println("  RHS range: [$(minimum(b_p_prime)), $(maximum(b_p_prime))]")
    
    # Test singularity handling
    println("\nTesting matrix singularity handling...")
    
    try
        # Try a test solve - if it fails, matrix is singular
        test_result = A_p_prime \ zeros(size(A_p_prime, 1))
        println("  Matrix appears non-singular")
    catch e
        if isa(e, LinearAlgebra.SingularException) || isa(e, LinearAlgebra.LAPACKException)
            println("  Matrix is singular - applying reference pressure fix")
            
            # Apply fix
            A_p_prime[1, :] .= 0.0
            A_p_prime[1, 1] = 1.0
            b_p_prime[1] = 0.0
            
            println("  Reference pressure fixed at cell 1")
        else
            rethrow(e)
        end
    end
    
    # Solve the corrected system
    println("\nSolving pressure correction equation...")
    p_prime_solution = A_p_prime \ b_p_prime
    
    println("  Solution range: [$(minimum(p_prime_solution)), $(maximum(p_prime_solution))]")
    println("  Solution mean: $(sum(p_prime_solution)/length(p_prime_solution))")
    
    # Check residual
    residual = A_p_prime * p_prime_solution - b_p_prime
    max_residual = maximum(abs.(residual))
    println("  Max residual: $(max_residual)")
    
    if max_residual < 1e-10
        println("  ✅ Pressure correction equation solved correctly!")
    else
        println("  ⚠️  Large residual - check implementation")
    end
    
    # Test velocity correction
    println("\n🔧 Testing velocity correction:")
    println("-"^30)
    
    # Calculate pressure correction gradient
    grad_p_prime = CFD.Numerics.fvc.grad(p_prime_field)
    println("  Pressure gradient range: [$(minimum(norm.(grad_p_prime.data))), $(maximum(norm.(grad_p_prime.data)))]")
    
    # Apply velocity correction: U_new = U* - (1/a_p) * ∇p'
    U_corrected = copy(U_field.data)
    for i in 1:num_cells
        U_correction = -gamma_p_prime_cell[i] * grad_p_prime.data[i]
        U_corrected[i] += U_correction
    end
    
    correction_magnitude = [norm(U_corrected[i] - U_field.data[i]) for i in 1:num_cells]
    println("  Velocity correction magnitude: [$(minimum(correction_magnitude)), $(maximum(correction_magnitude))]")
    
    if maximum(correction_magnitude) < 1.0  # Reasonable correction
        println("  ✅ Velocity correction is reasonable")
    else
        println("  ⚠️  Large velocity correction - check implementation")
    end
    
catch e
    @error "Pressure correction test failed: $e"
    println("Stacktrace:")
    for (i, frame) in enumerate(stacktrace(catch_backtrace()))
        println("  $i: $frame")
        if i > 10 break end
    end
end

println("\n" * "="^50)
println("PRESSURE CORRECTION TEST COMPLETE")