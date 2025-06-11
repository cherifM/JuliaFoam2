#!/usr/bin/env julia
# Mathematical Validation Tests - Verify operators against analytical solutions

push!(LOAD_PATH, joinpath(@__DIR__, "..", "..", "src"))
using CFD
using Test
using LinearAlgebra
using StaticArrays
using Printf
using CFD.CFDCore: ScalarField, VectorField, DirichletBC, NeumannBC
import CFD.Numerics.fvc
import CFD.Numerics.fvm

println("🧮 Mathematical Validation Tests")
println("=" ^ 60)

"""
Test 1: 1D Laplacian with Quadratic Function
Test function: φ(x) = x²
Analytical: ∇²φ = d²φ/dx² = 2 (constant)
"""
@testset "1D Laplacian - Quadratic Function" begin
    println("\n📐 Test 1: 1D Laplacian with Quadratic Function")
    println("Function: φ(x) = x², Expected: ∇²φ = 2")
    
    # Create 1D-like mesh (thin in y and z directions)
    mesh = CFD.Utilities.create_unit_cube_mesh(20, 1, 1)
    
    # Create field φ = x²
    phi_data = [cell.center[1]^2 for cell in mesh.cells]
    
    # Boundary conditions (not critical for this test)
    bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}()
    phi_field = ScalarField(:phi, mesh, phi_data, bcs, nothing, nothing)
    
    # Test FVC Laplacian
    lap_phi = fvc.laplacian(1.0, phi_field)
    
    # Check interior cells (avoid boundary effects)
    interior_cells = 3:(length(mesh.cells)-2)
    if !isempty(interior_cells)
        interior_values = lap_phi.data[interior_cells]
        mean_laplacian = mean(interior_values)
        max_error = maximum(abs.(interior_values .- 2.0))
        
        @printf("  Mean Laplacian: %.4f (expected: 2.0)\n", mean_laplacian)
        @printf("  Max error: %.4f\n", max_error)
        
        @test abs(mean_laplacian - 2.0) < 0.5  # Should be close to 2
        @test max_error < 1.0  # Reasonable discretization error
        
        if abs(mean_laplacian - 2.0) < 0.1
            println("  ✅ Excellent accuracy!")
        elseif abs(mean_laplacian - 2.0) < 0.5
            println("  ✅ Good accuracy")
        else
            println("  ⚠️  Moderate accuracy")
        end
    end
end

"""
Test 2: 2D Gradient with Linear Function
Test function: φ(x,y) = 2x + 3y
Analytical: ∇φ = (2, 3, 0)
"""
@testset "2D Gradient - Linear Function" begin
    println("\n📈 Test 2: 2D Gradient with Linear Function")
    println("Function: φ(x,y) = 2x + 3y, Expected: ∇φ = (2, 3, 0)")
    
    # Create 2D mesh (thin in z direction)
    mesh = CFD.Utilities.create_unit_cube_mesh(10, 10, 1)
    
    # Create field φ = 2x + 3y
    phi_data = [2*cell.center[1] + 3*cell.center[2] for cell in mesh.cells]
    
    bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}()
    phi_field = ScalarField(:phi, mesh, phi_data, bcs, nothing, nothing)
    
    # Test FVC gradient
    grad_phi = fvc.grad(phi_field)
    
    # Check interior cells
    interior_indices = []
    for (i, cell) in enumerate(mesh.cells)
        x, y = cell.center[1], cell.center[2]
        # Avoid cells too close to boundaries
        if 0.1 < x < 0.9 && 0.1 < y < 0.9
            push!(interior_indices, i)
        end
    end
    
    if !isempty(interior_indices)
        # Calculate errors
        errors = []
        for i in interior_indices
            analytical = SVector(2.0, 3.0, 0.0)
            numerical = grad_phi.data[i]
            error = norm(numerical - analytical)
            push!(errors, error)
        end
        
        mean_error = mean(errors)
        max_error = maximum(errors)
        
        @printf("  Mean gradient error: %.4f\n", mean_error)
        @printf("  Max gradient error: %.4f\n", max_error)
        
        @test mean_error < 0.5  # Should be quite accurate for linear function
        @test max_error < 1.0
        
        if mean_error < 0.1
            println("  ✅ Excellent gradient accuracy!")
        elseif mean_error < 0.5
            println("  ✅ Good gradient accuracy")
        else
            println("  ⚠️  Moderate gradient accuracy")
        end
    end
end

"""
Test 3: 2D Divergence with Known Field
Test function: U = (x, y, 0)
Analytical: ∇·U = ∂x/∂x + ∂y/∂y = 1 + 1 = 2
"""
@testset "2D Divergence - Linear Vector Field" begin
    println("\n📉 Test 3: 2D Divergence with Linear Vector Field")
    println("Field: U = (x, y, 0), Expected: ∇·U = 2")
    
    # Create 2D mesh
    mesh = CFD.Utilities.create_unit_cube_mesh(10, 10, 1)
    
    # Create vector field U = (x, y, 0)
    U_data = [SVector(cell.center[1], cell.center[2], 0.0) for cell in mesh.cells]
    
    bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}()
    U_field = VectorField(:U, mesh, U_data, bcs, nothing, nothing)
    
    # Test FVC divergence
    div_U = fvc.div(U_field)
    
    # Check interior cells
    interior_indices = []
    for (i, cell) in enumerate(mesh.cells)
        x, y = cell.center[1], cell.center[2]
        if 0.1 < x < 0.9 && 0.1 < y < 0.9
            push!(interior_indices, i)
        end
    end
    
    if !isempty(interior_indices)
        interior_values = div_U.data[interior_indices]
        mean_divergence = mean(interior_values)
        max_error = maximum(abs.(interior_values .- 2.0))
        
        @printf("  Mean divergence: %.4f (expected: 2.0)\n", mean_divergence)
        @printf("  Max error: %.4f\n", max_error)
        
        @test abs(mean_divergence - 2.0) < 0.5
        @test max_error < 1.0
        
        if abs(mean_divergence - 2.0) < 0.1
            println("  ✅ Excellent divergence accuracy!")
        elseif abs(mean_divergence - 2.0) < 0.5
            println("  ✅ Good divergence accuracy")
        else
            println("  ⚠️  Moderate divergence accuracy")
        end
    end
end

"""
Test 4: Divergence-Free Field Test
Test function: U = (y, -x, 0) (rotational field)
Analytical: ∇·U = ∂y/∂x + ∂(-x)/∂y = 0 + 0 = 0
"""
@testset "Divergence-Free Field Test" begin
    println("\n🌀 Test 4: Divergence-Free Field Test")
    println("Field: U = (y, -x, 0), Expected: ∇·U = 0")
    
    mesh = CFD.Utilities.create_unit_cube_mesh(10, 10, 1)
    
    # Create rotational vector field U = (y, -x, 0)
    U_data = [SVector(cell.center[2], -cell.center[1], 0.0) for cell in mesh.cells]
    
    bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}()
    U_field = VectorField(:U, mesh, U_data, bcs, nothing, nothing)
    
    # Test FVC divergence
    div_U = fvc.div(U_field)
    
    max_divergence = maximum(abs.(div_U.data))
    mean_abs_divergence = mean(abs.(div_U.data))
    
    @printf("  Max |∇·U|: %.6f (should be ~0)\n", max_divergence)
    @printf("  Mean |∇·U|: %.6f\n", mean_abs_divergence)
    
    @test max_divergence < 0.1  # Should be numerically zero
    
    if max_divergence < 1e-6
        println("  ✅ Excellent! Divergence-free field correctly computed")
    elseif max_divergence < 1e-3
        println("  ✅ Good! Low divergence for rotational field")
    elseif max_divergence < 0.1
        println("  ✅ Acceptable divergence for discrete field")
    else
        println("  ⚠️  High divergence - may need improvement")
    end
end

"""
Test 5: FVM vs FVC Consistency
Compare FVM and FVC Laplacian operators
"""
@testset "FVM vs FVC Consistency" begin
    println("\n⚖️  Test 5: FVM vs FVC Laplacian Consistency")
    
    mesh = CFD.Utilities.create_unit_cube_mesh(8, 8, 1)
    
    # Test function: φ(x,y) = sin(πx)sin(πy)
    phi_data = [sin(π*cell.center[1]) * sin(π*cell.center[2]) for cell in mesh.cells]
    
    # Use Dirichlet BC with analytical values
    bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
        "left" => DirichletBC((x,y,z,t) -> sin(π*0) * sin(π*y)),
        "right" => DirichletBC((x,y,z,t) -> sin(π*1) * sin(π*y)),
        "bottom" => DirichletBC((x,y,z,t) -> sin(π*x) * sin(π*0)),
        "top" => DirichletBC((x,y,z,t) -> sin(π*x) * sin(π*1))
    )
    
    phi_field = ScalarField(:phi, mesh, phi_data, bcs, nothing, nothing)
    
    # FVC Laplacian
    fvc_result = fvc.laplacian(1.0, phi_field)
    
    # FVM Laplacian
    fvm_matrix = fvm.laplacian(1.0, phi_field)
    fvm_result_raw = -(fvm_matrix.A * phi_field.data + fvm_matrix.b)
    
    # Analytical Laplacian: ∇²φ = -2π²sin(πx)sin(πy)
    analytical = [-2*π^2 * sin(π*cell.center[1]) * sin(π*cell.center[2]) for cell in mesh.cells]
    
    # Compare errors
    fvc_error = norm(fvc_result.data - analytical) / norm(analytical)
    fvm_error = norm(fvm_result_raw - analytical) / norm(analytical)
    consistency_error = norm(fvc_result.data - fvm_result_raw) / norm(analytical)
    
    @printf("  FVC Laplacian error: %.4f\n", fvc_error)
    @printf("  FVM Laplacian error: %.4f\n", fvm_error)
    @printf("  FVC-FVM consistency error: %.4f\n", consistency_error)
    
    @test fvc_error < 1.0
    @test fvm_error < 1.0
    @test consistency_error < 0.5  # Should be reasonably consistent
    
    if consistency_error < 0.1
        println("  ✅ Excellent FVC-FVM consistency!")
    elseif consistency_error < 0.5
        println("  ✅ Good FVC-FVM consistency")
    else
        println("  ⚠️  Moderate FVC-FVM consistency")
    end
end

println("\n✅ Mathematical validation tests completed!")
println("These tests verify that the finite volume operators")
println("produce mathematically correct results for known analytical solutions.")
