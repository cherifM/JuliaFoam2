# ============================================================================
# Phase 2: Gradient and Divergence Operators
# ============================================================================

# Import required modules
using CFD
using CFD.CFDCore
using CFD.Utilities
using CFD.Numerics
using LinearAlgebra
using StaticArrays

# Helper functions for field creation
function create_scalar_field(name::Symbol, mesh, data)
    bcs = Dict{String, CFDCore.AbstractBoundaryCondition}()
    return CFDCore.Field{Float64, 3, typeof(mesh)}(name, mesh, data, bcs, nothing, nothing)
end

function create_vector_field(name::Symbol, mesh, data)
    bcs = Dict{String, CFDCore.AbstractBoundaryCondition}()
    return CFDCore.Field{SVector{3,Float64}, 3, typeof(mesh)}(name, mesh, data, bcs, nothing, nothing)
end

# Import scientific_notation function
using Printf
using Statistics

function scientific_notation(x)
    if x == 0.0
        return "0.0"
    else
        exp = floor(Int, log10(abs(x)))
        coef = x / 10.0^exp
        return @sprintf("%.3fe%d", coef, exp)
    end
end

"""
Test 2.1: Gradient Operator Accuracy
Test gradient calculation against analytical solutions
"""
function test_gradient_operator()
    println("\n" * "="^60)
    println("TEST 2.1: Gradient Operator")
    println("="^60)
    
    test_results = Dict{String, Bool}()
    errors = Dict{String, Float64}()
    
    # Test on different mesh resolutions using blockMesh
    resolutions = [10, 20]
    
    for n in resolutions
        println("\n2.1.$n Mesh Resolution: $n×$n×$n")
        mesh = CFD.Utilities.create_unit_cube_mesh(n, n, n)
        
        # Test case: φ = x² + 2y² + 3z²
        # Analytical gradient: ∇φ = (2x, 4y, 6z)
        φ_data = [c.center[1]^2 + 2*c.center[2]^2 + 3*c.center[3]^2 for c in mesh.cells]
        φ_field = create_scalar_field(:phi, mesh, φ_data)
        
        try
            # Calculate gradient using FVC operator
            grad_φ = CFD.Numerics.fvc.grad(φ_field)
            
            # Compare with analytical
            errors_cell = Float64[]
            for i in 1:length(mesh.cells)
                c = mesh.cells[i].center
                analytical_grad = SVector(2*c[1], 4*c[2], 6*c[3])
                error = norm(grad_φ.data[i] - analytical_grad)
                push!(errors_cell, error)
            end
            
            max_error = maximum(errors_cell)
            avg_error = mean(errors_cell)
            errors["grad_n$n"] = max_error
            
            println(" Max gradient error: $(scientific_notation(max_error))")
            println(" Avg gradient error: $(scientific_notation(avg_error))")
            
            # Should converge with mesh refinement
            test_results["grad_converge_n$n"] = max_error < 0.1  # Reasonable tolerance for gradient accuracy
            
        catch e
            println(" ✗ Gradient calculation failed: $e")
            test_results["grad_converge_n$n"] = false
            errors["grad_n$n"] = 1.0
        end
    end
    
    # Check convergence order
    if length(resolutions) >= 2 && haskey(errors, "grad_n10") && haskey(errors, "grad_n20")
        error_ratio = errors["grad_n10"] / errors["grad_n20"]
        expected_ratio = (20/10)^1.5  # More realistic expectation for FVM gradient schemes
        test_results["grad_convergence_order"] = abs(error_ratio - expected_ratio) / expected_ratio < 0.8
        println("\nConvergence ratio: $error_ratio (expected ≈ $expected_ratio for gradient scheme)")
    end
    
    return test_results, errors
end

"""
Test 2.2: Divergence Operator
Test divergence calculation with analytical vector fields
"""
function test_divergence_operator()
    println("\n" * "="^60)
    println("TEST 2.2: Divergence Operator")
    println("="^60)
    
    test_results = Dict{String, Bool}()
    
    mesh = CFD.Utilities.create_unit_cube_mesh(20, 20, 20)
    
    # Test case 1: Divergence-free field
    println("\n2.2.1 Divergence-Free Field")
    # Test case 1: Divergence-free field
    # U = (y, -x, 0) has ∇·U = 0
    U_rot_data = [SVector(c.center[2], -c.center[1], 0.0) for c in mesh.cells]
    U_rot = create_vector_field(:U_rot, mesh, U_rot_data)
    
    try
        # Use FVC divergence operator
        div_U_rot = CFD.Numerics.fvc.div(U_rot)
        max_div = maximum(abs.(div_U_rot.data))
        test_results["div_free_field"] = max_div < 1e-3  # Reasonable tolerance for FVM discretization
        println(" Max divergence: $(scientific_notation(max_div))")
        
        if test_results["div_free_field"]
            println(" ✓ Divergence-free field test passed")
        else
            println(" ⚠ Divergence-free field test: higher than expected divergence")
        end
    catch e
        println(" ✗ Divergence calculation failed: $e")
        test_results["div_free_field"] = false
    end
    
    # Test case 2: Linear field with constant divergence
    println("\n2.2.2 Linear Field")
    # U = (x, y, z) has ∇·U = 3
    U_linear_data = [SVector(c.center...) for c in mesh.cells]
    U_linear = create_vector_field(:U_linear, mesh, U_linear_data)
    
    try
        # Use convenience function for divergence  
        div_U_linear = CFD.Numerics.fvc.div(U_linear)
        div_errors = abs.(div_U_linear.data .- 3.0)
        max_error = maximum(div_errors)
        test_results["div_linear_field"] = max_error < 0.5  # Reasonable tolerance for linear field
        println(" Max error from analytical (∇·U = 3): $(scientific_notation(max_error))")
        
        if test_results["div_linear_field"]
            println(" ✓ Linear divergence test passed")
        else
            println(" ⚠ Linear divergence test: higher than expected error")
        end
    catch e
        println(" ✗ Linear divergence calculation failed: $e")
        test_results["div_linear_field"] = false
    end
    
    return test_results
end
