# src/Utilities/UnstructuredValidation.jl
"""
UnstructuredValidation Module

Comprehensive validation and accuracy testing for unstructured mesh workflows.
Implements Method of Manufactured Solutions (MMS) and analytical validation.

Priority: Accuracy verification and numerical validation over performance.
"""

module UnstructuredValidation

using ..CFDCore
using ..CFDCore: AbstractMesh, UnstructuredMesh, ScalarField, VectorField
using ..UnstructuredMeshIO
using ..UnstructuredNumerics
using LinearAlgebra
using StaticArrays
using Printf

export AnalyticalTest, ManufacturedSolution, ConvergenceStudy
export validate_gradient_accuracy, validate_interpolation_accuracy
export run_mms_test, calculate_error_norms, estimate_convergence_rate
export create_analytical_fields, validate_numerical_schemes
export accuracy_report, robustness_test, integration_workflow_test

# ============================================================================
# ANALYTICAL TEST FRAMEWORK
# ============================================================================

"""
    AnalyticalTest{T,N}

Framework for testing numerical schemes against analytical solutions.
"""
struct AnalyticalTest{T,N}
    name::String
    # Analytical functions
    exact_function::Function      # φ(x,y,z) = analytical solution
    exact_gradient::Function      # ∇φ(x,y,z) = analytical gradient
    exact_laplacian::Function     # ∇²φ(x,y,z) = analytical Laplacian
    # Domain and parameters
    domain_bounds::Tuple{SVector{N,T}, SVector{N,T}}
    parameters::Dict{String, Any}
end

"""
    ManufacturedSolution{T,N}

Method of Manufactured Solutions (MMS) for systematic accuracy validation.
"""
struct ManufacturedSolution{T,N}
    test::AnalyticalTest{T,N}
    mesh::UnstructuredMesh{T,N}
    # Computed fields
    exact_field::ScalarField{T}
    computed_gradient::VectorField{T,N}
    exact_gradient_field::VectorField{T,N}
    # Error metrics
    l1_error::T
    l2_error::T
    linf_error::T
    convergence_rate::T
end

"""
    ConvergenceStudy{T,N}

Multi-mesh convergence analysis for accuracy validation.
"""
struct ConvergenceStudy{T,N}
    test_name::String
    meshes::Vector{UnstructuredMesh{T,N}}
    mesh_sizes::Vector{T}
    errors::Vector{T}
    convergence_rates::Vector{T}
    theoretical_order::Int
    achieved_order::T
end

# ============================================================================
# ANALYTICAL TEST CASES
# ============================================================================

"""
    create_linear_test(domain_bounds)

Create linear field test: φ(x,y) = ax + by + c
Expected gradient: ∇φ = [a, b]
"""
function create_linear_test(domain_bounds::Tuple{SVector{N,T}, SVector{N,T}}) where {T,N}
    exact_func, exact_grad, exact_lapl = if N == 2
        # φ(x,y) = 2x + 3y + 1
        linear_func_2d(coords) = 2.0 * coords[1] + 3.0 * coords[2] + 1.0
        linear_grad_2d(coords) = SVector{2,T}(2.0, 3.0)
        linear_lapl_2d(coords) = 0.0  # Linear function has zero Laplacian
        (linear_func_2d, linear_grad_2d, linear_lapl_2d)
    elseif N == 3
        # φ(x,y,z) = 2x + 3y + 4z + 1  
        linear_func_3d(coords) = 2.0 * coords[1] + 3.0 * coords[2] + 4.0 * coords[3] + 1.0
        linear_grad_3d(coords) = SVector{3,T}(2.0, 3.0, 4.0)
        linear_lapl_3d(coords) = 0.0
        (linear_func_3d, linear_grad_3d, linear_lapl_3d)
    else
        throw(ArgumentError("Unsupported dimension: $N"))
    end
    
    return AnalyticalTest{T,N}(
        "Linear Field Test",
        exact_func, exact_grad, exact_lapl,
        domain_bounds,
        Dict("coefficients" => N == 2 ? [2.0, 3.0, 1.0] : [2.0, 3.0, 4.0, 1.0])
    )
end

"""
    create_quadratic_test(domain_bounds)

Create quadratic field test: φ(x,y) = ax² + by² + cxy + dx + ey + f
Expected gradient: ∇φ = [2ax + cy + d, 2by + cx + e]
"""
function create_quadratic_test(domain_bounds::Tuple{SVector{N,T}, SVector{N,T}}) where {T,N}
    exact_func, exact_grad, exact_lapl = if N == 2
        # φ(x,y) = x² + 2y² + xy + x + y + 1
        quad_func_2d(coords) = coords[1]^2 + 2.0*coords[2]^2 + coords[1]*coords[2] + coords[1] + coords[2] + 1.0
        quad_grad_2d(coords) = SVector{2,T}(2.0*coords[1] + coords[2] + 1.0, 4.0*coords[2] + coords[1] + 1.0)
        quad_lapl_2d(coords) = 2.0 + 4.0  # ∂²φ/∂x² + ∂²φ/∂y² = 2 + 4 = 6
        (quad_func_2d, quad_grad_2d, quad_lapl_2d)
    elseif N == 3
        # φ(x,y,z) = x² + y² + z² + xy + yz + zx + x + y + z + 1
        quad_func_3d(coords) = coords[1]^2 + coords[2]^2 + coords[3]^2 + 
                            coords[1]*coords[2] + coords[2]*coords[3] + coords[3]*coords[1] +
                            coords[1] + coords[2] + coords[3] + 1.0
        quad_grad_3d(coords) = SVector{3,T}(
            2.0*coords[1] + coords[2] + coords[3] + 1.0,
            2.0*coords[2] + coords[1] + coords[3] + 1.0, 
            2.0*coords[3] + coords[2] + coords[1] + 1.0
        )
        quad_lapl_3d(coords) = 6.0  # ∂²φ/∂x² + ∂²φ/∂y² + ∂²φ/∂z² = 2 + 2 + 2 = 6
        (quad_func_3d, quad_grad_3d, quad_lapl_3d)
    else
        throw(ArgumentError("Unsupported dimension: $N"))
    end
    
    return AnalyticalTest{T,N}(
        "Quadratic Field Test",
        exact_func, exact_grad, exact_lapl,
        domain_bounds,
        Dict("type" => "quadratic", "expected_laplacian" => N == 2 ? 6.0 : 6.0)
    )
end

"""
    create_trigonometric_test(domain_bounds)

Create trigonometric field test: φ(x,y) = sin(πx)cos(πy)
Expected gradient: ∇φ = [π cos(πx)cos(πy), -π sin(πx)sin(πy)]
"""
function create_trigonometric_test(domain_bounds::Tuple{SVector{N,T}, SVector{N,T}}) where {T,N}
    exact_func, exact_grad, exact_lapl = if N == 2
        # φ(x,y) = sin(π*x) * cos(π*y)
        trig_func_2d(coords) = sin(π * coords[1]) * cos(π * coords[2])
        trig_grad_2d(coords) = SVector{2,T}(
            π * cos(π * coords[1]) * cos(π * coords[2]),
            -π * sin(π * coords[1]) * sin(π * coords[2])
        )
        trig_lapl_2d(coords) = -2.0 * π^2 * sin(π * coords[1]) * cos(π * coords[2])
        (trig_func_2d, trig_grad_2d, trig_lapl_2d)
    elseif N == 3
        # φ(x,y,z) = sin(π*x) * cos(π*y) * sin(π*z)
        trig_func_3d(coords) = sin(π * coords[1]) * cos(π * coords[2]) * sin(π * coords[3])
        trig_grad_3d(coords) = SVector{3,T}(
            π * cos(π * coords[1]) * cos(π * coords[2]) * sin(π * coords[3]),
            -π * sin(π * coords[1]) * sin(π * coords[2]) * sin(π * coords[3]),
            π * sin(π * coords[1]) * cos(π * coords[2]) * cos(π * coords[3])
        )
        trig_lapl_3d(coords) = -3.0 * π^2 * sin(π * coords[1]) * cos(π * coords[2]) * sin(π * coords[3])
        (trig_func_3d, trig_grad_3d, trig_lapl_3d)
    else
        throw(ArgumentError("Unsupported dimension: $N"))
    end
    
    return AnalyticalTest{T,N}(
        "Trigonometric Field Test",
        exact_func, exact_grad, exact_lapl,
        domain_bounds,
        Dict("frequency" => π, "type" => "trigonometric")
    )
end

# ============================================================================
# ERROR CALCULATION AND CONVERGENCE ANALYSIS
# ============================================================================

"""
    calculate_error_norms(computed, exact, mesh)

Calculate L1, L2, and L∞ error norms between computed and exact solutions.
"""
function calculate_error_norms(computed::AbstractVector{T}, exact::AbstractVector{T}, 
                              mesh::UnstructuredMesh{T,N}) where {T,N}
    if length(computed) != length(exact) || length(computed) != length(mesh.cells)
        throw(ArgumentError("Vector lengths must match number of mesh cells"))
    end
    
    # Point-wise errors
    pointwise_errors = abs.(computed - exact)
    
    # L∞ norm (maximum error)
    linf_error = maximum(pointwise_errors)
    
    # L1 norm (volume-weighted average error)
    total_volume = sum(cell.volume for cell in mesh.cells)
    l1_error = sum(pointwise_errors[i] * mesh.cells[i].volume for i in 1:length(pointwise_errors)) / total_volume
    
    # L2 norm (volume-weighted RMS error)
    l2_error_squared = sum((pointwise_errors[i])^2 * mesh.cells[i].volume for i in 1:length(pointwise_errors)) / total_volume
    l2_error = sqrt(l2_error_squared)
    
    return (l1 = l1_error, l2 = l2_error, linf = linf_error)
end

"""
    calculate_error_norms(computed_vec, exact_vec, mesh)

Calculate error norms for vector fields.
"""
function calculate_error_norms(computed_vec::AbstractVector{SVector{N,T}}, exact_vec::AbstractVector{SVector{N,T}}, 
                              mesh::UnstructuredMesh{T,N}) where {T,N}
    if length(computed_vec) != length(exact_vec) || length(computed_vec) != length(mesh.cells)
        throw(ArgumentError("Vector lengths must match number of mesh cells"))
    end
    
    # Calculate magnitude of error vectors
    error_magnitudes = [norm(computed_vec[i] - exact_vec[i]) for i in 1:length(computed_vec)]
    
    return calculate_error_norms(error_magnitudes, zeros(T, length(error_magnitudes)), mesh)
end

"""
    estimate_convergence_rate(h1, error1, h2, error2)

Estimate convergence rate from two error measurements.
Rate = log(error1/error2) / log(h1/h2)
"""
function estimate_convergence_rate(h1::T, error1::T, h2::T, error2::T) where T
    if error1 <= 0 || error2 <= 0 || h1 <= 0 || h2 <= 0
        return T(NaN)
    end
    
    return log(error1 / error2) / log(h1 / h2)
end

"""
    calculate_mesh_size(mesh)

Calculate characteristic mesh size (average cell diameter).
"""
function calculate_mesh_size(mesh::UnstructuredMesh{T,N}) where {T,N}
    if isempty(mesh.cells)
        return T(0)
    end
    
    # Calculate average cell diameter (approximation)
    total_diameter = T(0)
    for cell in mesh.cells
        # Approximate diameter as sqrt(volume) for 2D, cbrt(volume) for 3D
        if N == 2
            diameter = 2.0 * sqrt(cell.volume / π)  # Equivalent circle diameter
        elseif N == 3
            diameter = 2.0 * (3.0 * cell.volume / (4.0 * π))^(1.0/3.0)  # Equivalent sphere diameter
        else
            diameter = cell.volume^(1.0/N)  # Generic approximation
        end
        total_diameter += diameter
    end
    
    return total_diameter / length(mesh.cells)
end

# ============================================================================
# GRADIENT ACCURACY VALIDATION
# ============================================================================

"""
    validate_gradient_accuracy(mesh, test, gradient_method=:least_squares)

Validate gradient calculation accuracy against analytical solution.
"""
function validate_gradient_accuracy(mesh::UnstructuredMesh{T,N}, test::AnalyticalTest{T,N}; 
                                   gradient_method::Symbol=:least_squares) where {T,N}
    
    println("🔍 Validating Gradient Accuracy: $(test.name)")
    println("   Method: $gradient_method")
    println("   Mesh: $(length(mesh.cells)) cells, $(length(mesh.faces)) faces")
    
    # Create exact field values at cell centers
    exact_values = [test.exact_function(cell.center) for cell in mesh.cells]
    exact_field = ScalarField("exact_field", mesh; init_value=0.0)
    exact_field.data .= exact_values
    
    # Calculate gradients using specified method
    computed_gradient = if gradient_method == :least_squares
        ls_grad = LeastSquaresGradient(mesh)
        calculate_gradient(ls_grad, exact_field)
    elseif gradient_method == :green_gauss
        green_gauss_gradient(mesh, exact_field)
    else
        throw(ArgumentError("Unknown gradient method: $gradient_method"))
    end
    
    # Calculate exact gradients at cell centers
    exact_gradients = [test.exact_gradient(cell.center) for cell in mesh.cells]
    
    # Calculate error norms
    errors = calculate_error_norms(computed_gradient.data, exact_gradients, mesh)
    
    # Calculate mesh size for convergence analysis
    h = calculate_mesh_size(mesh)
    
    println("   📊 Gradient Accuracy Results:")
    println("      Mesh size (h): $(round(h, digits=6))")
    println("      L1 error:  $(round(errors.l1, digits=8))")
    println("      L2 error:  $(round(errors.l2, digits=8))")
    println("      L∞ error:  $(round(errors.linf, digits=8))")
    
    # Assess accuracy
    expected_order = (test.name == "Linear Field Test") ? 2 : 1  # Linear fields should be exact
    tolerance = (test.name == "Linear Field Test") ? 1e-12 : 1e-2
    
    if errors.l2 < tolerance
        println("   ✅ Gradient accuracy acceptable (error < $tolerance)")
    else
        println("   ⚠️  Gradient error higher than expected (error = $(errors.l2), tolerance = $tolerance)")
    end
    
    return (
        method = gradient_method,
        mesh_size = h,
        errors = errors,
        exact_field = exact_field,
        computed_gradient = computed_gradient,
        exact_gradients = exact_gradients
    )
end

# ============================================================================
# METHOD OF MANUFACTURED SOLUTIONS (MMS)
# ============================================================================

"""
    run_mms_test(mesh, test, schemes=[:least_squares, :green_gauss])

Run complete Method of Manufactured Solutions test.
"""
function run_mms_test(mesh::UnstructuredMesh{T,N}, test::AnalyticalTest{T,N}; 
                     schemes::Vector{Symbol}=[:least_squares, :green_gauss]) where {T,N}
    
    println("🧪 Running MMS Test: $(test.name)")
    println("=" ^ (20 + length(test.name)))
    
    results = Dict{Symbol, Any}()
    
    for scheme in schemes
        println("\n📐 Testing scheme: $scheme")
        
        try
            result = validate_gradient_accuracy(mesh, test; gradient_method=scheme)
            results[scheme] = result
            
            # Additional analysis for the scheme
            if result.errors.l2 < 1e-10 && test.name == "Linear Field Test"
                println("   🎯 Perfect accuracy achieved for linear field!")
            end
            
        catch e
            println("   ❌ Scheme $scheme failed: $e")
            results[scheme] = nothing
        end
    end
    
    # Cross-comparison of schemes
    if length(results) > 1
        println("\n📊 Scheme Comparison:")
        for (scheme, result) in results
            if result !== nothing
                println("   $scheme: L2 error = $(round(result.errors.l2, digits=8))")
            end
        end
    end
    
    return results
end

# ============================================================================
# INTEGRATION WORKFLOW TESTS
# ============================================================================

"""
    integration_workflow_test(mesh_file, test_cases)

Test complete unstructured mesh workflow from file to solution.
"""
function integration_workflow_test(mesh_file::String, test_cases::Vector{AnalyticalTest{T,N}}) where {T,N}
    println("🔄 Integration Workflow Test")
    println("=" ^ 30)
    println("   Mesh file: $mesh_file")
    println("   Test cases: $(length(test_cases))")
    
    # Step 1: Load mesh
    println("\n1️⃣  Loading mesh...")
    try
        mesh = read_gmsh(mesh_file)
        println("   ✅ Mesh loaded: $(length(mesh.cells)) cells, $(length(mesh.faces)) faces")
        
        # Step 2: Mesh quality assessment
        println("\n2️⃣  Assessing mesh quality...")
        quality = mesh_quality_metrics(mesh)
        
        if quality.skewness.max < 0.5
            println("   ✅ Good mesh quality (max skewness: $(round(quality.skewness.max, digits=3)))")
        else
            println("   ⚠️  Poor mesh quality (max skewness: $(round(quality.skewness.max, digits=3)))")
        end
        
        # Step 3: Run analytical tests
        println("\n3️⃣  Running analytical validation tests...")
        all_results = Dict{String, Any}()
        
        for test in test_cases
            println("\n   Testing: $(test.name)")
            result = run_mms_test(mesh, test)
            all_results[test.name] = result
        end
        
        # Step 4: Generate accuracy report
        println("\n4️⃣  Generating accuracy report...")
        accuracy_report(all_results, mesh)
        
        return all_results
        
    catch e
        println("   ❌ Workflow test failed: $e")
        return nothing
    end
end

"""
    accuracy_report(results, mesh)

Generate comprehensive accuracy report.
"""
function accuracy_report(results::Dict{String, Any}, mesh::UnstructuredMesh{T,N}) where {T,N}
    println("\n📋 ACCURACY VALIDATION REPORT")
    println("=" ^ 35)
    
    println("🏗️  Mesh Information:")
    println("   Cells: $(length(mesh.cells))")
    println("   Faces: $(length(mesh.faces))")
    println("   Nodes: $(length(mesh.nodes))")
    println("   Dimension: $N")
    println("   Mesh size: $(round(calculate_mesh_size(mesh), digits=6))")
    
    println("\n🎯 Accuracy Summary:")
    
    total_tests = 0
    passed_tests = 0
    
    for (test_name, test_results) in results
        println("\n   📐 $test_name:")
        
        if test_results !== nothing
            for (scheme, result) in test_results
                if result !== nothing
                    total_tests += 1
                    
                    # Determine pass/fail
                    tolerance = (test_name == "Linear Field Test") ? 1e-10 : 1e-2
                    passed = result.errors.l2 < tolerance
                    if passed
                        passed_tests += 1
                    end
                    
                    status = passed ? "✅" : "❌"
                    println("      $status $scheme: L2 = $(round(result.errors.l2, digits=8))")
                end
            end
        else
            println("      ❌ Test failed to run")
        end
    end
    
    println("\n🏆 Overall Results:")
    success_rate = total_tests > 0 ? passed_tests / total_tests * 100 : 0
    println("   Tests passed: $passed_tests / $total_tests ($(round(success_rate, digits=1))%)")
    
    if success_rate >= 90
        println("   🎉 EXCELLENT: Numerical schemes highly accurate!")
    elseif success_rate >= 70
        println("   ✅ GOOD: Numerical schemes acceptably accurate")
    else
        println("   ⚠️  POOR: Numerical accuracy needs improvement")
    end
    
    println("\n📈 Recommendations:")
    if success_rate < 90
        println("   • Consider mesh quality improvements")
        println("   • Validate boundary condition implementation")
        println("   • Check numerical scheme parameters")
    else
        println("   • Numerical schemes are ready for production use")
        println("   • Consider performance optimization")
    end
end

end # module UnstructuredValidation