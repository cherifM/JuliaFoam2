#!/usr/bin/env julia
# Comprehensive Validation Test Runner
# Runs all validation tests and generates a detailed report

push!(LOAD_PATH, joinpath(@__DIR__, "..", "..", "src"))
using CFD
using Test
using Printf
using Dates

println("🚀 Comprehensive Finite Volume Code Validation")
println("=" ^ 80)
println("Started at: $(Dates.now())")
println()

# Test results storage
test_results = Dict{String, Any}()

"""
    run_test_suite(test_file::String, test_name::String)

Run a test suite and capture results.
"""
function run_test_suite(test_file::String, test_name::String)
    println("📋 Running: $test_name")
    println("-" ^ 60)
    
    start_time = time()
    
    try
        # Include and run the test file
        include(test_file)
        
        elapsed_time = time() - start_time
        test_results[test_name] = Dict(
            "status" => "PASSED",
            "time" => elapsed_time,
            "errors" => []
        )
        
        @printf("✅ %s completed in %.2f seconds\n\n", test_name, elapsed_time)
        
    catch e
        elapsed_time = time() - start_time
        test_results[test_name] = Dict(
            "status" => "FAILED",
            "time" => elapsed_time,
            "errors" => [string(e)]
        )
        
        @printf("❌ %s failed after %.2f seconds\n", test_name, elapsed_time)
        println("Error: $e")
        println()
    end
end

"""
    generate_validation_report()

Generate a comprehensive validation report.
"""
function generate_validation_report()
    println("📊 VALIDATION REPORT")
    println("=" ^ 80)
    
    total_tests = length(test_results)
    passed_tests = sum(result["status"] == "PASSED" for result in values(test_results))
    failed_tests = total_tests - passed_tests
    total_time = sum(result["time"] for result in values(test_results))
    
    println("Summary:")
    println("  Total test suites: $total_tests")
    println("  Passed: $passed_tests")
    println("  Failed: $failed_tests")
    @printf("  Total time: %.2f seconds\n", total_time)
    println()
    
    println("Detailed Results:")
    println("-" ^ 40)
    
    for (test_name, result) in test_results
        status_icon = result["status"] == "PASSED" ? "✅" : "❌"
        @printf("%s %-30s %s (%.2fs)\n", 
                status_icon, test_name, result["status"], result["time"])
        
        if !isempty(result["errors"])
            for error in result["errors"]
                println("    Error: $error")
            end
        end
    end
    
    println()
    
    # Overall assessment
    if failed_tests == 0
        println("🎉 ALL VALIDATION TESTS PASSED!")
        println("The finite volume code core is working correctly.")
    else
        println("⚠️  Some validation tests failed.")
        println("The finite volume code core needs further fixes.")
    end
    
    println()
    println("Validation completed at: $(Dates.now())")
end

# Run all validation test suites
println("🔧 Core Operator Tests")
println("=" ^ 40)

# Test 1: 1D Validation Tests
run_test_suite(
    joinpath(@__DIR__, "comprehensive_1d_validation.jl"),
    "1D Transient Diffusion & Convection-Diffusion"
)

# Test 2: Operator Accuracy Tests  
run_test_suite(
    joinpath(@__DIR__, "operator_accuracy_tests.jl"),
    "Gradient & Divergence Accuracy"
)

# Test 3: Comprehensive Operator Validation (if it exists)
comprehensive_test_file = joinpath(@__DIR__, "..", "numerical", "comprehensive_operator_validation.jl")
if isfile(comprehensive_test_file)
    run_test_suite(
        comprehensive_test_file,
        "Comprehensive Operator Validation"
    )
end

# Test 3: Mathematical Validation Tests
run_test_suite(
    joinpath(@__DIR__, "mathematical_validation.jl"),
    "Mathematical Validation Tests"
)

# Test 4: Basic Operators Test
basic_test_file = joinpath(@__DIR__, "..", "..", "test_basic_operators.jl")
if isfile(basic_test_file)
    run_test_suite(
        basic_test_file,
        "Basic Operators Test"
    )
end

# Test 5: FVC Operators Test (if it exists)
fvc_test_file = joinpath(@__DIR__, "..", "numerical", "test_fvc_operators.jl")
if isfile(fvc_test_file)
    run_test_suite(
        fvc_test_file,
        "FVC Operators Test"
    )
end

# Test 6: Integration Tests (if they exist)
integration_test_file = joinpath(@__DIR__, "..", "integration", "operators", "test_fvc_operators.jl")
if isfile(integration_test_file)
    run_test_suite(
        integration_test_file,
        "Integration FVC Operators"
    )
end

# Generate final report
generate_validation_report()

# Create validation summary file
report_file = joinpath(@__DIR__, "validation_report_$(Dates.format(Dates.now(), "yyyy-mm-dd_HH-MM-SS")).txt")
open(report_file, "w") do f
    println(f, "Finite Volume Code Validation Report")
    println(f, "Generated: $(Dates.now())")
    println(f, "=" ^ 50)
    println(f)
    
    for (test_name, result) in test_results
        println(f, "Test: $test_name")
        println(f, "Status: $(result["status"])")
        println(f, "Time: $(result["time"]) seconds")
        if !isempty(result["errors"])
            println(f, "Errors:")
            for error in result["errors"]
                println(f, "  - $error")
            end
        end
        println(f)
    end
    
    total_tests = length(test_results)
    passed_tests = sum(result["status"] == "PASSED" for result in values(test_results))
    
    println(f, "Summary: $passed_tests/$total_tests tests passed")
    
    if passed_tests == total_tests
        println(f, "✅ ALL TESTS PASSED - Core is working correctly")
    else
        println(f, "❌ Some tests failed - Core needs fixes")
    end
end

println("📄 Detailed report saved to: $report_file")

# Exit with appropriate code
if all(result["status"] == "PASSED" for result in values(test_results))
    println("\n🎯 Validation successful! The finite volume core is working correctly.")
    exit(0)
else
    println("\n⚠️  Validation incomplete. Some issues remain to be fixed.")
    exit(1)
end
