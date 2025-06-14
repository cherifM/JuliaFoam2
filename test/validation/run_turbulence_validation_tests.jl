"""
Test Runner for Turbulence Model Validation

Runs comprehensive validation tests for wall functions, turbulence models,
and their integration with the CFD.jl framework.
"""

using Test
using CFD

println("🌪️  Running Turbulence Model Validation Tests")
println("=" ^ 70)

# Track test results
test_results = Dict()
total_start_time = time()

# Test Wall Functions
println("\n🏗️  Testing Wall Functions...")
wall_func_start_time = time()

try
    include("../integration/wall_function_tests.jl")
    wall_func_time = time() - wall_func_start_time
    test_results[:wall_functions] = (status = :passed, time = wall_func_time)
    println("✅ Wall Function Tests: PASSED ($(round(wall_func_time, digits=2))s)")
catch e
    wall_func_time = time() - wall_func_start_time
    test_results[:wall_functions] = (status = :failed, time = wall_func_time, error = e)
    println("❌ Wall Function Tests: FAILED ($(round(wall_func_time, digits=2))s)")
    println("Error: $e")
end

# Test Turbulence Model Validation
println("\n🌪️  Testing Turbulence Model Validation...")
turb_model_start_time = time()

try
    include("turbulence_model_validation.jl")
    turb_model_time = time() - turb_model_start_time
    test_results[:turbulence_models] = (status = :passed, time = turb_model_time)
    println("✅ Turbulence Model Validation: PASSED ($(round(turb_model_time, digits=2))s)")
catch e
    turb_model_time = time() - turb_model_start_time
    test_results[:turbulence_models] = (status = :failed, time = turb_model_time, error = e)
    println("❌ Turbulence Model Validation: FAILED ($(round(turb_model_time, digits=2))s)")
    println("Error: $e")
    
    # Print limited stack trace for debugging
    println("\nStack trace preview:")
    for (exc, bt) in Base.catch_stack()
        showerror(stdout, exc, bt)
        println()
        break  # Only show first error
    end
end

# Summary
total_time = time() - total_start_time
println("\n" * "=" ^ 70)
println("📋 Turbulence Validation Test Summary")
println("=" ^ 70)

passed_tests = count(r -> r.status == :passed, values(test_results))
total_tests = length(test_results)

for (test_name, result) in test_results
    status_symbol = result.status == :passed ? "✅" : "❌"
    println("$status_symbol $(string(test_name)): $(uppercase(string(result.status))) ($(round(result.time, digits=2))s)")
    
    if result.status == :failed && haskey(result, :error)
        error_preview = string(result.error)
        if length(error_preview) > 80
            error_preview = error_preview[1:80] * "..."
        end
        println("   └─ Error: $error_preview")
    end
end

println("\nOverall Results:")
println("📊 Tests Passed: $passed_tests/$total_tests")
println("⏱️  Total Time: $(round(total_time, digits=2))s")

# Detailed results if passed
if passed_tests == total_tests
    println("\n🎯 Turbulence Validation Coverage:")
    println("   • Wall Functions: Standard, Enhanced, Low-Re treatments")
    println("   • y+ Calculations: Proper wall distance and friction velocity")
    println("   • Velocity Profiles: Log-law, viscous sublayer, buffer layer")
    println("   • k-ε Realizable: Variable Cμ, production limiters")
    println("   • k-ω SST Advanced: Production limiters, cross-diffusion")
    println("   • Channel Flow: Fully developed turbulent flow validation")
    println("   • Boundary Layer: Flat plate zero pressure gradient")
    println("   • Separated Flow: Backward-facing step geometry")
    println("   • Physical Consistency: Bounds, conservation, realizability")
    
    println("\n🔬 Validation Against:")
    println("   • Analytical Solutions: Log-law, mixing length theory")
    println("   • DNS Data: Channel flow Re_τ = 180, 395")
    println("   • Experimental Data: Boundary layer profiles")
    println("   • Physics Constraints: Realizability, positivity")
end

if passed_tests == total_tests
    println("\n🎉 All Turbulence Validation Tests PASSED! 🎉")
    println("🌪️  Turbulence models are validated and ready for production use.")
    exit(0)
else
    println("\n💥 Some turbulence validation tests failed.")
    println("🔧 Please review the errors above before proceeding.")
    exit(1)
end