"""
Test Runner for Numerical Methods Verification Tests

Runs comprehensive verification tests for finite volume calculus (fvc)
and finite volume method (fvm) operators in CFD.jl.
"""

using Test
using CFD

println("🧮 Running Numerical Methods Verification Tests")
println("=" ^ 60)

# Track test results
test_results = Dict()
total_start_time = time()

# Test Numerical Methods
println("\n🔢 Testing FVC and FVM Operators...")
numerical_start_time = time()

try
    include("numerical_methods_verification_tests.jl")
    numerical_time = time() - numerical_start_time
    test_results[:numerical_methods] = (status = :passed, time = numerical_time)
    println("✅ Numerical Methods Verification Tests: PASSED ($(round(numerical_time, digits=2))s)")
catch e
    numerical_time = time() - numerical_start_time
    test_results[:numerical_methods] = (status = :failed, time = numerical_time, error = e)
    println("❌ Numerical Methods Verification Tests: FAILED ($(round(numerical_time, digits=2))s)")
    println("Error: $e")
    
    # Print stack trace for debugging
    println("\nStack trace:")
    for (exc, bt) in Base.catch_stack()
        showerror(stdout, exc, bt)
        println()
    end
end

# Summary
total_time = time() - total_start_time
println("\n" * "=" ^ 60)
println("📋 Test Summary")
println("=" ^ 60)

passed_tests = count(r -> r.status == :passed, values(test_results))
total_tests = length(test_results)

for (test_name, result) in test_results
    status_symbol = result.status == :passed ? "✅" : "❌"
    println("$status_symbol $(string(test_name)): $(uppercase(string(result.status))) ($(round(result.time, digits=2))s)")
    
    if result.status == :failed && haskey(result, :error)
        println("   └─ Error: $(result.error)")
    end
end

println("\nOverall Results:")
println("📊 Tests Passed: $passed_tests/$total_tests")
println("⏱️  Total Time: $(round(total_time, digits=2))s")

# Detailed test statistics if passed
if passed_tests == total_tests
    println("\n🎯 Detailed Results:")
    println("   • FVC Operators: Gradient, Divergence, Laplacian, Interpolation")
    println("   • FVM Operators: Matrix Assembly, Time Derivatives, Solvers")
    println("   • Numerical Schemes: Accuracy, Performance, Auto-selection")
    println("   • Conservation Properties: Mass, Momentum, Energy")
    println("   • Boundary Conditions: Dirichlet, Neumann, Mixed")
    println("   • Mathematical Correctness: Linear exactness, Convergence rates")
    println("   • Performance: Operator timing, Memory efficiency")
end

if passed_tests == total_tests
    println("\n🎉 All Numerical Methods Verification Tests PASSED! 🎉")
    println("🔧 FVC and FVM operators are mathematically correct and performant.")
    exit(0)
else
    println("\n💥 Some numerical methods tests failed. Please review the errors above.")
    exit(1)
end