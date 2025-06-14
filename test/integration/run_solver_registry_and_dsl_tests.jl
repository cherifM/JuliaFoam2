"""
Test Runner for Solver Registry and DSL Integration Tests

Runs comprehensive integration tests for the SolverRegistry and DSL components
of the CFD.jl framework.
"""

using Test
using CFD

println("🧪 Running Solver Registry and DSL Integration Tests")
println("=" ^ 60)

# Track test results
test_results = Dict()
total_start_time = time()

# Test Solver Registry Integration
println("\n🔧 Testing Solver Registry Integration...")
registry_start_time = time()

try
    include("solver_registry_integration_tests.jl")
    registry_time = time() - registry_start_time
    test_results[:solver_registry] = (status = :passed, time = registry_time)
    println("✅ Solver Registry Integration Tests: PASSED ($(round(registry_time, digits=2))s)")
catch e
    registry_time = time() - registry_start_time
    test_results[:solver_registry] = (status = :failed, time = registry_time, error = e)
    println("❌ Solver Registry Integration Tests: FAILED ($(round(registry_time, digits=2))s)")
    println("Error: $e")
end

# Test DSL Integration
println("\n📝 Testing DSL Integration...")
dsl_start_time = time()

try
    include("dsl_integration_tests.jl")
    dsl_time = time() - dsl_start_time
    test_results[:dsl] = (status = :passed, time = dsl_time)
    println("✅ DSL Integration Tests: PASSED ($(round(dsl_time, digits=2))s)")
catch e
    dsl_time = time() - dsl_start_time
    test_results[:dsl] = (status = :failed, time = dsl_time, error = e)
    println("❌ DSL Integration Tests: FAILED ($(round(dsl_time, digits=2))s)")
    println("Error: $e")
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

if passed_tests == total_tests
    println("\n🎉 All Solver Registry and DSL Integration Tests PASSED! 🎉")
    exit(0)
else
    println("\n💥 Some tests failed. Please review the errors above.")
    exit(1)
end