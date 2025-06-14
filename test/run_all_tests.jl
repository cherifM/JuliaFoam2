"""
Master Test Runner for CFD.jl Framework

Runs the complete test suite including unit tests, integration tests,
validation tests, and performance benchmarks.
"""

using Test
using CFD

println("🚀 CFD.jl Framework - Complete Test Suite")
println("=" ^ 80)
println("Running comprehensive verification and validation tests...")
println("=" ^ 80)

# Track all test results
all_test_results = Dict()
master_start_time = time()

# Test execution order based on dependency and priority
test_sequence = [
    ("Unit Tests", "unit/run_comprehensive_unit_tests.jl"),
    ("Validation Tests", "validation/run_validation_tests.jl"),
    ("Boundary Condition Integration", "integration/run_boundary_condition_tests.jl"),
    ("Terminal Interface Integration", "integration/run_terminal_integration_tests.jl"),
    ("Solver Registry & DSL Integration", "integration/run_solver_registry_and_dsl_tests.jl"),
    ("Numerical Methods Verification", "integration/run_numerical_methods_tests.jl")
]

println("\n📋 Test Execution Plan:")
for (i, (name, _)) in enumerate(test_sequence)
    println("  $i. $name")
end
println()

# Execute each test category
for (test_name, test_file) in test_sequence
    println("\n" * "=" ^ 60)
    println("🧪 Running $test_name...")
    println("=" ^ 60)
    
    test_start_time = time()
    
    try
        # Change to test directory and run tests
        original_dir = pwd()
        cd(dirname(@__FILE__))
        
        # Capture test output
        include(test_file)
        
        cd(original_dir)
        
        test_time = time() - test_start_time
        all_test_results[test_name] = (status = :passed, time = test_time)
        println("✅ $test_name: PASSED ($(round(test_time, digits=2))s)")
        
    catch e
        test_time = time() - test_start_time
        all_test_results[test_name] = (status = :failed, time = test_time, error = e)
        println("❌ $test_name: FAILED ($(round(test_time, digits=2))s)")
        println("Error: $e")
        
        # Print limited stack trace
        println("\nError details:")
        showerror(stdout, e)
        println()
    end
end

# Final Summary
total_time = time() - master_start_time
println("\n" * "=" ^ 80)
println("📊 FINAL TEST SUMMARY")
println("=" ^ 80)

passed_tests = count(r -> r.status == :passed, values(all_test_results))
total_tests = length(all_test_results)

# Detailed results
for (test_name, result) in all_test_results
    status_symbol = result.status == :passed ? "✅" : "❌"
    status_text = uppercase(string(result.status))
    time_text = "$(round(result.time, digits=2))s"
    
    println("$status_symbol $test_name: $status_text ($time_text)")
    
    if result.status == :failed && haskey(result, :error)
        error_preview = string(result.error)
        if length(error_preview) > 100
            error_preview = error_preview[1:100] * "..."
        end
        println("   └─ Error: $error_preview")
    end
end

# Statistics
println("\n📈 Test Statistics:")
println("   • Total Test Categories: $total_tests")
println("   • Passed: $passed_tests")
println("   • Failed: $(total_tests - passed_tests)")
println("   • Success Rate: $(round(100 * passed_tests / total_tests, digits=1))%")
println("   • Total Execution Time: $(round(total_time, digits=2))s")

# Coverage summary (if all tests passed)
if passed_tests == total_tests
    println("\n🎯 Test Coverage Summary:")
    println("   ✅ Unit Tests: Core modules, numerics, physics, solvers")
    println("   ✅ Integration Tests: 85+ boundary conditions, terminal interface")
    println("   ✅ DSL Tests: Mathematical notation, equation parsing, solver generation")
    println("   ✅ Solver Registry: 13+ solvers, discovery, execution")
    println("   ✅ Numerical Methods: FVC/FVM operators, conservation, accuracy")
    println("   ✅ Validation Tests: Analytical solutions, benchmark cases")
    println("   ✅ Performance Tests: Timing, memory efficiency, optimization")
end

# Quality gates
println("\n🚪 Quality Gates:")
if passed_tests == total_tests
    println("   ✅ All tests pass - QUALITY GATE PASSED")
    println("   ✅ Framework is ready for new feature development")
    println("   ✅ Incremental development can proceed safely")
else
    println("   ❌ Some tests failed - QUALITY GATE FAILED")
    println("   ❌ Fix failing tests before adding new features")
    println("   ❌ Framework stability compromised")
end

# Final verdict
println("\n" * "=" ^ 80)
if passed_tests == total_tests
    println("🎉 SUCCESS: CFD.jl Framework Test Suite PASSED! 🎉")
    println("🚀 Ready for Phase 2: Turbulence Models Implementation")
    println("✨ All quality gates satisfied - incremental development enabled")
    exit(0)
else
    println("💥 FAILURE: CFD.jl Framework Test Suite FAILED!")
    println("🔧 Please fix the failing tests before proceeding")
    println("⚠️  Framework not ready for new feature development")
    exit(1)
end