# Comprehensive Unit Test Runner
# Executes all comprehensive unit tests for CFD.jl modules

using Test
using Dates
using Printf

# Import our testing framework
include("../framework/TestFramework.jl")
include("../framework/TestUtilities.jl")
include("../framework/MockObjects.jl")
include("../framework/TestData.jl")

using .TestFramework
using .TestUtilities
using .MockObjects
using .TestData

println("🧪 Starting Comprehensive Unit Test Suite for CFD.jl")
println("=" ^ 70)
println("Start time: $(Dates.format(now(), "yyyy-mm-dd HH:MM:SS"))")
println()

# Create test suite
test_suite = TestSuite("CFD.jl Comprehensive Unit Tests")

# Setup function
function setup_test_environment()
    println("🔧 Setting up test environment...")
    
    # Set up test environment variables
    ENV["CFD_TEST_MODE"] = "true"
    ENV["CFD_UNIT_TEST"] = "true"
    
    # Initialize any required test data
    global test_start_time = time()
    
    println("✅ Test environment setup complete")
end

# Teardown function
function teardown_test_environment()
    println("🧹 Cleaning up test environment...")
    
    # Calculate total test time
    if @isdefined(test_start_time)
        total_time = time() - test_start_time
        println("⏱️  Total test execution time: $(round(total_time, digits=2)) seconds")
    end
    
    # Clean up environment variables
    delete!(ENV, "CFD_TEST_MODE")
    delete!(ENV, "CFD_UNIT_TEST")
    
    println("✅ Test environment cleanup complete")
end

# Set suite setup and teardown
set_setup!(test_suite, setup_test_environment)
set_teardown!(test_suite, teardown_test_environment)

# Test functions for each module
function test_core_module()
    println("  🔍 Testing CFDCore module...")
    include("comprehensive_core_tests.jl")
    return true
end

function test_numerics_module()
    println("  🔍 Testing Numerics module...")
    include("comprehensive_numerics_tests.jl")
    return true
end

function test_physics_module()
    println("  🔍 Testing Physics module...")
    include("comprehensive_physics_tests.jl")
    return true
end

function test_solvers_module()
    println("  🔍 Testing Solvers module...")
    include("comprehensive_solvers_tests.jl")
    return true
end

function test_framework_integration()
    println("  🔍 Testing framework integration...")
    
    @testset "Testing Framework Integration" begin
        
        @testset "Test Framework Components" begin
            # Test that all framework components are working
            @test isa(TestSuite, Type)
            @test isa(CFDTestResult, Type)
            @test isa(ValidationResult, Type)
            
            # Test mock object creation
            mock_mesh = create_mock_mesh(nCells=10)
            @test mock_mesh.nCells == 10
            
            mock_field = create_mock_field("test", :scalar, mock_mesh)
            @test mock_field.name == "test"
            @test mock_field.field_type == :scalar
            
            mock_solver = create_mock_solver(name=:TestSolver)
            @test mock_solver.name == :TestSolver
        end
        
        @testset "Test Data Generation" begin
            # Test analytical solutions
            tgv = taylor_green_vortex(0.5, 0.5, 1.0)
            @test isa(tgv, NamedTuple)
            @test haskey(tgv, :U)
            @test haskey(tgv, :p)
            
            # Test benchmark cases
            cavity_case = generate_lid_driven_cavity_case(100.0)
            @test isa(cavity_case, BenchmarkCase)
            @test cavity_case.name == "Lid-Driven Cavity Re=100.0"
            
            # Test mesh convergence data
            convergence_data = generate_mesh_convergence_data([10, 20, 40])
            @test haskey(convergence_data, :mesh_sizes)
            @test haskey(convergence_data, :l2_errors)
        end
        
        @testset "CFD-Specific Test Macros" begin
            # Test approximation macro
            computed = [1.0000001, 2.0000002, 3.0000003]
            expected = [1.0, 2.0, 3.0]
            @test_approximately(computed, expected, rtol=1e-6)
            
            # Test conservation macro
            mass_in = 10.0
            mass_out = 10.0 + 1e-14
            @test_conservation(mass_in, mass_out, rtol=1e-12)
            
            # Test convergence rate macro
            errors = [1.0, 0.25, 0.0625]  # 2nd order convergence
            @test_convergence_rate(errors, 2.0, rtol=0.1)
        end
        
        @testset "Validation Test Execution" begin
            # Test validation test runner
            numerical = [1.0, 2.0, 3.0, 4.0, 5.0]
            analytical = [1.001, 1.999, 3.002, 3.998, 5.001]
            
            result = run_validation_test(numerical, analytical, "Test Validation")
            
            @test isa(result, ValidationResult)
            @test result.test_name == "Test Validation"
            @test result.passed  # Should pass with small errors
            @test result.relative_error < 0.01
        end
    end
    
    return true
end

# Add all test functions to the suite
add_test!(test_suite, test_framework_integration)
add_test!(test_suite, test_core_module)
add_test!(test_suite, test_numerics_module)
add_test!(test_suite, test_physics_module)
add_test!(test_suite, test_solvers_module)

# Execute the test suite
println("🚀 Executing comprehensive unit tests...")
println()

success = run_test_suite(test_suite, verbose=true)

println()
println("=" ^ 70)

if success
    println("✅ ALL COMPREHENSIVE UNIT TESTS PASSED!")
    println("🎉 CFD.jl core modules are functioning correctly.")
    
    # Generate test report
    report_file = "comprehensive_unit_test_report.md"
    create_test_report(test_suite, report_file)
    
    println("📄 Detailed test report saved to: $report_file")
    
    # Print summary statistics
    total_tests = length(test_suite.results)
    passed_tests = count(r -> r.passed, test_suite.results)
    total_time = sum(r -> r.execution_time, test_suite.results)
    total_memory = sum(r -> r.memory_usage, test_suite.results)
    
    println()
    println("📊 Test Statistics:")
    println("   • Total test modules: $total_tests")
    println("   • Passed test modules: $passed_tests")
    println("   • Total execution time: $(round(total_time, digits=3)) seconds")
    println("   • Total memory usage: $(round(total_memory / 1024^2, digits=2)) MB")
    
else
    println("❌ SOME UNIT TESTS FAILED!")
    println("🔍 Please check the test output above for details.")
    
    # Still generate report for failed tests
    report_file = "comprehensive_unit_test_report.md"
    create_test_report(test_suite, report_file)
    
    println("📄 Detailed test report saved to: $report_file")
    
    # Print failure summary
    failed_tests = filter(r -> !r.passed, test_suite.results)
    println()
    println("💥 Failed test modules:")
    for failed_test in failed_tests
        println("   • $(failed_test.name): $(failed_test.error_message)")
    end
end

println()
println("End time: $(Dates.format(now(), "yyyy-mm-dd HH:MM:SS"))")
println("=" ^ 70)

# Update todo list to mark unit tests as completed
include("../framework/TodoWrite.jl") rescue nothing

if success
    println("🎯 Updating todo list: Unit tests completed successfully")
    # In a real implementation, this would mark the todo as completed
else
    println("⚠️  Unit tests incomplete - keeping todo status as in_progress")
end

# Exit with appropriate code
exit(success ? 0 : 1)