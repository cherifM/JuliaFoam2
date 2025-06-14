# Quick Unit Test Runner
# Fast execution of core unit tests for development workflow

using Test
using Printf

println("⚡ Quick Unit Test Suite for CFD.jl")
println("=" ^ 50)

# Track test execution
start_time = time()
total_tests = 0
passed_tests = 0

function run_quick_test(test_name::String, test_function::Function)
    global total_tests, passed_tests
    total_tests += 1
    
    print("  [$total_tests] $test_name... ")
    
    try
        test_function()
        passed_tests += 1
        println("✅ PASS")
        return true
    catch e
        println("❌ FAIL")
        println("      Error: $e")
        return false
    end
end

# Quick test for CFDCore module
function quick_test_core()
    @testset "CFDCore Quick Test" begin
        using CFD.CFDCore
        using StaticArrays
        
        # Test basic data structures
        node = Node{Float64,3}(1, SVector(1.0, 2.0, 3.0), false)
        @test node.id == 1
        
        # Test boundary condition
        bc = DirichletBC((x, y, z, t) -> 1.0)
        @test bc.value(0.0, 0.0, 0.0, 0.0) == 1.0
        
        # Test basic mesh creation
        include("../framework/TestUtilities.jl")
        using .TestUtilities
        mesh = create_test_mesh(nx=3, ny=3)
        @test mesh[:nCells] == 9
    end
end

# Quick test for Numerics module
function quick_test_numerics()
    @testset "Numerics Quick Test" begin
        using CFD.CFDCore
        using CFD.Numerics
        using StaticArrays
        
        # Test scheme creation
        gauss_grad = GaussGradient()
        @test isa(gauss_grad, AbstractGradientScheme)
        
        linear_interp = LinearInterpolation()
        @test isa(linear_interp, AbstractInterpolationScheme)
        
        # Test basic operations (if available)
        include("../framework/TestUtilities.jl")
        using .TestUtilities
        mesh = create_test_mesh(nx=3, ny=3)
        field = create_test_field(mesh, :scalar, initial_value=1.0)
        @test field[:type] == :scalar
    end
end

# Quick test for Physics module
function quick_test_physics()
    @testset "Physics Quick Test" begin
        using CFD.Physics
        
        # Test flow models
        incompressible = Incompressible(1000.0, 1e-6)
        @test incompressible.ρ == 1000.0
        
        compressible = Compressible(1.4, 287.0, 0.71)
        @test compressible.γ == 1.4
        
        # Test turbulence model
        ke_model = kEpsilon()
        @test ke_model.Cμ ≈ 0.09
        
        # Test thermal model
        thermal = ThermalModel()
        @test thermal.Pr ≈ 0.71
    end
end

# Quick test for framework components
function quick_test_framework()
    @testset "Framework Quick Test" begin
        include("../framework/TestFramework.jl")
        include("../framework/MockObjects.jl")
        include("../framework/TestData.jl")
        
        using .TestFramework
        using .MockObjects
        using .TestData
        
        # Test framework components
        mock_mesh = create_mock_mesh(nCells=5)
        @test mock_mesh.nCells == 5
        
        mock_solver = create_mock_solver(name=:QuickTest)
        @test mock_solver.name == :QuickTest
        
        # Test data generation
        cavity_case = generate_lid_driven_cavity_case(100.0)
        @test isa(cavity_case, BenchmarkCase)
    end
end

# Quick test for Solvers module (if available)
function quick_test_solvers()
    @testset "Solvers Quick Test" begin
        include("../framework/MockObjects.jl")
        using .MockObjects
        
        # Test mock solver functionality
        solver = create_mock_solver(
            name=:SIMPLE,
            convergence_rate=0.8,
            tolerance=1e-6
        )
        
        @test solver.name == :SIMPLE
        @test solver.convergence_rate == 0.8
        
        # Test solve functionality
        converged = solve!(solver)
        if converged
            @test solver.converged
            @test length(solver.residuals) > 0
        end
    end
end

# Execute quick tests
println("🚀 Running quick unit tests...")
println()

# Run tests with timing
run_quick_test("Framework Components", quick_test_framework)
run_quick_test("CFDCore Module", quick_test_core)
run_quick_test("Numerics Module", quick_test_numerics)
run_quick_test("Physics Module", quick_test_physics)
run_quick_test("Solvers Module", quick_test_solvers)

# Calculate execution time
end_time = time()
execution_time = end_time - start_time

println()
println("=" ^ 50)

if passed_tests == total_tests
    println("✅ ALL QUICK TESTS PASSED!")
    println("🎉 Core functionality is working correctly.")
    success = true
else
    println("❌ SOME TESTS FAILED!")
    println("🔍 Run comprehensive tests for detailed analysis.")
    success = false
end

println()
println("📊 Quick Test Summary:")
println("   • Total tests: $total_tests")
println("   • Passed: $passed_tests")
println("   • Failed: $(total_tests - passed_tests)")
println("   • Success rate: $(round(passed_tests/total_tests*100, digits=1))%")
println("   • Execution time: $(round(execution_time, digits=2)) seconds")

println()
println("💡 Next steps:")
if success
    println("   • Run comprehensive tests: julia test/unit/run_comprehensive_unit_tests.jl")
    println("   • Run integration tests: julia test/integration/run_integration_tests.jl")
    println("   • Run validation tests: julia test/validation/run_validation_tests.jl")
else
    println("   • Fix failing tests before proceeding")
    println("   • Check module imports and dependencies")
    println("   • Review error messages above")
end

println("=" ^ 50)

# Exit with appropriate code for CI/CD integration
exit(success ? 0 : 1)