# Simple Validation Test for CFD.jl
# This test uses the actual CFD.jl API and existing test fixtures

using Test
using CFD

@testset "Simple CFD.jl Validation" begin
    
    @testset "Basic Solver Functionality" begin
        
        @testset "icoFoam Basic Test" begin
            println("  🔍 Testing icoFoam solver basic functionality...")
            
            test_case = "test/fixtures/complete_test"
            
            # Run a basic simulation
            result = CFD.solve(
                test_case,
                solver=:icoFoam,
                time=0.1,
                dt=0.01,
                max_iterations=20
            )
            
            # Basic checks that simulation ran
            @test isa(result, Dict)
            @test haskey(result, :status)
            @test result[:status] in (:converged, :completed, :running)
            
            println("    ✅ icoFoam solver completed")
            println("    ✅ Status: $(result[:status])")
        end
        
        @testset "simpleFoam Basic Test" begin
            println("  🔍 Testing simpleFoam solver basic functionality...")
            
            test_case = "test/fixtures/complete_test"
            
            # Run a basic steady-state simulation
            result = CFD.solve(
                test_case,
                solver=:simpleFoam,
                max_iterations=50,
                convergence_tolerance=1e-4
            )
            
            # Basic checks
            @test isa(result, Dict)
            @test haskey(result, :status)
            
            println("    ✅ simpleFoam solver completed")
            println("    ✅ Status: $(result[:status])")
        end
    end
    
    @testset "Solver Registry" begin
        
        @testset "Available Solvers" begin
            println("  🔍 Testing solver registry...")
            
            # Check that solvers are registered
            solvers = CFD.list_available_solvers()
            @test length(solvers) > 0
            
            # Check for expected solvers
            solver_names = [solver[:name] for solver in solvers]
            @test :icoFoam in solver_names
            @test :simpleFoam in solver_names
            
            println("    ✅ Found $(length(solvers)) registered solvers")
            println("    ✅ Available solvers: $(solver_names)")
        end
    end
    
    @testset "Test Case Validation" begin
        
        @testset "Complete Test Case" begin
            println("  🔍 Validating test case structure...")
            
            test_case = "test/fixtures/complete_test"
            
            # Check if test case exists and is valid
            if isdir(test_case)
                @test isdir(joinpath(test_case, "0"))
                @test isdir(joinpath(test_case, "constant"))
                @test isdir(joinpath(test_case, "system"))
                
                println("    ✅ Test case structure is valid")
            else
                @test_skip "Test case directory not found: $test_case"
                println("    ⚠️  Test case not found, skipping")
            end
        end
    end
    
    @testset "API Functionality" begin
        
        @testset "Module Loading" begin
            println("  🔍 Testing module loading...")
            
            # Test that main modules are accessible
            @test isdefined(CFD, :solve)
            @test isdefined(CFD, :list_available_solvers)
            
            # Test that submodules are loaded
            modules_to_check = [:Physics, :Numerics, :Solvers]
            for mod in modules_to_check
                if isdefined(CFD, mod)
                    @test getfield(CFD, mod) isa Module
                    println("    ✅ Module $mod loaded")
                else
                    println("    ⚠️  Module $mod not found")
                end
            end
        end
        
        @testset "Solver Interface" begin
            println("  🔍 Testing solver interface...")
            
            # Test solver listing
            solvers = CFD.list_available_solvers()
            @test isa(solvers, Vector)
            
            # Test each solver has required fields
            for solver in solvers
                @test haskey(solver, :name)
                @test haskey(solver, :description)
            end
            
            println("    ✅ Solver interface working")
        end
    end
    
    @testset "Error Handling" begin
        
        @testset "Invalid Solver" begin
            println("  🔍 Testing error handling for invalid solver...")
            
            # Test with non-existent solver
            @test_throws Exception CFD.solve(
                "test/fixtures/complete_test",
                solver=:nonExistentSolver
            )
            
            println("    ✅ Invalid solver properly rejected")
        end
        
        @testset "Invalid Case" begin
            println("  🔍 Testing error handling for invalid case...")
            
            # Test with non-existent case
            @test_throws Exception CFD.solve(
                "non/existent/case",
                solver=:icoFoam
            )
            
            println("    ✅ Invalid case properly rejected")
        end
    end
end

println("📋 Simple CFD.jl Validation Complete")
println("   ✅ Basic solver functionality tested")
println("   ✅ API interface validated")
println("   ✅ Error handling confirmed")
println("   🎯 Ready for more advanced validation tests")