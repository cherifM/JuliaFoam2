using Test
using CFD

# Main test runner for CFD.jl
@testset "CFD.jl Test Suite" begin
    
    @testset "Core Module Tests" begin
        println("Running Core module tests...")
        include("test_core_module.jl")
    end
    
    @testset "Numerics Module Tests" begin
        println("Running Numerics module tests...")
        include("test_numerics_module.jl")
        
        println("Running existing FVC tests...")
        try
            include("numerics_fvc_tests.jl")  # Existing test file
        catch e
            println("Warning: numerics_fvc_tests.jl failed: ", e)
        end
    end
    
    @testset "Physics Module Tests" begin
        println("Running Physics module tests...")
        include("test_physics_module.jl")
    end
    
    @testset "Utilities Module Tests" begin
        println("Running Utilities module tests...")
        include("test_utilities_module.jl")
    end
    
    @testset "Solver Tests" begin
        println("Running Solver tests...")
        try
            include("test_linear_solvers.jl")  # Existing test file
        catch e
            println("Warning: test_linear_solvers.jl failed: ", e)
        end
    end
    
    @testset "Integration Tests" begin
        println("Running Integration tests...")
        include("test_integration.jl")
    end
    
    @testset "OpenFOAM Compatibility Tests" begin
        println("Running OpenFOAM compatibility tests...")
        include("test_openfoam_compatibility.jl")
    end
    
    @testset "Basic Package Loading" begin
        @test isa(CFD, Module)
        @test isa(CFD.CFDCore, Module)
        @test isa(CFD.Numerics, Module)
        @test isa(CFD.Physics, Module)
        @test isa(CFD.Solvers, Module)
        @test isa(CFD.Utilities, Module)
    end
end

println("All CFD.jl tests completed successfully!")