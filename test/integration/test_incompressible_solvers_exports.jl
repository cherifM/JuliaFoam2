# Test IncompressibleSolvers module integration and exports
# This test verifies that IncompressibleSolvers functions are properly exported and accessible

using Test
using CFD
using CFD.CFDCore
using CFD.Numerics
using LinearAlgebra
using SparseArrays
using StaticArrays

@testset "IncompressibleSolvers Integration Tests" begin
    
    @testset "Export Verification" begin
        @info "Testing IncompressibleSolvers exports..."
        
        # Test that main solver functions are exported from CFD module
        @test isdefined(CFD, :solve_piso_step!)
        @test isdefined(CFD, :solve_simple!)
        @test isdefined(CFD, :PISOSettings)
        @test isdefined(CFD, :SIMPLESettings)
        
        # Test that helper functions are exported
        @test isdefined(CFD, :compute_H_U!)
        @test isdefined(CFD, :compute_face_volumetric_fluxes!)
        
        @info "✅ All IncompressibleSolvers functions are properly exported"
    end
    
    @testset "Function Accessibility" begin
        @info "Testing function accessibility..."
        
        # Test that we can access the functions
        @test typeof(CFD.solve_piso_step!) <: Function
        @test typeof(CFD.solve_simple!) <: Function
        @test typeof(CFD.PISOSettings) <: Type
        @test typeof(CFD.SIMPLESettings) <: Type
        
        @info "✅ All functions are accessible"
    end
    
    @testset "Settings Constructors" begin
        @info "Testing settings constructors..."
        
        # Test PISOSettings constructor
        piso_settings = CFD.PISOSettings()
        @test typeof(piso_settings) == CFD.PISOSettings
        @test hasfield(CFD.PISOSettings, :n_correctors)
        @test hasfield(CFD.PISOSettings, :n_non_orthogonal_correctors)

        # Test SIMPLESettings constructor
        simple_settings = CFD.SIMPLESettings()
        @test typeof(simple_settings) == CFD.SIMPLESettings
        @test hasfield(CFD.SIMPLESettings, :n_non_orthogonal_correctors)
        @test hasfield(CFD.SIMPLESettings, :alpha_u)
        @test hasfield(CFD.SIMPLESettings, :alpha_p)
        
        @info "✅ Settings constructors work correctly"
    end
    
    @testset "Module Integration" begin
        @info "Testing module integration..."
        
        # Test that IncompressibleSolvers module is accessible through Solvers
        @test isdefined(CFD.Solvers, :IncompressibleSolvers)
        
        # Test that functions are accessible through the module path
        @test isdefined(CFD.Solvers.IncompressibleSolvers, :solve_piso_step!)
        @test isdefined(CFD.Solvers.IncompressibleSolvers, :solve_simple!)
        
        @info "✅ Module integration is correct"
    end
end

@info "IncompressibleSolvers integration tests completed successfully!"
