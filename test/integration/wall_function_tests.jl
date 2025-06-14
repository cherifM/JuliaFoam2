"""
Comprehensive Wall Function Tests for CFD.jl

Tests the wall function implementations including y+ calculations,
velocity profiles, and integration with turbulence models.
"""

using Test
using LinearAlgebra
using CFD
using CFD.CFDCore
using CFD.Physics
using CFD.Physics.WallFunctions

# Test utilities
include("../framework/TestFramework.jl")
include("../framework/TestUtilities.jl")
include("../framework/MockObjects.jl")

@testset "Comprehensive Wall Function Tests" begin
    
    @testset "Wall Function Types and Construction" begin
        # Test StandardWallFunction
        std_wf = StandardWallFunction()
        @test std_wf.κ ≈ 0.41
        @test std_wf.E ≈ 9.8
        @test std_wf.y_plus_lam ≈ 11.05
        
        # Test custom parameters
        custom_std = StandardWallFunction(κ=0.42, E=9.5, y_plus_lam=11.0)
        @test custom_std.κ ≈ 0.42
        @test custom_std.E ≈ 9.5
        
        # Test EnhancedWallTreatment
        enhanced_wf = EnhancedWallTreatment()
        @test enhanced_wf.κ ≈ 0.41
        @test enhanced_wf.A_plus ≈ 70.0
        @test enhanced_wf.y_star_limit ≈ 2.0
        
        # Test LowReynoldsWallTreatment
        lowre_wf = LowReynoldsWallTreatment()
        @test lowre_wf.y_plus_max ≈ 1.0
        
        # Test custom low-Re
        custom_lowre = LowReynoldsWallTreatment(y_plus_max=0.5)
        @test custom_lowre.y_plus_max ≈ 0.5
    end
    
    @testset "Velocity Profile Calculations" begin
        std_wf = StandardWallFunction()
        enhanced_wf = EnhancedWallTreatment()
        lowre_wf = LowReynoldsWallTreatment()
        
        @testset "Viscous Sublayer Region (y+ < 11.05)" begin
            y_plus_values = [0.1, 1.0, 5.0, 10.0]
            
            for y_plus in y_plus_values
                # Standard wall function should give u+ = y+ in viscous sublayer
                u_plus_std = calculate_uplus(std_wf, y_plus)
                @test u_plus_std ≈ y_plus atol=1e-10
                
                # Enhanced wall treatment should also give u+ ≈ y+ for small y+
                u_plus_enh = calculate_uplus(enhanced_wf, y_plus)
                @test u_plus_enh ≈ y_plus atol=0.1
                
                # Low-Re treatment always gives u+ = y+
                u_plus_lowre = calculate_uplus(lowre_wf, y_plus)
                @test u_plus_lowre ≈ y_plus atol=1e-10
            end
        end
        
        @testset "Log Law Region (y+ > 11.05)" begin
            y_plus_values = [20.0, 50.0, 100.0, 500.0, 1000.0]
            
            for y_plus in y_plus_values
                # Standard wall function should follow log law
                u_plus_std = calculate_uplus(std_wf, y_plus)
                u_plus_theory = (1.0 / 0.41) * log(9.8 * y_plus)
                @test u_plus_std ≈ u_plus_theory atol=1e-10
                
                # Enhanced treatment should approach log law for large y+
                u_plus_enh = calculate_uplus(enhanced_wf, y_plus)
                @test abs(u_plus_enh - u_plus_theory) < 0.5  # Some deviation expected
                
                # Verify monotonic increase
                @test u_plus_std > 0
                @test u_plus_enh > 0
            end
        end
        
        @testset "Transition Region Continuity" begin
            # Test continuity at y+ = 11.05
            y_plus_transition = 11.05
            
            u_plus_before = calculate_uplus(std_wf, y_plus_transition - 1e-6)
            u_plus_after = calculate_uplus(std_wf, y_plus_transition + 1e-6)
            
            # Should be continuous (though may have discontinuous derivative)
            @test abs(u_plus_before - u_plus_after) < 0.1
            
            # Enhanced treatment should be smoother
            u_plus_enh_before = calculate_uplus(enhanced_wf, 2.0 - 1e-6)
            u_plus_enh_after = calculate_uplus(enhanced_wf, 2.0 + 1e-6)
            @test abs(u_plus_enh_before - u_plus_enh_after) < 0.01
        end
    end
    
    @testset "Wall Function Profile Utilities" begin
        @testset "Log Law Profile" begin
            y_plus_range = [30.0, 50.0, 100.0, 300.0, 1000.0]
            u_plus_profile = log_law_profile(y_plus_range)
            
            # Verify correct log law calculation
            for (i, y_plus) in enumerate(y_plus_range)
                expected = (1.0 / 0.41) * log(9.8 * y_plus)
                @test u_plus_profile[i] ≈ expected atol=1e-10
            end
            
            # Test monotonic increase
            @test all(diff(u_plus_profile) .> 0)
        end
        
        @testset "Viscous Sublayer Profile" begin
            y_plus_range = [0.1, 1.0, 3.0, 5.0, 10.0]
            u_plus_profile = viscous_sublayer_profile(y_plus_range)
            
            # Should be exactly u+ = y+
            @test u_plus_profile ≈ y_plus_range atol=1e-15
        end
        
        @testset "Buffer Layer Profile" begin
            y_plus_range = collect(1.0:1.0:50.0)
            u_plus_profile = buffer_layer_profile(y_plus_range)
            
            # Test regions
            @test u_plus_profile[5] ≈ 5.0 atol=1e-10  # y+ = 5, should be viscous
            @test u_plus_profile[30] ≈ (1.0/0.41) * log(9.8 * 30.0) atol=0.1  # y+ = 30, should be log
            
            # Test monotonic increase
            @test all(diff(u_plus_profile) .> 0)
            
            # Test smoothness in buffer region
            buffer_indices = 6:29  # y+ = 6 to 29
            derivatives = diff(u_plus_profile[buffer_indices])
            @test all(derivatives .> 0)  # Positive derivative
            @test maximum(abs.(diff(derivatives))) < 0.1  # Smooth second derivative
        end
    end
    
    @testset "Y-Plus Calculation" begin
        # Create a simple 2D mesh with wall boundary
        mesh = create_test_mesh_2d_with_walls()
        
        # Create velocity field with known profile
        U = VectorField("U", mesh, 3)
        for (i, cell) in enumerate(mesh.cells)
            # Simple shear flow: u varies linearly from wall
            y_coord = cell.center[2]  # Assuming wall at y=0
            u_velocity = y_coord * 10.0  # Linear profile
            U.values[1, i] = u_velocity
            U.values[2, i] = 0.0
            U.values[3, i] = 0.0
        end
        
        ν = 1e-5  # Kinematic viscosity
        wall_patches = ["wall"]
        
        # Calculate y+
        y_plus, wall_cells = calculate_yplus(mesh, U, ν, wall_patches)
        
        # Verify results
        @test length(wall_cells) > 0  # Should find wall cells
        @test all(y_plus[wall_cells] .> 0)  # y+ should be positive
        @test all(isfinite.(y_plus))  # No infinite or NaN values
        
        # Test that y+ increases with distance from wall (for this simple case)
        wall_y_plus = y_plus[wall_cells]
        @test maximum(wall_y_plus) > minimum(wall_y_plus)  # Some variation expected
    end
    
    @testset "Wall Shear Stress Calculation" begin
        mesh = create_test_mesh_2d_with_walls()
        std_wf = StandardWallFunction()
        
        # Create velocity field
        U = VectorField("U", mesh, 3)
        for (i, cell) in enumerate(mesh.cells)
            U.values[1, i] = 5.0  # Constant velocity for simplicity
            U.values[2, i] = 0.0
            U.values[3, i] = 0.0
        end
        
        ν = 1e-5
        wall_patches = ["wall"]
        
        # Calculate wall shear stress
        tau_wall = wall_shear_stress(std_wf, mesh, U, ν, wall_patches)
        
        # Verify results
        @test all(tau_wall .≥ 0)  # Shear stress should be non-negative
        @test any(tau_wall .> 0)  # At least some non-zero values
        @test all(isfinite.(tau_wall))  # No infinite or NaN values
        
        # Test with different wall functions
        enhanced_wf = EnhancedWallTreatment()
        tau_wall_enh = wall_shear_stress(enhanced_wf, mesh, U, ν, wall_patches)
        @test all(isfinite.(tau_wall_enh))
        
        lowre_wf = LowReynoldsWallTreatment()
        tau_wall_lowre = wall_shear_stress(lowre_wf, mesh, U, ν, wall_patches)
        @test all(isfinite.(tau_wall_lowre))
    end
    
    @testset "Wall Function Source Terms" begin
        mesh = create_test_mesh_2d_with_walls()
        std_wf = StandardWallFunction()
        
        # Create k and ε fields
        k = ScalarField("k", mesh)
        ε = ScalarField("epsilon", mesh)
        
        # Initialize with reasonable turbulence values
        for i in 1:length(mesh.cells)
            k.values[i] = 0.1  # m²/s²
            ε.values[i] = 0.01  # m²/s³
        end
        
        ν = 1e-5
        wall_patches = ["wall"]
        
        # Calculate source terms
        Sk_wall, Sε_wall = wall_function_source_terms(std_wf, mesh, k, ε, ν, wall_patches)
        
        # Verify results
        @test length(Sk_wall) == length(mesh.cells)
        @test length(Sε_wall) == length(mesh.cells)
        @test all(isfinite.(Sk_wall))
        @test all(isfinite.(Sε_wall))
        
        # Test with different wall functions
        enhanced_wf = EnhancedWallTreatment()
        Sk_enh, Sε_enh = wall_function_source_terms(enhanced_wf, mesh, k, ε, ν, wall_patches)
        @test all(isfinite.(Sk_enh))
        @test all(isfinite.(Sε_enh))
        
        lowre_wf = LowReynoldsWallTreatment()
        Sk_lowre, Sε_lowre = wall_function_source_terms(lowre_wf, mesh, k, ε, ν, wall_patches)
        # Low-Re should have zero source terms (handled by boundary conditions)
        @test all(Sk_lowre .≈ 0.0)
        @test all(Sε_lowre .≈ 0.0)
    end
    
    @testset "Wall Function Application" begin
        mesh = create_test_mesh_2d_with_walls()
        std_wf = StandardWallFunction()
        
        # Create fields
        U = VectorField("U", mesh, 3)
        k = ScalarField("k", mesh)
        ε = ScalarField("epsilon", mesh)
        
        # Initialize fields
        for i in 1:length(mesh.cells)
            U.values[1, i] = 5.0
            U.values[2, i] = 0.0
            U.values[3, i] = 0.0
            k.values[i] = 0.1
            ε.values[i] = 0.01
        end
        
        # Store original values for comparison
        k_original = copy(k.values)
        ε_original = copy(ε.values)
        
        ν = 1e-5
        wall_patches = ["wall"]
        
        # Apply wall function
        apply_wall_function!(std_wf, mesh, U, k, ε, ν, wall_patches)
        
        # Verify that wall-adjacent cells have been modified
        y_plus, wall_cells = calculate_yplus(mesh, U, ν, wall_patches)
        
        for cell_idx in wall_cells
            if y_plus[cell_idx] > std_wf.y_plus_lam
                # Wall function should have been applied
                @test k.values[cell_idx] != k_original[cell_idx] || ε.values[cell_idx] != ε_original[cell_idx]
                @test k.values[cell_idx] > 0
                @test ε.values[cell_idx] > 0
            end
        end
        
        # Test all values remain finite and positive
        @test all(k.values .> 0)
        @test all(ε.values .> 0)
        @test all(isfinite.(k.values))
        @test all(isfinite.(ε.values))
    end
    
    @testset "Wall Function Physics Validation" begin
        @testset "Von Karman Constant Consistency" begin
            std_wf = StandardWallFunction()
            
            # Test that log law gives correct slope
            y_plus_1 = 100.0
            y_plus_2 = 1000.0
            
            u_plus_1 = calculate_uplus(std_wf, y_plus_1)
            u_plus_2 = calculate_uplus(std_wf, y_plus_2)
            
            # Slope should be 1/κ
            slope = (u_plus_2 - u_plus_1) / log(y_plus_2 / y_plus_1)
            @test slope ≈ (1.0 / std_wf.κ) atol=1e-10
        end
        
        @testset "Wall Function Constants Validation" begin
            # Test various combinations of κ and E values
            κ_values = [0.35, 0.40, 0.41, 0.42, 0.45]
            E_values = [8.0, 9.0, 9.8, 10.0, 11.0]
            
            for κ in κ_values, E in E_values
                wf = StandardWallFunction(κ=κ, E=E)
                
                # Test that log law is consistent
                y_plus = 100.0
                u_plus = calculate_uplus(wf, y_plus)
                expected = (1.0 / κ) * log(E * y_plus)
                @test u_plus ≈ expected atol=1e-12
                
                # Test that profile is monotonic
                y_plus_range = [50.0, 100.0, 200.0, 500.0]
                u_plus_range = [calculate_uplus(wf, yp) for yp in y_plus_range]
                @test all(diff(u_plus_range) .> 0)
            end
        end
        
        @testset "Enhanced Wall Treatment Smoothness" begin
            enhanced_wf = EnhancedWallTreatment()
            
            # Test smoothness across transition region
            y_plus_range = collect(0.1:0.1:10.0)
            u_plus_values = [calculate_uplus(enhanced_wf, yp) for yp in y_plus_range]
            
            # Check monotonic increase
            @test all(diff(u_plus_values) .> 0)
            
            # Check that derivatives don't have large jumps
            derivatives = diff(u_plus_values) ./ diff(y_plus_range)
            @test maximum(abs.(diff(derivatives))) < 0.5  # Smooth derivative
        end
    end
    
    @testset "Performance and Robustness" begin
        @testset "Edge Cases" begin
            std_wf = StandardWallFunction()
            
            # Test very small y+ values
            u_plus_small = calculate_uplus(std_wf, 1e-6)
            @test u_plus_small ≈ 1e-6 atol=1e-15
            
            # Test very large y+ values
            u_plus_large = calculate_uplus(std_wf, 1e6)
            @test isfinite(u_plus_large)
            @test u_plus_large > 0
            
            # Test y+ = 0 (should not crash)
            u_plus_zero = calculate_uplus(std_wf, 0.0)
            @test u_plus_zero ≈ 0.0 atol=1e-15
        end
        
        @testset "Performance Timing" begin
            std_wf = StandardWallFunction()
            
            # Test calculation performance
            y_plus_range = collect(0.1:0.1:1000.0)
            
            @timed_test "Standard wall function calculation" 0.01 begin
                for y_plus in y_plus_range
                    calculate_uplus(std_wf, y_plus)
                end
            end
            
            enhanced_wf = EnhancedWallTreatment()
            @timed_test "Enhanced wall treatment calculation" 0.01 begin
                for y_plus in y_plus_range
                    calculate_uplus(enhanced_wf, y_plus)
                end
            end
        end
        
        @testset "Memory Efficiency" begin
            # Test that wall function calculations don't allocate excessive memory
            std_wf = StandardWallFunction()
            
            # Large array test
            y_plus_array = collect(1.0:1.0:10000.0)
            
            # This should be efficient (vectorized operations)
            @timed_test "Large array wall function" 0.1 begin
                u_plus_array = [calculate_uplus(std_wf, yp) for yp in y_plus_array]
                @test length(u_plus_array) == length(y_plus_array)
                @test all(isfinite.(u_plus_array))
            end
        end
    end
end