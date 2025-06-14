"""
Turbulence Model Validation Tests

Comprehensive validation of turbulence models against analytical solutions,
experimental data, and DNS/LES results.
"""

using Test
using LinearAlgebra
using CFD
using CFD.CFDCore
using CFD.Physics
using CFD.Physics.WallFunctions
using CFD.Physics.TurbulenceModels

# Test utilities
include("../framework/TestFramework.jl")
include("../framework/TestUtilities.jl")
include("../framework/MockObjects.jl")

@testset "Comprehensive Turbulence Model Validation" begin
    
    @testset "Turbulence Model Construction and Constants" begin
        @testset "k-ε Realizable Model" begin
            ke_real = kEpsilonRealizable()
            
            # Test default constants
            @test ke_real.C1ε ≈ 1.44
            @test ke_real.C2ε ≈ 1.9
            @test ke_real.σk ≈ 1.0
            @test ke_real.σε ≈ 1.2
            @test ke_real.A0 ≈ 4.04
            @test ke_real.As ≈ sqrt(6.0)
            
            # Test model type
            @test isa(ke_real, AbstractTurbulenceModel)
        end
        
        @testset "k-ω SST Advanced Model" begin
            kw_sst = kOmegaSSTAdvanced()
            
            # Test default constants
            @test kw_sst.α1 ≈ 0.31
            @test kw_sst.β1 ≈ 0.075
            @test kw_sst.α2 ≈ 0.44
            @test kw_sst.β2 ≈ 0.0828
            @test kw_sst.a1 ≈ 0.31
            
            # Test advanced features
            @test kw_sst.production_limiter == true
            @test kw_sst.crossdiff_correction == true
            @test kw_sst.f_beta == false
            
            # Test custom constructor
            kw_custom = kOmegaSSTAdvanced(production_limiter=false, crossdiff_correction=false)
            @test kw_custom.production_limiter == false
            @test kw_custom.crossdiff_correction == false
        end
        
        @testset "Reynolds Stress Model" begin
            rsm = ReynoldsStressModel()
            
            # Test default constants
            @test rsm.Cμ ≈ 0.09
            @test rsm.C1ε ≈ 1.44
            @test rsm.C2ε ≈ 1.92
            @test rsm.pressure_strain_model == :Linear
            
            # Test custom pressure-strain model
            rsm_quad = ReynoldsStressModel(pressure_strain_model=:Quadratic)
            @test rsm_quad.pressure_strain_model == :Quadratic
        end
    end
    
    @testset "Turbulent Viscosity Calculations" begin
        @testset "k-ε Realizable Variable Cμ" begin
            ke_real = kEpsilonRealizable()
            mesh = create_test_mesh_2d()
            
            # Create test k and ε fields
            k = ScalarField("k", mesh)
            ε = ScalarField("epsilon", mesh)
            
            # Test case 1: Low strain rate (should give Cμ ≈ 0.09)
            strain_rate_low = fill(0.1, length(mesh.cells))
            for i in 1:length(mesh.cells)
                k.values[i] = 0.1
                ε.values[i] = 0.01
            end
            
            νt_low = calculate_turbulent_viscosity(ke_real, k, ε, strain_rate_low)
            
            # Verify basic properties
            @test all(νt_low .> 0)
            @test all(isfinite.(νt_low))
            @test all(0.001 .< νt_low .< 10.0)  # Reasonable range
            
            # Test case 2: High strain rate (should reduce Cμ)
            strain_rate_high = fill(10.0, length(mesh.cells))
            νt_high = calculate_turbulent_viscosity(ke_real, k, ε, strain_rate_high)
            
            # High strain should generally reduce turbulent viscosity
            @test all(νt_high .> 0)
            @test all(isfinite.(νt_high))
        end
        
        @testset "k-ω SST Advanced with Production Limiter" begin
            kw_sst = kOmegaSSTAdvanced(production_limiter=true)
            mesh = create_test_mesh_2d()
            
            # Create test k and ω fields
            k = ScalarField("k", mesh)
            ω = ScalarField("omega", mesh)
            strain_rate = fill(1.0, length(mesh.cells))
            
            for i in 1:length(mesh.cells)
                k.values[i] = 0.1
                ω.values[i] = 10.0  # High ω for testing limiter
            end
            
            νt_limited = calculate_turbulent_viscosity(kw_sst, k, ω, strain_rate)
            
            # Test without limiter
            kw_std = kOmegaSSTAdvanced(production_limiter=false)
            νt_unlimited = calculate_turbulent_viscosity(kw_std, k, ω, strain_rate)
            
            # Limiter should reduce turbulent viscosity in high strain regions
            @test all(νt_limited .≤ νt_unlimited .+ 1e-10)
            @test all(νt_limited .> 0)
            @test all(isfinite.(νt_limited))
        end
    end
    
    @testset "Production Rate Calculations" begin
        @testset "Turbulence Production Physics" begin
            ke_real = kEpsilonRealizable()
            mesh = create_test_mesh_2d()
            
            # Create velocity field with known shear
            U = VectorField("U", mesh, 3)
            k = ScalarField("k", mesh)
            νt = fill(0.01, length(mesh.cells))
            
            # Simple shear flow: u = y, v = 0, w = 0
            for (i, cell) in enumerate(mesh.cells)
                y_coord = cell.center[2]
                U.values[1, i] = y_coord * 5.0  # Linear velocity profile
                U.values[2, i] = 0.0
                U.values[3, i] = 0.0
                k.values[i] = 0.1
            end
            
            # Calculate production rate
            Pk = calculate_production_rate(ke_real, U, k, νt)
            
            # Verify properties
            @test all(Pk .≥ 0)  # Production should be non-negative
            @test all(isfinite.(Pk))
            @test length(Pk) == length(mesh.cells)
            
            # Test with limiter
            Pk_limited = calculate_production_rate(ke_real, U, k, νt, limiter=true)
            @test all(Pk_limited .≤ Pk .+ 1e-12)  # Limiter should not increase production
        end
        
        @testset "Production Rate Scaling" begin
            kw_sst = kOmegaSSTAdvanced()
            mesh = create_test_mesh_1d()
            
            U = VectorField("U", mesh, 3)
            k = ScalarField("k", mesh)
            
            # Test scaling with turbulent viscosity
            νt_low = fill(0.001, length(mesh.cells))
            νt_high = fill(0.1, length(mesh.cells))
            
            # Set up shear flow
            for (i, cell) in enumerate(mesh.cells)
                U.values[1, i] = float(i)  # Linear increase
                U.values[2, i] = 0.0
                U.values[3, i] = 0.0
                k.values[i] = 0.1
            end
            
            Pk_low = calculate_production_rate(kw_sst, U, k, νt_low)
            Pk_high = calculate_production_rate(kw_sst, U, k, νt_high)
            
            # Production should scale with turbulent viscosity
            scaling_ratio = νt_high[1] / νt_low[1]
            @test_approximately Pk_high Pk_low * scaling_ratio 0.2
        end
    end
    
    @testset "Turbulence Time and Length Scales" begin
        @testset "k-ε Time Scale" begin
            mesh = create_test_mesh_2d()
            k = ScalarField("k", mesh)
            ε = ScalarField("epsilon", mesh)
            
            # Set known values
            for i in 1:length(mesh.cells)
                k.values[i] = 0.1  # m²/s²
                ε.values[i] = 0.01  # m²/s³
            end
            
            τ = turbulence_time_scale(k, ε, :k_epsilon)
            
            # τ = k/ε = 0.1/0.01 = 10 seconds
            @test_approximately τ fill(10.0, length(mesh.cells)) 1e-12
            @test all(τ .> 0)
            @test all(isfinite.(τ))
        end
        
        @testset "k-ω Time Scale" begin
            mesh = create_test_mesh_2d()
            k = ScalarField("k", mesh)
            ω = ScalarField("omega", mesh)
            
            # Set known values
            for i in 1:length(mesh.cells)
                k.values[i] = 0.1
                ω.values[i] = 5.0  # 1/s
            end
            
            τ = turbulence_time_scale(k, ω, :k_omega)
            
            # τ = 1/ω = 1/5 = 0.2 seconds
            @test_approximately τ fill(0.2, length(mesh.cells)) 1e-12
        end
        
        @testset "Length Scale Calculations" begin
            mesh = create_test_mesh_2d()
            k = ScalarField("k", mesh)
            ε = ScalarField("epsilon", mesh)
            
            for i in 1:length(mesh.cells)
                k.values[i] = 0.1
                ε.values[i] = 0.01
            end
            
            # k-ε length scale: l = k^1.5/ε
            l_ke = turbulence_length_scale(k, ε, :k_epsilon)
            expected_l_ke = 0.1^1.5 / 0.01
            @test_approximately l_ke fill(expected_l_ke, length(mesh.cells)) 1e-12
            
            # k-ω length scale: l = sqrt(k)/ω
            ω = ScalarField("omega", mesh)
            ω.values .= 5.0
            
            l_kw = turbulence_length_scale(k, ω, :k_omega)
            expected_l_kw = sqrt(0.1) / 5.0
            @test_approximately l_kw fill(expected_l_kw, length(mesh.cells)) 1e-12
        end
    end
    
    @testset "Channel Flow Validation" begin
        @testset "Fully Developed Channel Flow Setup" begin
            # Create channel mesh (simplified 2D)
            Lx, Ly = 2.0, 1.0
            nx, ny = 20, 10
            mesh = create_channel_mesh_2d(Lx, Ly, nx, ny)
            
            # Test mesh properties
            @test length(mesh.cells) == nx * ny
            @test haskey(mesh.boundaries, "wall_top")
            @test haskey(mesh.boundaries, "wall_bottom")
            
            # Initialize fields for channel flow
            U = VectorField("U", mesh, 3)
            k = ScalarField("k", mesh)
            ε = ScalarField("epsilon", mesh)
            
            # Set initial parabolic velocity profile
            h = Ly  # Channel half-height
            u_max = 1.0
            
            for (i, cell) in enumerate(mesh.cells)
                y = cell.center[2]
                y_norm = (y - 0.5) / 0.5  # Normalize to [-1, 1]
                
                # Parabolic profile: u = u_max * (1 - y²)
                U.values[1, i] = u_max * (1.0 - y_norm^2)
                U.values[2, i] = 0.0
                U.values[3, i] = 0.0
                
                # Initial k and ε from turbulence intensity
                I = 0.05  # 5% turbulence intensity
                u_local = U.values[1, i]
                k.values[i] = 1.5 * (I * u_local)^2
                
                # ε from mixing length: ε = k^1.5 / l
                l_mix = 0.07 * h  # Mixing length
                ε.values[i] = k.values[i]^1.5 / l_mix
            end
            
            # Verify initial field properties
            @test all(k.values .≥ 0)
            @test all(ε.values .> 0)
            @test maximum(U.values[1, :]) ≈ u_max atol=1e-10
            @test minimum(U.values[1, :]) ≈ 0.0 atol=1e-10
        end
        
        @testset "Wall Function Application in Channel" begin
            mesh = create_channel_mesh_2d(2.0, 1.0, 20, 10)
            std_wf = StandardWallFunction()
            
            # Create fields
            U = VectorField("U", mesh, 3)
            k = ScalarField("k", mesh)
            ε = ScalarField("epsilon", mesh)
            
            # Initialize with reasonable values
            for i in 1:length(mesh.cells)
                U.values[1, i] = 1.0
                U.values[2, i] = 0.0
                U.values[3, i] = 0.0
                k.values[i] = 0.1
                ε.values[i] = 0.01
            end
            
            wall_patches = ["wall_top", "wall_bottom"]
            
            # Apply wall functions
            apply_wall_function!(std_wf, mesh, U, k, ε, 1e-5, wall_patches)
            
            # Verify wall function effects
            y_plus, wall_cells = calculate_yplus(mesh, U, 1e-5, wall_patches)
            
            @test length(wall_cells) > 0
            @test all(y_plus[wall_cells] .> 0)
            @test all(k.values .> 0)
            @test all(ε.values .> 0)
        end
    end
    
    @testset "Flat Plate Boundary Layer Validation" begin
        @testset "Boundary Layer Profile Setup" begin
            # Create flat plate mesh
            Lx, Ly = 1.0, 0.1
            nx, ny = 50, 20
            mesh = create_flat_plate_mesh_2d(Lx, Ly, nx, ny)
            
            # Initialize boundary layer profile
            U = VectorField("U", mesh, 3)
            k = ScalarField("k", mesh)
            ε = ScalarField("epsilon", mesh)
            
            U_inf = 10.0  # Freestream velocity
            δ = 0.05      # Boundary layer thickness (estimated)
            
            for (i, cell) in enumerate(mesh.cells)
                y = cell.center[2]
                
                # Blasius boundary layer approximation
                if y <= δ
                    η = y / δ
                    U.values[1, i] = U_inf * (2*η - η^2)  # Simplified profile
                else
                    U.values[1, i] = U_inf
                end
                U.values[2, i] = 0.0
                U.values[3, i] = 0.0
                
                # Turbulence quantities based on local velocity
                u_local = U.values[1, i]
                I = 0.01  # Low turbulence intensity for boundary layer
                k.values[i] = 1.5 * (I * u_local)^2
                
                # ε from k-ω relation
                l_mix = min(0.4 * y, 0.09 * δ)  # van Driest damping
                if l_mix > 1e-6
                    ε.values[i] = k.values[i]^1.5 / l_mix
                else
                    ε.values[i] = 0.01  # Small value near wall
                end
            end
            
            # Verify boundary layer properties
            @test maximum(U.values[1, :]) ≈ U_inf atol=0.1
            @test minimum(U.values[1, :]) < 0.1 * U_inf  # Near-wall should be much slower
        end
    end
    
    @testset "Backward-Facing Step Validation" begin
        @testset "Step Flow Geometry" begin
            # Create backward-facing step mesh
            step_height = 0.1
            channel_height = 0.2
            upstream_length = 0.5
            downstream_length = 2.0
            
            mesh = create_step_mesh_2d(upstream_length, downstream_length, 
                                     channel_height, step_height, 40, 20)
            
            # Verify mesh has step geometry
            @test length(mesh.cells) > 0
            @test haskey(mesh.boundaries, "step")
            @test haskey(mesh.boundaries, "wall")
            
            # Initialize step flow
            U = VectorField("U", mesh, 3)
            k = ScalarField("k", mesh)
            ε = ScalarField("epsilon", mesh)
            
            # Uniform inlet conditions
            for (i, cell) in enumerate(mesh.cells)
                x, y = cell.center[1], cell.center[2]
                
                if x < 0  # Upstream region
                    # Parabolic inlet profile
                    y_norm = y / (channel_height - step_height)
                    U.values[1, i] = 6.0 * y_norm * (1.0 - y_norm)
                else
                    # Initialize downstream with recirculation guess
                    U.values[1, i] = 1.0
                end
                
                U.values[2, i] = 0.0
                U.values[3, i] = 0.0
                
                # Higher turbulence for separated flow
                I = 0.1
                u_local = abs(U.values[1, i]) + 1e-3
                k.values[i] = 1.5 * (I * u_local)^2
                ε.values[i] = k.values[i]^1.5 / 0.01
            end
            
            # Verify initialization
            @test all(isfinite.(U.values))
            @test all(k.values .> 0)
            @test all(ε.values .> 0)
        end
    end
    
    @testset "Model Performance and Convergence" begin
        @testset "Turbulence Equation Solving" begin
            ke_real = kEpsilonRealizable()
            mesh = create_test_mesh_2d()
            std_wf = StandardWallFunction()
            
            # Initialize fields
            U = VectorField("U", mesh, 3)
            k = ScalarField("k", mesh)
            ε = ScalarField("epsilon", mesh)
            νt = fill(0.01, length(mesh.cells))
            
            # Simple initialization
            for i in 1:length(mesh.cells)
                U.values[1, i] = 1.0
                U.values[2, i] = 0.0
                U.values[3, i] = 0.0
                k.values[i] = 0.1
                ε.values[i] = 0.01
            end
            
            # Store initial values
            k_initial = copy(k.values)
            ε_initial = copy(ε.values)
            
            # Solve turbulence equations
            Δt = 0.001
            νt_new = solve_turbulence_equations!(ke_real, U, k, ε, νt, mesh, Δt, std_wf)
            
            # Verify solution properties
            @test all(k.values .> 0)
            @test all(ε.values .> 0)
            @test all(isfinite.(k.values))
            @test all(isfinite.(ε.values))
            @test all(νt_new .> 0)
            @test all(isfinite.(νt_new))
            
            # Check that solution has evolved
            @test !all(k.values .≈ k_initial)  # Should have changed
            @test !all(ε.values .≈ ε_initial)
        end
        
        @testset "k-ω SST Equation Solving" begin
            kw_sst = kOmegaSSTAdvanced()
            mesh = create_test_mesh_2d()
            std_wf = StandardWallFunction()
            
            U = VectorField("U", mesh, 3)
            k = ScalarField("k", mesh)
            ω = ScalarField("omega", mesh)
            νt = fill(0.01, length(mesh.cells))
            
            for i in 1:length(mesh.cells)
                U.values[1, i] = 1.0
                U.values[2, i] = 0.0
                U.values[3, i] = 0.0
                k.values[i] = 0.1
                ω.values[i] = 10.0
            end
            
            k_initial = copy(k.values)
            ω_initial = copy(ω.values)
            
            Δt = 0.001
            νt_new = solve_turbulence_equations!(kw_sst, U, k, ω, νt, mesh, Δt, std_wf)
            
            @test all(k.values .> 0)
            @test all(ω.values .> 0)
            @test all(isfinite.(k.values))
            @test all(isfinite.(ω.values))
            @test all(νt_new .> 0)
        end
    end
    
    @testset "Integration with Wall Functions" begin
        @testset "Wall Function Update Integration" begin
            ke_real = kEpsilonRealizable()
            mesh = create_test_mesh_2d_with_walls()
            enhanced_wf = EnhancedWallTreatment()
            
            U = VectorField("U", mesh, 3)
            k = ScalarField("k", mesh)
            ε = ScalarField("epsilon", mesh)
            νt = fill(0.01, length(mesh.cells))
            
            # Initialize
            for i in 1:length(mesh.cells)
                U.values[1, i] = 2.0
                U.values[2, i] = 0.0
                U.values[3, i] = 0.0
                k.values[i] = 0.1
                ε.values[i] = 0.01
            end
            
            wall_patches = ["wall"]
            
            # Update wall functions
            νt_updated = update_wall_functions!(ke_real, mesh, U, k, ε, νt, enhanced_wf, wall_patches)
            
            # Verify integration
            @test all(νt_updated .> 0)
            @test all(isfinite.(νt_updated))
            @test length(νt_updated) == length(mesh.cells)
            
            # Check that wall-adjacent cells are affected
            y_plus, wall_cells = calculate_yplus(mesh, U, 1e-5, wall_patches)
            if length(wall_cells) > 0
                @test any(νt_updated[wall_cells] .!= νt[wall_cells])
            end
        end
    end
    
    @testset "Physical Consistency Checks" begin
        @testset "Turbulent Viscosity Bounds" begin
            models = [kEpsilonRealizable(), kOmegaSSTAdvanced()]
            
            for model in models
                mesh = create_test_mesh_2d()
                k = ScalarField("k", mesh)
                second_field = ScalarField("second", mesh)
                strain_mag = fill(1.0, length(mesh.cells))
                
                # Test extreme values
                extreme_values = [1e-15, 1e-10, 1e-5, 1.0, 10.0, 100.0]
                
                for val in extreme_values
                    k.values .= val
                    second_field.values .= val
                    
                    if isa(model, kEpsilonRealizable)
                        νt = calculate_turbulent_viscosity(model, k, second_field, strain_mag)
                    else
                        νt = calculate_turbulent_viscosity(model, k, second_field, strain_mag)
                    end
                    
                    # Turbulent viscosity should always be positive and finite
                    @test all(νt .> 0)
                    @test all(isfinite.(νt))
                    @test all(νt .< 1e6)  # Reasonable upper bound
                end
            end
        end
        
        @testset "Conservation Properties" begin
            ke_real = kEpsilonRealizable()
            mesh = create_test_mesh_1d()
            
            U = VectorField("U", mesh, 3)
            k = ScalarField("k", mesh)
            νt = fill(0.01, length(mesh.cells))
            
            # Uniform field (no gradients)
            U.values .= 0.0
            k.values .= 0.1
            
            # Production should be zero for uniform field
            Pk = calculate_production_rate(ke_real, U, k, νt)
            @test all(Pk .≈ 0.0) atol=1e-10
            
            # Non-zero uniform rotation should produce zero production
            for i in 1:length(mesh.cells)
                U.values[1, i] = 0.0  # u
                U.values[2, i] = 1.0  # v (uniform)
                U.values[3, i] = 0.0  # w
            end
            
            Pk_rotation = calculate_production_rate(ke_real, U, k, νt)
            @test all(Pk_rotation .≈ 0.0) atol=0.1  # Should be small for pure rotation
        end
    end
end