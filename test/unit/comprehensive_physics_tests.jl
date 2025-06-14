# Comprehensive Unit Tests for Physics Module
# Using the CFD.jl Testing Framework

using Test
using CFD
using CFD.CFDCore
using CFD.Physics
using CFD.Numerics
using StaticArrays
using LinearAlgebra

# Import our testing framework
include("../framework/TestFramework.jl")
include("../framework/TestUtilities.jl")
include("../framework/MockObjects.jl")
include("../framework/TestData.jl")

using .TestFramework
using .TestUtilities
using .MockObjects
using .TestData

# Import the fvm module for FvMatrix type
const fvm = CFD.Numerics.fvm

@testset "Comprehensive Physics Tests" begin
    
    @testset "Flow Model Validation" begin
        
        @testset "Incompressible Flow Model" begin
            # Test various fluid properties
            water = Incompressible(998.0, 1.004e-6)  # Water at 20°C
            air = Incompressible(1.225, 1.48e-5)    # Air at sea level
            oil = Incompressible(850.0, 5e-5)       # Heavy oil
            
            @test water.ρ ≈ 998.0
            @test water.ν ≈ 1.004e-6
            @test air.ρ ≈ 1.225
            @test air.ν ≈ 1.48e-5
            
            # Test Reynolds number calculation
            U_ref = 1.0  # m/s
            L_ref = 0.1  # m
            Re_water = U_ref * L_ref / water.ν
            Re_air = U_ref * L_ref / air.ν
            
            @test Re_water > Re_air  # Water should have higher Re due to lower viscosity
            @test Re_water ≈ 99601.6 rtol=1e-3
        end
        
        @testset "Compressible Flow Model" begin
            # Test ideal gas properties
            air_ideal = Compressible(1.4, 287.0, 0.71)    # Air
            helium = Compressible(1.67, 2077.0, 0.7)      # Helium
            steam = Compressible(1.33, 461.5, 0.9)        # Steam
            
            @test air_ideal.γ ≈ 1.4
            @test air_ideal.R ≈ 287.0
            @test air_ideal.Pr ≈ 0.71
            
            # Test speed of sound calculation: a = √(γRT)
            T = 288.15  # K (15°C)
            a_air = sqrt(air_ideal.γ * air_ideal.R * T)
            @test a_air ≈ 340.3 rtol=1e-2  # Speed of sound in air
            
            a_helium = sqrt(helium.γ * helium.R * T)
            @test a_helium > a_air  # Helium should have higher speed of sound
        end
        
        @testset "Mach Number and Compressibility Effects" begin
            air = Compressible(1.4, 287.0, 0.71)
            T = 288.15  # K
            a = sqrt(air.γ * air.R * T)
            
            # Test different flow regimes
            U_subsonic = 100.0  # m/s
            U_transonic = 300.0  # m/s
            U_supersonic = 500.0  # m/s
            
            Ma_subsonic = U_subsonic / a
            Ma_transonic = U_transonic / a
            Ma_supersonic = U_supersonic / a
            
            @test Ma_subsonic < 0.8     # Subsonic
            @test 0.8 <= Ma_transonic <= 1.2  # Transonic
            @test Ma_supersonic > 1.2   # Supersonic
        end
    end
    
    @testset "Turbulence Model Comprehensive Testing" begin
        
        @testset "k-ε Model Constants and Validation" begin
            ke_model = kEpsilon()
            
            # Test standard k-ε constants
            @test_approximately(ke_model.Cμ, 0.09, rtol=1e-10)
            @test_approximately(ke_model.C1ε, 1.44, rtol=1e-10)
            @test_approximately(ke_model.C2ε, 1.92, rtol=1e-10)
            @test_approximately(ke_model.σk, 1.0, rtol=1e-10)
            @test_approximately(ke_model.σε, 1.3, rtol=1e-10)
            
            # Test realizability constraints
            @test ke_model.Cμ > 0.0
            @test ke_model.C1ε > 0.0
            @test ke_model.C2ε > ke_model.C1ε  # For stability
            @test ke_model.σk > 0.0
            @test ke_model.σε > 0.0
        end
        
        @testset "k-ω SST Model Properties" begin
            komega_model = kOmegaSST()
            @test typeof(komega_model) == kOmegaSST
            
            # Test that it's properly categorized as turbulence model
            @test isa(komega_model, AbstractTurbulenceModel)
        end
        
        @testset "Turbulent Viscosity Calculation" begin
            mesh = create_test_mesh(nx=5, ny=5)
            ke_model = kEpsilon()
            
            # Test with physically realistic values
            k_values = [0.1, 1.0, 10.0, 100.0]  # Turbulent kinetic energy [m²/s²]
            ε_values = [0.01, 0.1, 1.0, 10.0]   # Dissipation rate [m²/s³]
            
            for k_val in k_values, ε_val in ε_values
                k_data = [k_val for _ in 1:mesh[:nCells]]
                ε_data = [ε_val for _ in 1:mesh[:nCells]]
                
                k = ScalarField(:k, mesh, k_data, Dict{String, AbstractBoundaryCondition}())
                ε = ScalarField(:epsilon, mesh, ε_data, Dict{String, AbstractBoundaryCondition}())
                
                νt = turbulent_viscosity(ke_model, k, ε)
                
                # Analytical formula: νt = Cμ * k² / ε
                expected_νt = ke_model.Cμ * k_val^2 / ε_val
                
                for νt_val in νt
                    @test_approximately(νt_val, expected_νt, rtol=1e-12)
                    @test νt_val >= 0.0  # Turbulent viscosity must be non-negative
                end
                
                # Test turbulent Reynolds number: Re_t = k²/(νε)
                Re_t = k_val^2 / (1e-6 * ε_val)  # Assuming ν = 1e-6
                if Re_t > 10  # Only for turbulent flow
                    @test νt[1] > 1e-6  # Turbulent viscosity should exceed molecular
                end
            end
        end
        
        @testset "Strain Rate Magnitude Calculation" begin
            mesh = create_test_mesh(nx=4, ny=4)
            
            # Test with various flow patterns
            
            # 1. Pure shear flow: u = y, v = 0
            U_shear = []
            for i in 1:mesh[:nx], j in 1:mesh[:ny]
                y = mesh[:y_centers][j]
                push!(U_shear, SVector(y, 0.0, 0.0))
            end
            U_shear_field = VectorField(:velocity, mesh, U_shear[1:mesh[:nCells]], 
                Dict{String, AbstractBoundaryCondition}())
            
            strain_shear = strain_rate_magnitude(U_shear_field)
            # For pure shear: |S| = |∂u/∂y|/2 = 0.5
            for strain_val in strain_shear
                @test strain_val ≈ 0.5 rtol=0.2  # Allow some numerical error
            end
            
            # 2. Solid body rotation: u = -y, v = x (should have zero strain rate)
            U_rotation = []
            for i in 1:mesh[:nx], j in 1:mesh[:ny]
                x = mesh[:x_centers][i] - 0.5
                y = mesh[:y_centers][j] - 0.5
                push!(U_rotation, SVector(-y, x, 0.0))
            end
            U_rotation_field = VectorField(:velocity, mesh, U_rotation[1:mesh[:nCells]],
                Dict{String, AbstractBoundaryCondition}())
            
            strain_rotation = strain_rate_magnitude(U_rotation_field)
            # Solid body rotation should have minimal strain rate
            for strain_val in strain_rotation
                @test strain_val < 0.1  # Should be close to zero
            end
            
            # 3. Extension flow: u = x, v = -y
            U_extension = []
            for i in 1:mesh[:nx], j in 1:mesh[:ny]
                x = mesh[:x_centers][i] - 0.5
                y = mesh[:y_centers][j] - 0.5
                push!(U_extension, SVector(x, -y, 0.0))
            end
            U_extension_field = VectorField(:velocity, mesh, U_extension[1:mesh[:nCells]],
                Dict{String, AbstractBoundaryCondition}())
            
            strain_extension = strain_rate_magnitude(U_extension_field)
            # Extension flow has significant strain rate
            for strain_val in strain_extension
                @test strain_val > 0.5
            end
        end
        
        @testset "Turbulence Production Term" begin
            mesh = create_test_mesh(nx=3, ny=3)
            ke_model = kEpsilon()
            
            # Create fields with realistic turbulent values
            U_data = [SVector(10.0, 2.0, 0.0) for _ in 1:mesh[:nCells]]  # High velocity
            k_data = [5.0 for _ in 1:mesh[:nCells]]                       # High turbulence
            ε_data = [2.0 for _ in 1:mesh[:nCells]]                       # Reasonable dissipation
            νt = [0.5 for _ in 1:mesh[:nCells]]                          # Turbulent viscosity
            
            U = VectorField(:velocity, mesh, U_data, Dict{String, AbstractBoundaryCondition}())
            k = ScalarField(:k, mesh, k_data, Dict{String, AbstractBoundaryCondition}())
            ε = ScalarField(:epsilon, mesh, ε_data, Dict{String, AbstractBoundaryCondition}())
            
            Pk = production_term(ke_model, U, k, ε, νt)
            
            # Production should be positive in shear flows
            for Pk_val in Pk
                @test Pk_val >= 0.0
                @test isfinite(Pk_val)
            end
            
            # Test with zero velocity (no production)
            U_zero = VectorField(:velocity, mesh, [SVector(0.0, 0.0, 0.0) for _ in 1:mesh[:nCells]],
                Dict{String, AbstractBoundaryCondition}())
            Pk_zero = production_term(ke_model, U_zero, k, ε, νt)
            
            for Pk_val in Pk_zero
                @test_approximately(Pk_val, 0.0, atol=1e-10)
            end
        end
        
        @testset "Turbulence Source Terms" begin
            mesh = create_test_mesh(nx=3, ny=3)
            ke_model = kEpsilon()
            
            U_data = [SVector(5.0, 1.0, 0.0) for _ in 1:mesh[:nCells]]
            k_data = [2.0 for _ in 1:mesh[:nCells]]
            ε_data = [1.0 for _ in 1:mesh[:nCells]]
            νt = [0.36 for _ in 1:mesh[:nCells]]  # Cμ * k²/ε = 0.09 * 4 / 1 = 0.36
            
            U = VectorField(:velocity, mesh, U_data, Dict{String, AbstractBoundaryCondition}())
            k = ScalarField(:k, mesh, k_data, Dict{String, AbstractBoundaryCondition}())
            ε = ScalarField(:epsilon, mesh, ε_data, Dict{String, AbstractBoundaryCondition}())
            
            Sk, Sε = source_terms(ke_model, U, k, ε, νt)
            
            @test length(Sk) == mesh[:nCells]
            @test length(Sε) == mesh[:nCells]
            
            # k-equation source: Sk = Pk - ε (should be finite)
            for i in 1:length(Sk)
                @test isfinite(Sk[i])
            end
            
            # ε-equation source: Sε = C1ε*(Pk*ε/k) - C2ε*(ε²/k)
            for i in 1:length(Sε)
                @test isfinite(Sε[i])
            end
        end
    end
    
    @testset "Heat Transfer and Thermal Models" begin
        
        @testset "Thermal Model Properties" begin
            # Test default thermal model
            thermal_default = ThermalModel()
            @test_approximately(thermal_default.Pr, 0.71, rtol=1e-10)    # Air Prandtl number
            @test_approximately(thermal_default.Prt, 0.9, rtol=1e-10)   # Turbulent Prandtl number
            @test_approximately(thermal_default.β, 0.0, atol=1e-15)     # No buoyancy by default
            @test_approximately(thermal_default.T_ref, 293.15, rtol=1e-10)  # Reference temperature
            
            # Test custom thermal model for different fluids
            thermal_water = ThermalModel(Pr=7.0, β=2.1e-4, T_ref=293.15)
            @test thermal_water.Pr ≈ 7.0
            @test thermal_water.β ≈ 2.1e-4
            
            thermal_air_hot = ThermalModel(β=3.4e-3, T_ref=288.15)  # Air at 15°C
            @test thermal_air_hot.β ≈ 3.4e-3
        end
        
        @testset "Buoyancy Source Term" begin
            mesh = create_test_mesh(nx=4, ny=4)
            
            # Test natural convection setup
            thermal = ThermalModel(β=3e-3, T_ref=293.15)  # Air thermal expansion
            g = SVector(0.0, -9.81, 0.0)  # Gravity vector (downward)
            
            # Hot fluid case (T > T_ref)
            T_hot_data = [323.15 for _ in 1:mesh[:nCells]]  # 50°C
            T_hot = ScalarField(:temperature, mesh, T_hot_data, Dict{String, AbstractBoundaryCondition}())
            
            buoyancy_hot = buoyancy_source(thermal, T_hot, g)
            @test isa(buoyancy_hot, VectorField)
            @test length(buoyancy_hot.data) == mesh[:nCells]
            
            # Hot fluid should experience upward buoyancy
            for buoy_vec in buoyancy_hot.data
                @test buoy_vec[2] > 0.0  # Positive y-component (upward)
                @test buoy_vec[1] ≈ 0.0 atol=1e-15  # No x-component
                @test buoy_vec[3] ≈ 0.0 atol=1e-15  # No z-component
            end
            
            # Cold fluid case (T < T_ref)
            T_cold_data = [273.15 for _ in 1:mesh[:nCells]]  # 0°C
            T_cold = ScalarField(:temperature, mesh, T_cold_data, Dict{String, AbstractBoundaryCondition}())
            
            buoyancy_cold = buoyancy_source(thermal, T_cold, g)
            
            # Cold fluid should experience downward buoyancy
            for buoy_vec in buoyancy_cold.data
                @test buoy_vec[2] < 0.0  # Negative y-component (downward)
            end
            
            # Test magnitude consistency
            dT_hot = T_hot_data[1] - thermal.T_ref
            dT_cold = T_cold_data[1] - thermal.T_ref
            expected_buoy_hot = -thermal.β * dT_hot * g[2]
            expected_buoy_cold = -thermal.β * dT_cold * g[2]
            
            @test_approximately(buoyancy_hot.data[1][2], expected_buoy_hot, rtol=1e-12)
            @test_approximately(buoyancy_cold.data[1][2], expected_buoy_cold, rtol=1e-12)
        end
        
        @testset "Turbulent Thermal Diffusivity" begin
            thermal = ThermalModel(Prt=0.85)  # Custom turbulent Prandtl number
            
            # Test with various turbulent viscosity levels
            νt_values = [1e-6, 1e-5, 1e-4, 1e-3]  # Range of turbulent viscosities
            
            for νt_val in νt_values
                νt = [νt_val]
                αt = turbulent_thermal_diffusivity(thermal, νt)
                
                expected_αt = νt_val / thermal.Prt
                @test_approximately(αt[1], expected_αt, rtol=1e-12)
                @test αt[1] >= 0.0  # Must be non-negative
            end
            
            # Test scaling: higher νt should give higher αt
            νt_low = [1e-6]
            νt_high = [1e-4]
            αt_low = turbulent_thermal_diffusivity(thermal, νt_low)
            αt_high = turbulent_thermal_diffusivity(thermal, νt_high)
            
            @test αt_high[1] > αt_low[1]
        end
    end
    
    @testset "Momentum Equation Assembly" begin
        
        @testset "Laminar Momentum Equation" begin
            mesh = create_test_mesh(nx=4, ny=4)
            model = Incompressible(1000.0, 1e-6)  # Water properties
            
            # Create velocity and pressure fields
            U_data = [SVector(1.0, 0.5, 0.0) for _ in 1:mesh[:nCells]]
            p_data = [1000.0 for _ in 1:mesh[:nCells]]
            
            U_bcs = Dict{String, AbstractBoundaryCondition}(
                "inlet" => DirichletBC((x, y, z, t) -> SVector(1.0, 0.0, 0.0)),
                "outlet" => NeumannBC((x, y, z, t) -> 0.0),
                "walls" => DirichletBC((x, y, z, t) -> SVector(0.0, 0.0, 0.0)),
                "empty" => DirichletBC((x, y, z, t) -> SVector(0.0, 0.0, 0.0))
            )
            p_bcs = Dict{String, AbstractBoundaryCondition}(
                "inlet" => NeumannBC((x, y, z, t) -> 0.0),
                "outlet" => DirichletBC((x, y, z, t) -> 0.0),
                "walls" => NeumannBC((x, y, z, t) -> 0.0),
                "empty" => DirichletBC((x, y, z, t) -> 0.0)
            )
            
            U = VectorField(:velocity, mesh, U_data, U_bcs)
            p = ScalarField(:pressure, mesh, p_data, p_bcs)
            
            dt = 0.01
            U_matrices = momentum_equation(model, U, p, dt)
            
            @test length(U_matrices) == 3  # One matrix per velocity component
            
            for comp in 1:3
                @test typeof(U_matrices[comp]) == fvm.FvMatrix{Float64}
                @test size(U_matrices[comp].A) == (mesh[:nCells], mesh[:nCells])
                @test length(U_matrices[comp].b) == mesh[:nCells]
                
                # Check diagonal dominance (important for stability)
                for i in 1:mesh[:nCells]
                    diag_val = abs(U_matrices[comp].A[i,i])
                    off_diag_sum = sum(abs(U_matrices[comp].A[i,j]) for j in 1:mesh[:nCells] if j != i)
                    @test diag_val >= off_diag_sum * 0.1  # Reasonable diagonal dominance
                end
            end
        end
        
        @testset "Turbulent Momentum Equation" begin
            mesh = create_test_mesh(nx=3, ny=3)
            model = Incompressible(1.225, 1.5e-5)  # Air properties
            
            U_data = [SVector(10.0, 2.0, 0.0) for _ in 1:mesh[:nCells]]
            p_data = [101325.0 for _ in 1:mesh[:nCells]]
            
            U_bcs = Dict{String, AbstractBoundaryCondition}(
                "walls" => DirichletBC((x, y, z, t) -> SVector(0.0, 0.0, 0.0))
            )
            p_bcs = Dict{String, AbstractBoundaryCondition}(
                "walls" => NeumannBC((x, y, z, t) -> 0.0)
            )
            
            U = VectorField(:velocity, mesh, U_data, U_bcs)
            p = ScalarField(:pressure, mesh, p_data, p_bcs)
            
            # Add turbulent viscosity
            νt = [0.01 for _ in 1:mesh[:nCells]]  # Significant turbulent viscosity
            
            dt = 0.001
            U_matrices_turb = momentum_equation(model, U, p, dt; νt=νt)
            U_matrices_lam = momentum_equation(model, U, p, dt)
            
            # Turbulent case should have different (typically larger) coefficients
            for comp in 1:3
                @test typeof(U_matrices_turb[comp]) == fvm.FvMatrix{Float64}
                
                # Turbulent viscosity should affect the diagonal terms
                for i in 1:mesh[:nCells]
                    turb_diag = U_matrices_turb[comp].A[i,i]
                    lam_diag = U_matrices_lam[comp].A[i,i]
                    @test abs(turb_diag) >= abs(lam_diag)  # Turbulence typically increases diffusion
                end
            end
        end
        
        @testset "Pressure Gradient Treatment" begin
            mesh = create_test_mesh(nx=5, ny=5)
            model = Incompressible(1000.0, 1e-6)
            
            # Create pressure field with linear gradient
            p_data = []
            for i in 1:mesh[:nx], j in 1:mesh[:ny]
                x = mesh[:x_centers][i]
                # Linear pressure drop: p = 1000 - 100*x
                push!(p_data, 1000.0 - 100.0 * x)
            end
            
            U_data = [SVector(0.0, 0.0, 0.0) for _ in 1:mesh[:nCells]]
            U_bcs = Dict{String, AbstractBoundaryCondition}()
            p_bcs = Dict{String, AbstractBoundaryCondition}()
            
            U = VectorField(:velocity, mesh, U_data, U_bcs)
            p = ScalarField(:pressure, mesh, p_data[1:mesh[:nCells]], p_bcs)
            
            dt = 0.01
            U_matrices = momentum_equation(model, U, p, dt)
            
            # Check that pressure gradient affects the source term
            # For linear pressure field, gradient should be approximately constant
            x_momentum_matrix = U_matrices[1]
            
            # The source term should reflect the pressure gradient
            @test any(abs.(x_momentum_matrix.b) .> 1e-6)  # Should have non-zero source terms
        end
    end
    
    @testset "Wall Distance Calculation" begin
        
        @testset "Simple Geometry Wall Distance" begin
            mesh = create_test_mesh(nx=6, ny=6)
            y_wall = wall_distance(mesh)
            
            @test length(y_wall) == mesh[:nCells]
            @test all(y_wall .> 0.0)  # All distances should be positive
            
            # For unit square mesh, maximum distance should be reasonable
            @test maximum(y_wall) <= 1.0
            @test minimum(y_wall) >= 0.0
            
            # Test that corner cells have smaller wall distances than center cells
            # (This is a heuristic test for reasonable behavior)
            center_indices = (mesh[:nCells] ÷ 2 - 1):(mesh[:nCells] ÷ 2 + 1)
            if length(center_indices) > 0 && maximum(center_indices) <= length(y_wall)
                center_distances = y_wall[center_indices]
                @test any(center_distances .> minimum(y_wall))
            end
        end
        
        @testset "Wall Distance Scaling" begin
            # Test with different mesh sizes
            mesh_coarse = create_test_mesh(nx=4, ny=4)
            mesh_fine = create_test_mesh(nx=8, ny=8)
            
            y_wall_coarse = wall_distance(mesh_coarse)
            y_wall_fine = wall_distance(mesh_fine)
            
            # Wall distances should scale reasonably with mesh size
            @test maximum(y_wall_coarse) >= maximum(y_wall_fine) * 0.5
            @test minimum(y_wall_coarse) <= minimum(y_wall_fine) * 2.0
        end
    end
    
    @testset "Complete Turbulence Equation System" begin
        
        @testset "k-ε Transport Equations" begin
            mesh = create_test_mesh(nx=4, ny=4)
            ke_model = kEpsilon()
            dt = 0.01
            
            # Create complete field set
            U_data = [SVector(5.0, 1.0, 0.0) for _ in 1:mesh[:nCells]]
            k_data = [1.5 for _ in 1:mesh[:nCells]]      # Turbulent kinetic energy
            ε_data = [0.5 for _ in 1:mesh[:nCells]]      # Dissipation rate
            νt = [0.405 for _ in 1:mesh[:nCells]]        # Turbulent viscosity: Cμ*k²/ε
            
            # Boundary conditions
            U_bcs = Dict{String, AbstractBoundaryCondition}(
                "inlet" => DirichletBC((x, y, z, t) -> SVector(5.0, 0.0, 0.0)),
                "walls" => DirichletBC((x, y, z, t) -> SVector(0.0, 0.0, 0.0)),
                "outlet" => NeumannBC((x, y, z, t) -> 0.0),
                "empty" => DirichletBC((x, y, z, t) -> SVector(0.0, 0.0, 0.0))
            )
            
            k_bcs = Dict{String, AbstractBoundaryCondition}(
                "inlet" => DirichletBC((x, y, z, t) -> 1.5),
                "walls" => DirichletBC((x, y, z, t) -> 1e-10),  # Near-wall value
                "outlet" => NeumannBC((x, y, z, t) -> 0.0),
                "empty" => DirichletBC((x, y, z, t) -> 0.0)
            )
            
            ε_bcs = Dict{String, AbstractBoundaryCondition}(
                "inlet" => DirichletBC((x, y, z, t) -> 0.5),
                "walls" => DirichletBC((x, y, z, t) -> 1e-6),   # Wall function value
                "outlet" => NeumannBC((x, y, z, t) -> 0.0),
                "empty" => DirichletBC((x, y, z, t) -> 0.0)
            )
            
            U = VectorField(:velocity, mesh, U_data, U_bcs)
            k = ScalarField(:k, mesh, k_data, k_bcs)
            ε = ScalarField(:epsilon, mesh, ε_data, ε_bcs)
            
            # Test k-equation
            k_matrix = k_equation(ke_model, U, k, ε, νt, dt)
            @test typeof(k_matrix) == fvm.FvMatrix{Float64}
            @test size(k_matrix.A) == (mesh[:nCells], mesh[:nCells])
            
            # k-equation should be well-conditioned
            cond_k = cond(Matrix(k_matrix.A))
            @test cond_k < 1e10
            
            # Test ε-equation
            ε_matrix = epsilon_equation(ke_model, U, k, ε, νt, dt)
            @test typeof(ε_matrix) == fvm.FvMatrix{Float64}
            @test size(ε_matrix.A) == (mesh[:nCells], mesh[:nCells])
            
            # ε-equation should be well-conditioned
            cond_ε = cond(Matrix(ε_matrix.A))
            @test cond_ε < 1e10
            
            # Test that both equations have reasonable source terms
            @test any(abs.(k_matrix.b) .> 1e-10)  # Should have turbulence production
            @test any(abs.(ε_matrix.b) .> 1e-10)  # Should have dissipation source
        end
        
        @testset "RANS Solution Step Integration" begin
            mesh = create_test_mesh(nx=3, ny=3)
            ke_model = kEpsilon()
            model = Incompressible(1.225, 1.5e-5)
            
            # Initialize fields with reasonable values
            U_data = [SVector(10.0, 0.0, 0.0) for _ in 1:mesh[:nCells]]
            p_data = [101325.0 for _ in 1:mesh[:nCells]]
            k_data = [2.0 for _ in 1:mesh[:nCells]]
            ε_data = [1.0 for _ in 1:mesh[:nCells]]
            
            # Simple boundary conditions
            bcs = Dict{String, AbstractBoundaryCondition}(
                "walls" => DirichletBC((x, y, z, t) -> 0.0)
            )
            
            U = VectorField(:velocity, mesh, U_data, bcs)
            p = ScalarField(:pressure, mesh, p_data, bcs)
            k = ScalarField(:k, mesh, k_data, bcs)
            ε = ScalarField(:epsilon, mesh, ε_data, bcs)
            
            dt = 0.001
            
            # Test RANS solution step
            if hasmethod(solve_rans_step!, Tuple{typeof(ke_model), typeof(model), typeof(U), typeof(p), typeof(k), typeof(ε), Float64})
                result = solve_rans_step!(ke_model, model, U, p, k, ε, dt)
                
                # Should return updated fields or convergence information
                @test isa(result, Union{Bool, Dict, NamedTuple})
            end
        end
    end
    
    @testset "Physical Realizability and Bounds" begin
        
        @testset "Turbulence Variable Bounds" begin
            mesh = create_test_mesh(nx=3, ny=3)
            ke_model = kEpsilon()
            
            # Test with edge case values
            k_small = [1e-10 for _ in 1:mesh[:nCells]]
            ε_small = [1e-12 for _ in 1:mesh[:nCells]]
            k_large = [1000.0 for _ in 1:mesh[:nCells]]
            ε_large = [100.0 for _ in 1:mesh[:nCells]]
            
            k_field_small = ScalarField(:k, mesh, k_small, Dict{String, AbstractBoundaryCondition}())
            ε_field_small = ScalarField(:epsilon, mesh, ε_small, Dict{String, AbstractBoundaryCondition}())
            k_field_large = ScalarField(:k, mesh, k_large, Dict{String, AbstractBoundaryCondition}())
            ε_field_large = ScalarField(:epsilon, mesh, ε_large, Dict{String, AbstractBoundaryCondition}())
            
            # Turbulent viscosity should remain bounded
            νt_small = turbulent_viscosity(ke_model, k_field_small, ε_field_small)
            νt_large = turbulent_viscosity(ke_model, k_field_large, ε_field_large)
            
            for νt_val in νt_small
                @test νt_val >= 0.0
                @test isfinite(νt_val)
            end
            
            for νt_val in νt_large
                @test νt_val >= 0.0
                @test isfinite(νt_val)
                @test νt_val < 1e6  # Should not be excessively large
            end
        end
        
        @testset "Energy Conservation in Heat Transfer" begin
            mesh = create_test_mesh(nx=4, ny=4)
            thermal = ThermalModel()
            
            # Test energy equation (if available)
            T_data = [300.0 for _ in 1:mesh[:nCells]]
            T_bcs = Dict{String, AbstractBoundaryCondition}(
                "hot_wall" => DirichletBC((x, y, z, t) -> 350.0),
                "cold_wall" => DirichletBC((x, y, z, t) -> 280.0),
                "insulated" => NeumannBC((x, y, z, t) -> 0.0),
                "empty" => DirichletBC((x, y, z, t) -> 0.0)
            )
            T = ScalarField(:temperature, mesh, T_data, T_bcs)
            
            U_data = [SVector(1.0, 0.0, 0.0) for _ in 1:mesh[:nCells]]
            U = VectorField(:velocity, mesh, U_data, Dict{String, AbstractBoundaryCondition}())
            
            if hasmethod(energy_equation, Tuple{typeof(thermal), typeof(U), typeof(T), Float64})
                dt = 0.01
                energy_matrix = energy_equation(thermal, U, T, dt)
                
                @test typeof(energy_matrix) == fvm.FvMatrix{Float64}
                @test size(energy_matrix.A) == (mesh[:nCells], mesh[:nCells])
                
                # Energy equation should preserve positivity for temperature
                @test all(diag(energy_matrix.A) .> 0.0)
            end
        end
    end
    
    @testset "Performance and Scaling Tests" begin
        
        @testset "Large System Performance" begin
            # Test with moderately large mesh
            mesh_large = create_test_mesh(nx=20, ny=20)
            ke_model = kEpsilon()
            
            U_data = [SVector(1.0, 0.0, 0.0) for _ in 1:mesh_large[:nCells]]
            k_data = [1.0 for _ in 1:mesh_large[:nCells]]
            ε_data = [0.1 for _ in 1:mesh_large[:nCells]]
            νt = [0.9 for _ in 1:mesh_large[:nCells]]
            
            U = VectorField(:velocity, mesh_large, U_data, Dict{String, AbstractBoundaryCondition}())
            k = ScalarField(:k, mesh_large, k_data, Dict{String, AbstractBoundaryCondition}())
            ε = ScalarField(:epsilon, mesh_large, ε_data, Dict{String, AbstractBoundaryCondition}())
            
            # Benchmark turbulence calculations
            result_strain = @benchmark_cfd(
                strain_rate_magnitude(U),
                setup = begin
                    mesh_large = create_test_mesh(nx=20, ny=20)
                    U_data = [SVector(1.0, 0.0, 0.0) for _ in 1:mesh_large[:nCells]]
                    U = VectorField(:velocity, mesh_large, U_data, Dict{String, AbstractBoundaryCondition}())
                end
            )
            
            result_viscosity = @benchmark_cfd(
                turbulent_viscosity(ke_model, k, ε),
                setup = begin
                    mesh_large = create_test_mesh(nx=20, ny=20)
                    ke_model = kEpsilon()
                    k_data = [1.0 for _ in 1:mesh_large[:nCells]]
                    ε_data = [0.1 for _ in 1:mesh_large[:nCells]]
                    k = ScalarField(:k, mesh_large, k_data, Dict{String, AbstractBoundaryCondition}())
                    ε = ScalarField(:epsilon, mesh_large, ε_data, Dict{String, AbstractBoundaryCondition}())
                end
            )
            
            @test result_strain.mean_time < 0.1   # Should be reasonably fast
            @test result_viscosity.mean_time < 0.01  # Simple calculation should be very fast
        end
    end
end

println("✅ Comprehensive Physics unit tests completed successfully!")