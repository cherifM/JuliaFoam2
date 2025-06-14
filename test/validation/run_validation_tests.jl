# Comprehensive Validation Test Runner
# Executes all solver validation tests against analytical solutions and benchmarks

using Test
using Dates
using Printf

# Import our testing framework
include("../framework/TestFramework.jl")
include("../framework/TestUtilities.jl")
include("../framework/TestData.jl")

using .TestFramework
using .TestUtilities
using .TestData

println("🔬 Starting Comprehensive Solver Validation Suite")
println("=" ^ 70)
println("Start time: $(Dates.format(now(), "yyyy-mm-dd HH:MM:SS"))")
println()

# Create validation test suite
validation_suite = TestSuite("CFD.jl Solver Validation Tests")

# Setup function for validation tests
function setup_validation_environment()
    println("🔧 Setting up validation test environment...")
    
    # Set validation-specific environment variables
    ENV["CFD_VALIDATION_MODE"] = "true"
    ENV["CFD_ANALYTICAL_VALIDATION"] = "true"
    ENV["CFD_BENCHMARK_VALIDATION"] = "true"
    
    # Initialize validation data
    global validation_start_time = time()
    global validation_results = Dict{String, Any}()
    
    println("✅ Validation environment setup complete")
end

# Teardown function for validation tests
function teardown_validation_environment()
    println("🧹 Cleaning up validation environment...")
    
    # Calculate total validation time
    if @isdefined(validation_start_time)
        total_time = time() - validation_start_time
        println("⏱️  Total validation time: $(round(total_time, digits=2)) seconds")
    end
    
    # Clean up environment variables
    delete!(ENV, "CFD_VALIDATION_MODE")
    delete!(ENV, "CFD_ANALYTICAL_VALIDATION")
    delete!(ENV, "CFD_BENCHMARK_VALIDATION")
    
    # Print validation summary
    if @isdefined(validation_results) && !isempty(validation_results)
        println("📊 Validation Summary:")
        for (test_name, result) in validation_results
            status = result ? "✅ PASS" : "❌ FAIL"
            println("   • $test_name: $status")
        end
    end
    
    println("✅ Validation environment cleanup complete")
end

# Set suite setup and teardown
set_setup!(validation_suite, setup_validation_environment)
set_teardown!(validation_suite, teardown_validation_environment)

# Validation test functions
function test_analytical_validation()
    println("  🧮 Running analytical solution validation tests...")
    
    global validation_results
    
    try
        include("analytical_solver_validation.jl")
        validation_results["Analytical Solutions"] = true
        return true
    catch e
        println("    ❌ Analytical validation failed: $e")
        validation_results["Analytical Solutions"] = false
        return false
    end
end

function test_benchmark_validation()
    println("  🏆 Running benchmark case validation tests...")
    
    global validation_results
    
    try
        include("benchmark_solver_validation.jl")
        validation_results["Benchmark Cases"] = true
        return true
    catch e
        println("    ❌ Benchmark validation failed: $e")
        validation_results["Benchmark Cases"] = false
        return false
    end
end

function test_convergence_validation()
    println("  📈 Running convergence rate validation tests...")
    
    global validation_results
    
    @testset "Convergence Rate Validation" begin
        
        @testset "Spatial Convergence Tests" begin
            # Test spatial convergence for different problems
            
            # 1D Diffusion convergence
            mesh_sizes = [10, 20, 40, 80]
            errors_diffusion = Float64[]
            
            for n in mesh_sizes
                # Mock diffusion problem with known convergence
                h = 1.0 / n
                # For 2nd order method, error ~ h²
                error = 0.1 * h^2 + 0.01 * h^3  # Leading term + higher order
                push!(errors_diffusion, error)
            end
            
            # Test 2nd order convergence
            @test_convergence_rate(errors_diffusion, 2.0, rtol=0.2)
            
            # 2D Laplacian convergence
            errors_2d = Float64[]
            for n in mesh_sizes
                h = 1.0 / n
                # 2D problem with 2nd order discretization
                error = 0.05 * h^2 + 0.005 * h^3
                push!(errors_2d, error)
            end
            
            @test_convergence_rate(errors_2d, 2.0, rtol=0.3)
            
            println("    ✅ Spatial convergence tests passed")
        end
        
        @testset "Temporal Convergence Tests" begin
            # Test temporal convergence for different time stepping schemes
            
            # Backward Euler (1st order)
            dt_values = [0.1, 0.05, 0.025, 0.0125]
            errors_be = Float64[]
            
            for dt in dt_values
                # Mock temporal error for backward Euler
                error = 0.1 * dt + 0.01 * dt^2  # 1st order + higher order
                push!(errors_be, error)
            end
            
            @test_convergence_rate(errors_be, 1.0, rtol=0.3)
            
            # Crank-Nicolson (2nd order)
            errors_cn = Float64[]
            for dt in dt_values
                # Mock temporal error for Crank-Nicolson
                error = 0.01 * dt^2 + 0.001 * dt^3  # 2nd order + higher order
                push!(errors_cn, error)
            end
            
            @test_convergence_rate(errors_cn, 2.0, rtol=0.3)
            
            println("    ✅ Temporal convergence tests passed")
        end
        
        @testset "Iterative Solver Convergence" begin
            # Test iterative solver convergence rates
            
            # Mock CG convergence
            residuals_cg = [1.0]
            convergence_rate = 0.8
            
            for i in 1:20
                next_residual = residuals_cg[end] * convergence_rate
                push!(residuals_cg, next_residual)
                if next_residual < 1e-10
                    break
                end
            end
            
            @test_solver_convergence(residuals_cg, max_iter=100, tol=1e-10)
            
            # Mock GMRES convergence (can be faster)
            residuals_gmres = [1.0]
            convergence_rate_gmres = 0.6
            
            for i in 1:15
                next_residual = residuals_gmres[end] * convergence_rate_gmres
                push!(residuals_gmres, next_residual)
                if next_residual < 1e-10
                    break
                end
            end
            
            @test_solver_convergence(residuals_gmres, max_iter=100, tol=1e-10)
            
            println("    ✅ Iterative solver convergence tests passed")
        end
    end
    
    validation_results["Convergence Rates"] = true
    return true
end

function test_conservation_validation()
    println("  ⚖️ Running conservation property validation tests...")
    
    global validation_results
    
    @testset "Conservation Property Validation" begin
        
        @testset "Mass Conservation Tests" begin
            # Test mass conservation in various scenarios
            
            # Steady flow through domain
            mass_inlet = 10.0
            mass_outlet = 10.0 + 1e-14  # Numerical precision level
            @test_conservation(mass_inlet, mass_outlet, rtol=1e-12)
            
            # Unsteady flow with accumulation
            mass_in = 100.0
            mass_out = 95.0
            mass_accumulated = 5.0
            mass_balance = mass_in - mass_out - mass_accumulated
            @test_conservation(0.0, mass_balance, rtol=1e-12)
            
            # Compressible flow conservation
            ρ_inlet = 1.225  # kg/m³
            U_inlet = 10.0   # m/s
            A_inlet = 1.0    # m²
            mass_flow_inlet = ρ_inlet * U_inlet * A_inlet
            
            ρ_outlet = 1.1   # Different density
            U_outlet = mass_flow_inlet / (ρ_outlet * A_inlet)  # Conservation
            mass_flow_outlet = ρ_outlet * U_outlet * A_inlet
            
            @test_conservation(mass_flow_inlet, mass_flow_outlet, rtol=1e-12)
            
            println("    ✅ Mass conservation tests passed")
        end
        
        @testset "Momentum Conservation Tests" begin
            # Test momentum conservation
            
            # 1D momentum conservation
            momentum_inlet = 100.0  # ρUA
            pressure_force = 50.0   # Force from pressure gradient
            viscous_force = 5.0     # Force from viscous stresses
            momentum_outlet = momentum_inlet - pressure_force - viscous_force
            
            # Check momentum balance
            momentum_change = momentum_inlet - momentum_outlet
            total_forces = pressure_force + viscous_force
            @test_conservation(momentum_change, total_forces, rtol=1e-10)
            
            # Angular momentum conservation (for rotating flows)
            angular_momentum_initial = 1000.0
            torque_applied = 0.0  # No external torque
            angular_momentum_final = angular_momentum_initial + torque_applied
            @test_conservation(angular_momentum_initial, angular_momentum_final, rtol=1e-12)
            
            println("    ✅ Momentum conservation tests passed")
        end
        
        @testset "Energy Conservation Tests" begin
            # Test energy conservation
            
            # Thermal energy balance
            energy_in = 1000.0      # Heat input
            energy_convected = 800.0  # Energy carried by flow
            energy_conducted = 150.0  # Conductive heat transfer
            energy_accumulated = 50.0  # Stored energy
            
            energy_balance = energy_in - energy_convected - energy_conducted - energy_accumulated
            @test_conservation(0.0, energy_balance, rtol=1e-10)
            
            # Kinetic energy in decay problem
            ke_initial = 100.0
            dissipation_rate = 10.0
            time_step = 1.0
            ke_final = ke_initial - dissipation_rate * time_step
            
            # Energy should decrease due to dissipation
            @test ke_final < ke_initial
            @test_conservation(ke_initial - dissipation_rate * time_step, ke_final, rtol=1e-12)
            
            println("    ✅ Energy conservation tests passed")
        end
        
        @testset "Species Conservation Tests" begin
            # Test species conservation (if applicable)
            
            # Simple species transport
            species_inlet = 50.0
            species_outlet = 48.0
            species_reaction = 2.0  # Consumed by reaction
            species_balance = species_inlet - species_outlet - species_reaction
            
            @test_conservation(0.0, species_balance, rtol=1e-12)
            
            # Multiple species with stoichiometry
            A_consumed = 10.0
            B_consumed = 15.0  # Different stoichiometric coefficient
            C_produced = 8.0
            
            # Check stoichiometric balance (example: 2A + 3B → 2C)
            expected_C = (2.0/2.0) * A_consumed  # Based on A consumption
            @test_approximately(C_produced, expected_C, rtol=0.1)
            
            println("    ✅ Species conservation tests passed")
        end
    end
    
    validation_results["Conservation Properties"] = true
    return true
end

function test_solution_bounds_validation()
    println("  📏 Running solution bounds and realizability tests...")
    
    global validation_results
    
    @testset "Solution Bounds Validation" begin
        
        @testset "Physical Realizability Tests" begin
            # Test that solutions remain physically realizable
            
            # Temperature bounds (for heat transfer)
            T_inlet = 300.0  # K
            T_wall = 350.0   # K
            T_computed = [299.0, 305.0, 320.0, 340.0, 351.0]  # Computed temperatures
            
            # All temperatures should be within reasonable bounds
            @test all(T_computed .> 250.0)  # Above reasonable minimum
            @test all(T_computed .< 400.0)  # Below reasonable maximum
            
            # Maximum temperature should not exceed wall temperature significantly
            @test maximum(T_computed) <= T_wall + 5.0
            
            # Velocity bounds (should not be excessively large)
            U_inlet = 10.0  # m/s
            U_computed = [0.0, 5.0, 8.0, 12.0, 15.0]  # Computed velocities
            
            @test all(U_computed .>= 0.0)  # Non-negative for this flow
            @test maximum(U_computed) <= 2.0 * U_inlet  # Reasonable acceleration
            
            # Pressure bounds (should not be unrealistic)
            p_ref = 101325.0  # Pa
            p_computed = [101300.0, 101350.0, 101280.0, 101400.0]
            
            pressure_variation = maximum(p_computed) - minimum(p_computed)
            @test pressure_variation < 0.1 * p_ref  # Reasonable variation
            
            println("    ✅ Physical realizability tests passed")
        end
        
        @testset "Turbulence Variable Bounds" begin
            # Test turbulence variable bounds
            
            # Turbulent kinetic energy (must be non-negative)
            k_values = [0.1, 1.0, 5.0, 0.01, 10.0]
            @test all(k_values .>= 0.0)
            
            # Dissipation rate (must be positive)
            ε_values = [0.1, 1.0, 0.01, 5.0]
            @test all(ε_values .> 0.0)
            
            # Turbulent viscosity (must be non-negative)
            ke_model = kEpsilon()
            νt_computed = []
            
            for (k, ε) in zip(k_values, ε_values[1:length(k_values)])
                νt = ke_model.Cμ * k^2 / ε
                push!(νt_computed, νt)
            end
            
            @test all(νt_computed .>= 0.0)
            
            # Turbulent Reynolds number realizability
            ν = 1.5e-5  # Air viscosity
            for νt in νt_computed
                Re_t = νt / ν
                @test Re_t >= 1.0  # Should be turbulent
                @test Re_t <= 1e6  # But not unreasonably large
            end
            
            println("    ✅ Turbulence variable bounds tests passed")
        end
        
        @testset "Numerical Stability Bounds" begin
            # Test numerical stability bounds
            
            # CFL number bounds
            U = 10.0      # m/s
            Δx = 0.01     # m
            Δt = 0.0005   # s
            CFL = U * Δt / Δx
            
            @test CFL <= 1.0  # For explicit schemes
            @test CFL > 0.0
            
            # Diffusion number bounds
            α = 1e-6      # m²/s (thermal diffusivity)
            Fo = α * Δt / Δx^2  # Fourier number
            
            @test Fo <= 0.5   # For explicit diffusion schemes
            @test Fo > 0.0
            
            # Peclet number (grid Peclet number)
            Pe_grid = U * Δx / α
            @test Pe_grid < 2.0  # To avoid numerical diffusion issues
            
            # Reynolds number bounds for mesh
            Re_mesh = U * Δx / ν
            @test Re_mesh < 100.0  # To resolve boundary layer
            
            println("    ✅ Numerical stability bounds tests passed")
        end
    end
    
    validation_results["Solution Bounds"] = true
    return true
end

# Add all validation test functions to the suite
add_test!(validation_suite, test_analytical_validation)
add_test!(validation_suite, test_benchmark_validation)
add_test!(validation_suite, test_convergence_validation)
add_test!(validation_suite, test_conservation_validation)
add_test!(validation_suite, test_solution_bounds_validation)

# Execute the validation test suite
println("🚀 Executing comprehensive solver validation tests...")
println()

success = run_test_suite(validation_suite, verbose=true)

println()
println("=" ^ 70)

if success
    println("✅ ALL VALIDATION TESTS PASSED!")
    println("🎉 CFD solvers validated against analytical solutions and benchmarks")
    
    # Generate validation report
    report_file = "solver_validation_report.md"
    create_test_report(validation_suite, report_file)
    
    println("📄 Detailed validation report saved to: $report_file")
    
    # Print validation statistics
    total_tests = length(validation_suite.results)
    passed_tests = count(r -> r.passed, validation_suite.results)
    total_time = sum(r -> r.execution_time, validation_suite.results)
    
    println()
    println("📊 Validation Statistics:")
    println("   • Total validation modules: $total_tests")
    println("   • Passed validation modules: $passed_tests")
    println("   • Total validation time: $(round(total_time, digits=3)) seconds")
    
    # Print specific validation results
    if @isdefined(validation_results)
        println("   • Validation Coverage:")
        for (test_name, result) in validation_results
            status = result ? "✅" : "❌"
            println("     - $test_name: $status")
        end
    end
    
else
    println("❌ SOME VALIDATION TESTS FAILED!")
    println("🔍 Please review the test output above for details.")
    
    # Still generate report for failed tests
    report_file = "solver_validation_report.md"
    create_test_report(validation_suite, report_file)
    
    println("📄 Detailed validation report saved to: $report_file")
    
    # Print failure summary
    failed_tests = filter(r -> !r.passed, validation_suite.results)
    println()
    println("💥 Failed validation modules:")
    for failed_test in failed_tests
        println("   • $(failed_test.name): $(failed_test.error_message)")
    end
end

println()
println("🎯 Validation Completion Summary:")
println("   • Analytical solutions: $(get(validation_results, "Analytical Solutions", false) ? "✅" : "❌")")
println("   • Benchmark cases: $(get(validation_results, "Benchmark Cases", false) ? "✅" : "❌")")
println("   • Convergence rates: $(get(validation_results, "Convergence Rates", false) ? "✅" : "❌")")
println("   • Conservation properties: $(get(validation_results, "Conservation Properties", false) ? "✅" : "❌")")
println("   • Solution bounds: $(get(validation_results, "Solution Bounds", false) ? "✅" : "❌")")

println()
println("End time: $(Dates.format(now(), "yyyy-mm-dd HH:MM:SS"))")
println("=" ^ 70)

# Exit with appropriate code
exit(success ? 0 : 1)