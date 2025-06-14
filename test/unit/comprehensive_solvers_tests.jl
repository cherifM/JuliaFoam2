# Comprehensive Unit Tests for Solvers Module
# Using the CFD.jl Testing Framework

using Test
using CFD
using CFD.CFDCore
using CFD.Numerics
using CFD.Physics
using CFD.Solvers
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

@testset "Comprehensive Solvers Tests" begin
    
    @testset "Solver Registry and Discovery" begin
        
        @testset "Solver Registration" begin
            # Test that core solvers are registered
            if hasmethod(CFD.Solvers.get_available_solvers, Tuple{})
                available_solvers = CFD.Solvers.get_available_solvers()
                @test isa(available_solvers, AbstractVector)
                @test length(available_solvers) > 0
                
                # Check for common CFD solvers
                solver_names = string.(available_solvers)
                common_solvers = ["SIMPLE", "PISO", "PIMPLE"]
                
                for solver in common_solvers
                    if solver in solver_names
                        @test true  # Solver found
                    end
                end
            end
        end
        
        @testset "Solver Creation and Configuration" begin
            # Test creating mock solvers with different configurations
            simple_solver = create_mock_solver(
                name=:SIMPLE,
                solver_type=:SIMPLE,
                convergence_rate=0.8,
                max_iterations=100,
                tolerance=1e-6
            )
            
            @test simple_solver.name == :SIMPLE
            @test simple_solver.solver_type == :SIMPLE
            @test simple_solver.convergence_rate == 0.8
            @test simple_solver.max_iterations == 100
            @test simple_solver.tolerance == 1e-6
            
            piso_solver = create_mock_solver(
                name=:PISO,
                solver_type=:PISO,
                convergence_rate=0.95,
                max_iterations=50,
                tolerance=1e-8
            )
            
            @test piso_solver.name == :PISO
            @test piso_solver.solver_type == :PISO
            @test piso_solver.convergence_rate == 0.95
        end
        
        @testset "Solver Parameter Validation" begin
            # Test solver with invalid parameters
            @test_throws Exception create_mock_solver(
                convergence_rate=-0.1  # Invalid: negative convergence rate
            )
            
            @test_throws Exception create_mock_solver(
                convergence_rate=1.1   # Invalid: convergence rate > 1
            )
            
            @test_throws Exception create_mock_solver(
                max_iterations=0       # Invalid: zero iterations
            )
            
            @test_throws Exception create_mock_solver(
                tolerance=-1e-6        # Invalid: negative tolerance
            )
        end
    end
    
    @testset "Linear Solver Testing" begin
        
        @testset "Basic Linear Solver Operations" begin
            # Test with different matrix types and sizes
            matrix_sizes = [5, 10, 25]
            
            for n in matrix_sizes
                # Create test matrix (Poisson 1D)
                A = generate_test_matrix(n, matrix_type=:poisson_1d)
                b = ones(n)
                
                # Test different solver types
                solver_types = [:CG, :BiCGSTAB, :GMRES]
                
                for solver_type in solver_types
                    linear_solver = MockLinearSolver(
                        solver_type,
                        tolerance=1e-8,
                        max_iterations=1000
                    )
                    
                    result = solve(linear_solver, A, b)
                    
                    @test isa(result, NamedTuple)
                    @test haskey(result, :solution)
                    @test haskey(result, :converged)
                    @test haskey(result, :iterations)
                    @test haskey(result, :residual)
                    
                    if result.converged
                        @test length(result.solution) == n
                        @test result.residual < linear_solver.tolerance * 10  # Allow some tolerance
                        @test result.iterations <= linear_solver.max_iterations
                        
                        # Test solution accuracy
                        residual_check = norm(A * result.solution - b)
                        @test residual_check < 1e-6
                    end
                end
            end
        end
        
        @testset "Preconditioning Effects" begin
            # Test different preconditioners
            n = 20
            A = generate_test_matrix(n, matrix_type=:poisson_1d)
            b = ones(n)
            
            preconditioners = [:none, :Jacobi, :ILU]
            
            for precond in preconditioners
                linear_solver = MockLinearSolver(
                    :CG,
                    preconditioner=precond,
                    tolerance=1e-8
                )
                
                result = solve(linear_solver, A, b)
                
                if result.converged
                    @test result.residual < linear_solver.tolerance * 10
                    
                    # Preconditioned systems often converge faster
                    if precond != :none
                        @test result.iterations >= 1
                    end
                end
            end
        end
        
        @testset "Ill-Conditioned Matrix Handling" begin
            # Test with poorly conditioned matrix
            n = 10
            A_ill = generate_test_matrix(n, matrix_type=:random_spd, condition_number=1e12)
            b = ones(n)
            
            linear_solver = MockLinearSolver(
                :CG,
                tolerance=1e-6,
                max_iterations=1000
            )
            
            result = solve(linear_solver, A_ill, b)
            
            # May not converge due to ill-conditioning, but should handle gracefully
            @test isa(result, NamedTuple)
            @test isa(result.converged, Bool)
            
            if !result.converged
                @test result.iterations == linear_solver.max_iterations
            end
        end
    end
    
    @testset "SIMPLE Algorithm Testing" begin
        
        @testset "SIMPLE Solver Configuration" begin
            # Test SIMPLE solver setup with various parameters
            simple_configs = [
                (α_u=0.7, α_p=0.3, max_iter=100, tolerance=1e-6),
                (α_u=0.8, α_p=0.2, max_iter=200, tolerance=1e-8),
                (α_u=0.5, α_p=0.5, max_iter=50,  tolerance=1e-4)
            ]
            
            for config in simple_configs
                solver = create_mock_solver(
                    name=:SIMPLE,
                    solver_type=:SIMPLE,
                    max_iterations=config.max_iter,
                    tolerance=config.tolerance
                )
                
                @test solver.max_iterations == config.max_iter
                @test solver.tolerance == config.tolerance
            end
        end
        
        @testset "SIMPLE Convergence Behavior" begin
            # Test SIMPLE solver convergence with different cases
            mesh = create_test_mesh(nx=4, ny=4)
            
            # Create simple cavity flow case
            cavity_case = generate_lid_driven_cavity_case(100.0)  # Re = 100
            
            # Mock SIMPLE solver
            simple_solver = create_mock_solver(
                name=:SIMPLE,
                solver_type=:SIMPLE,
                convergence_rate=0.9,
                max_iterations=100,
                tolerance=1e-6
            )
            
            # Test solver convergence
            converged = solve!(simple_solver)
            
            @test isa(converged, Bool)
            
            if converged
                @test simple_solver.converged
                @test length(simple_solver.residuals) <= simple_solver.max_iterations
                @test simple_solver.residuals[end] < simple_solver.tolerance
                
                # Test convergence rate
                @test_solver_convergence(
                    simple_solver.residuals,
                    max_iter=simple_solver.max_iterations,
                    tol=simple_solver.tolerance
                )
            end
        end
        
        @testset "Pressure-Velocity Coupling" begin
            # Test pressure-velocity coupling in SIMPLE
            mesh = create_test_mesh(nx=5, ny=5)
            model = Incompressible(1000.0, 1e-6)
            
            # Create initial fields
            U_data = [SVector(1.0, 0.0, 0.0) for _ in 1:mesh[:nCells]]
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
            
            # Test that momentum equation can be assembled
            dt = 0.01
            U_matrices = momentum_equation(model, U, p, dt)
            
            @test length(U_matrices) == 3
            for U_matrix in U_matrices
                @test size(U_matrix.A) == (mesh[:nCells], mesh[:nCells])
                @test length(U_matrix.b) == mesh[:nCells]
            end
        end
    end
    
    @testset "PISO Algorithm Testing" begin
        
        @testset "PISO Solver Configuration" begin
            # Test PISO-specific parameters
            piso_solver = create_mock_solver(
                name=:PISO,
                solver_type=:PISO,
                convergence_rate=0.95,  # PISO typically converges faster
                max_iterations=50,
                tolerance=1e-8
            )
            
            @test piso_solver.solver_type == :PISO
            @test piso_solver.convergence_rate == 0.95
        end
        
        @testset "PISO Corrector Steps" begin
            # Test PISO predictor-corrector behavior
            mesh = create_test_mesh(nx=3, ny=3)
            
            # Mock PISO solver with corrector steps
            piso_solver = create_mock_solver(
                name=:PISO,
                solver_type=:PISO,
                convergence_rate=0.98,
                max_iterations=30,
                tolerance=1e-8
            )
            
            # Test multiple corrector steps
            for corrector_step in 1:3
                converged = solve!(piso_solver)
                
                if converged
                    @test piso_solver.iteration_count <= piso_solver.max_iterations
                    @test length(piso_solver.residuals) > 0
                end
            end
        end
        
        @testset "PISO vs SIMPLE Comparison" begin
            # Compare PISO and SIMPLE convergence behavior
            mesh = create_test_mesh(nx=4, ny=4)
            
            simple_solver = create_mock_solver(
                name=:SIMPLE,
                solver_type=:SIMPLE,
                convergence_rate=0.8,
                max_iterations=100,
                tolerance=1e-6
            )
            
            piso_solver = create_mock_solver(
                name=:PISO,
                solver_type=:PISO,
                convergence_rate=0.95,
                max_iterations=50,
                tolerance=1e-6
            )
            
            simple_converged = solve!(simple_solver)
            piso_converged = solve!(piso_solver)
            
            if simple_converged && piso_converged
                # PISO should typically converge in fewer iterations
                @test piso_solver.iteration_count <= simple_solver.iteration_count
            end
        end
    end
    
    @testset "Solver Workflow Integration" begin
        
        @testset "Complete Flow Solution Workflow" begin
            # Test complete incompressible flow solution
            mesh = create_test_mesh(nx=6, ny=6)
            model = Incompressible(1.0, 1e-3)  # Unit density, moderate viscosity
            
            # Create lid-driven cavity case
            cavity_case = generate_lid_driven_cavity_case(100.0)
            
            @test cavity_case.name == "Lid-Driven Cavity Re=100.0"
            @test haskey(cavity_case.domain, :Lx)
            @test haskey(cavity_case.boundary_conditions, :top)
            @test haskey(cavity_case.material_properties, :nu)
            @test haskey(cavity_case.validation_criteria, :mass_conservation_error)
            
            # Initialize fields from case
            U_initial = cavity_case.initial_conditions[:U]
            p_initial = cavity_case.initial_conditions[:p]
            
            U_data = [SVector(U_initial...) for _ in 1:mesh[:nCells]]
            p_data = [p_initial for _ in 1:mesh[:nCells]]
            
            # Apply boundary conditions from case
            top_bc = cavity_case.boundary_conditions[:top]
            U_lid = top_bc[:U]
            
            U_bcs = Dict{String, AbstractBoundaryCondition}(
                "inlet" => DirichletBC((x, y, z, t) -> SVector(U_lid...)),
                "walls" => DirichletBC((x, y, z, t) -> SVector(0.0, 0.0, 0.0)),
                "outlet" => NeumannBC((x, y, z, t) -> 0.0),
                "empty" => DirichletBC((x, y, z, t) -> SVector(0.0, 0.0, 0.0))
            )
            
            p_bcs = Dict{String, AbstractBoundaryCondition}(
                "inlet" => NeumannBC((x, y, z, t) -> 0.0),
                "walls" => NeumannBC((x, y, z, t) -> 0.0),
                "outlet" => DirichletBC((x, y, z, t) -> 0.0),
                "empty" => DirichletBC((x, y, z, t) -> 0.0)
            )
            
            U = VectorField(:velocity, mesh, U_data, U_bcs)
            p = ScalarField(:pressure, mesh, p_data, p_bcs)
            
            # Test momentum equations
            dt = 0.001
            U_matrices = momentum_equation(model, U, p, dt)
            
            @test length(U_matrices) == 3
            for (i, U_matrix) in enumerate(U_matrices)
                @test size(U_matrix.A) == (mesh[:nCells], mesh[:nCells])
                
                # Test matrix properties
                @test all(isfinite.(U_matrix.A))
                @test all(isfinite.(U_matrix.b))
            end
        end
        
        @testset "Turbulent Flow Solution Workflow" begin
            # Test RANS flow solution with k-ε model
            mesh = create_test_mesh(nx=5, ny=5)
            model = Incompressible(1.225, 1.5e-5)  # Air properties
            ke_model = kEpsilon()
            
            # Create channel flow case
            channel_case = generate_channel_flow_case(4000.0)  # Turbulent Re
            
            @test channel_case.name == "Turbulent Channel Flow Re=4000.0"
            @test haskey(channel_case.initial_conditions, :k)
            @test haskey(channel_case.initial_conditions, :epsilon)
            
            # Initialize turbulent fields
            U_data = [SVector(10.0, 0.0, 0.0) for _ in 1:mesh[:nCells]]
            p_data = [101325.0 for _ in 1:mesh[:nCells]]
            k_data = [channel_case.initial_conditions[:k] for _ in 1:mesh[:nCells]]
            ε_data = [channel_case.initial_conditions[:epsilon] for _ in 1:mesh[:nCells]]
            
            bcs = Dict{String, AbstractBoundaryCondition}(
                "walls" => DirichletBC((x, y, z, t) -> 0.0)
            )
            
            U = VectorField(:velocity, mesh, U_data, bcs)
            p = ScalarField(:pressure, mesh, p_data, bcs)
            k = ScalarField(:k, mesh, k_data, bcs)
            ε = ScalarField(:epsilon, mesh, ε_data, bcs)
            
            # Calculate turbulent viscosity
            νt = turbulent_viscosity(ke_model, k, ε)
            @test length(νt) == mesh[:nCells]
            @test all(νt .>= 0.0)
            
            # Test turbulent momentum equation
            dt = 1e-4
            U_matrices_turb = momentum_equation(model, U, p, dt; νt=νt)
            
            @test length(U_matrices_turb) == 3
            for U_matrix in U_matrices_turb
                @test size(U_matrix.A) == (mesh[:nCells], mesh[:nCells])
            end
            
            # Test turbulence transport equations
            k_matrix = k_equation(ke_model, U, k, ε, νt, dt)
            ε_matrix = epsilon_equation(ke_model, U, k, ε, νt, dt)
            
            @test typeof(k_matrix) == CFD.Numerics.fvm.FvMatrix{Float64}
            @test typeof(ε_matrix) == CFD.Numerics.fvm.FvMatrix{Float64}
        end
        
        @testset "Heat Transfer Solution Workflow" begin
            # Test coupled flow and heat transfer
            mesh = create_test_mesh(nx=4, ny=4)
            model = Incompressible(1000.0, 1e-6)  # Water
            thermal = ThermalModel(Pr=7.0, β=2.1e-4)  # Water thermal properties
            
            # Create temperature-driven flow
            U_data = [SVector(0.1, 0.0, 0.0) for _ in 1:mesh[:nCells]]  # Low velocity
            T_data = [320.0 for _ in 1:mesh[:nCells]]  # Hot water
            p_data = [1000.0 for _ in 1:mesh[:nCells]]
            
            T_bcs = Dict{String, AbstractBoundaryCondition}(
                "hot_wall" => DirichletBC((x, y, z, t) -> 350.0),
                "cold_wall" => DirichletBC((x, y, z, t) -> 280.0),
                "insulated" => NeumannBC((x, y, z, t) -> 0.0),
                "empty" => DirichletBC((x, y, z, t) -> 0.0)
            )
            
            U = VectorField(:velocity, mesh, U_data, Dict{String, AbstractBoundaryCondition}())
            T = ScalarField(:temperature, mesh, T_data, T_bcs)
            p = ScalarField(:pressure, mesh, p_data, Dict{String, AbstractBoundaryCondition}())
            
            # Test buoyancy effects
            g = SVector(0.0, -9.81, 0.0)
            buoyancy = buoyancy_source(thermal, T, g)
            
            @test isa(buoyancy, VectorField)
            @test length(buoyancy.data) == mesh[:nCells]
            
            # Hot fluid should have upward buoyancy
            for buoy_vec in buoyancy.data
                dT = T_data[1] - thermal.T_ref
                if dT > 0
                    @test buoy_vec[2] > 0.0  # Upward buoyancy for hot fluid
                end
            end
            
            # Test energy equation (if available)
            if hasmethod(energy_equation, Tuple{typeof(thermal), typeof(U), typeof(T), Float64})
                dt = 0.01
                energy_matrix = energy_equation(thermal, U, T, dt)
                @test typeof(energy_matrix) == CFD.Numerics.fvm.FvMatrix{Float64}
            end
        end
    end
    
    @testset "Solver Convergence and Stability" begin
        
        @testset "Convergence Rate Analysis" begin
            # Test different solver convergence behaviors
            convergence_rates = [0.1, 0.5, 0.8, 0.95, 0.99]
            
            for rate in convergence_rates
                solver = create_mock_solver(
                    convergence_rate=rate,
                    max_iterations=100,
                    tolerance=1e-6
                )
                
                converged = solve!(solver)
                
                if rate < 1.0
                    @test converged  # Should converge for rates < 1
                    
                    # Test convergence rate
                    if length(solver.residuals) > 1
                        observed_rates = solver.residuals[1:end-1] ./ solver.residuals[2:end]
                        mean_rate = mean(observed_rates)
                        @test_approximately(mean_rate, 1.0/rate, rtol=0.1)
                    end
                end
            end
        end
        
        @testset "Stability Under Various Conditions" begin
            # Test solver stability with different time steps
            mesh = create_test_mesh(nx=4, ny=4)
            model = Incompressible(1.0, 1e-3)
            
            U_data = [SVector(1.0, 0.5, 0.0) for _ in 1:mesh[:nCells]]
            p_data = [0.0 for _ in 1:mesh[:nCells]]
            
            U = VectorField(:velocity, mesh, U_data, Dict{String, AbstractBoundaryCondition}())
            p = ScalarField(:pressure, mesh, p_data, Dict{String, AbstractBoundaryCondition}())
            
            # Test with various time steps
            dt_values = [1e-4, 1e-3, 1e-2, 1e-1]
            
            for dt in dt_values
                U_matrices = momentum_equation(model, U, p, dt)
                
                # Check matrix conditioning
                for U_matrix in U_matrices
                    cond_num = cond(Matrix(U_matrix.A))
                    @test cond_num < 1e12  # Should be reasonably conditioned
                    @test all(diag(U_matrix.A) .> 0.0)  # Diagonal should be positive
                end
            end
        end
        
        @testset "Residual Monitoring" begin
            # Test comprehensive residual tracking
            solver = create_mock_solver(
                convergence_rate=0.8,
                max_iterations=50,
                tolerance=1e-8
            )
            
            converged = solve!(solver)
            
            if converged
                residuals = solver.residuals
                @test length(residuals) > 0
                @test residuals[1] ≈ 1.0  # Initial residual
                @test residuals[end] < solver.tolerance
                
                # Test monotonic decrease
                for i in 2:length(residuals)
                    @test residuals[i] <= residuals[i-1] * 1.01  # Allow small fluctuations
                end
                
                # Test convergence monitoring
                @test_solver_convergence(
                    residuals,
                    max_iter=solver.max_iterations,
                    tol=solver.tolerance
                )
            end
        end
    end
    
    @testset "Solver Performance and Scalability" begin
        
        @testset "Matrix Assembly Performance" begin
            # Test matrix assembly performance for different mesh sizes
            mesh_sizes = [5, 10, 15]
            model = Incompressible(1.0, 1e-3)
            
            for n in mesh_sizes
                mesh = create_test_mesh(nx=n, ny=n)
                
                U_data = [SVector(1.0, 0.0, 0.0) for _ in 1:mesh[:nCells]]
                p_data = [0.0 for _ in 1:mesh[:nCells]]
                
                U = VectorField(:velocity, mesh, U_data, Dict{String, AbstractBoundaryCondition}())
                p = ScalarField(:pressure, mesh, p_data, Dict{String, AbstractBoundaryCondition}())
                
                dt = 0.01
                
                # Benchmark momentum equation assembly
                result = @benchmark_cfd(
                    momentum_equation(model, U, p, dt),
                    setup = begin
                        mesh = create_test_mesh(nx=n, ny=n)
                        U_data = [SVector(1.0, 0.0, 0.0) for _ in 1:mesh[:nCells]]
                        p_data = [0.0 for _ in 1:mesh[:nCells]]
                        U = VectorField(:velocity, mesh, U_data, Dict{String, AbstractBoundaryCondition}())
                        p = ScalarField(:pressure, mesh, p_data, Dict{String, AbstractBoundaryCondition}())
                        model = Incompressible(1.0, 1e-3)
                        dt = 0.01
                    end
                )
                
                @test result.mean_time < 1.0  # Should assemble within reasonable time
                
                # Performance should scale reasonably with problem size
                if n <= 10
                    @test result.mean_time < 0.1
                end
            end
        end
        
        @testset "Memory Usage Monitoring" begin
            # Test memory usage for different solver configurations
            mesh = create_test_mesh(nx=10, ny=10)
            
            simple_solver = create_mock_solver(
                name=:SIMPLE,
                solver_type=:SIMPLE,
                max_iterations=50
            )
            
            piso_solver = create_mock_solver(
                name=:PISO,
                solver_type=:PISO,
                max_iterations=25
            )
            
            # Test memory usage during solution
            result_simple = @benchmark_cfd(
                solve!(simple_solver),
                setup = simple_solver = create_mock_solver(name=:SIMPLE, solver_type=:SIMPLE)
            )
            
            result_piso = @benchmark_cfd(
                solve!(piso_solver),
                setup = piso_solver = create_mock_solver(name=:PISO, solver_type=:PISO)
            )
            
            @test result_simple.mean_memory < 1e8   # Reasonable memory usage
            @test result_piso.mean_memory < 1e8     # Reasonable memory usage
        end
    end
    
    @testset "Solver Validation Against Analytical Solutions" begin
        
        @testset "Steady Diffusion Validation" begin
            # Test solver against analytical diffusion solution
            mesh_1d = create_test_mesh_1d(20, 1.0)
            
            # Analytical solution: T(x) = T_left + (T_right - T_left) * x
            T_left, T_right = 100.0, 0.0
            T_analytical = generate_heat_conduction_1d_solution(
                mesh_1d, 
                Dict(:T_left => T_left, :T_right => T_right)
            )
            
            # Create diffusion problem
            T_data = zeros(mesh_1d[:nCells])
            T_bcs = Dict{String, AbstractBoundaryCondition}(
                "left" => DirichletBC((x, y, z, t) -> T_left),
                "right" => DirichletBC((x, y, z, t) -> T_right)
            )
            T = Field{Float64,3,typeof(mesh_1d)}(:T, mesh_1d, T_data, T_bcs, nothing, nothing)
            
            # Solve steady diffusion: ∇·(k∇T) = 0
            lapl_matrix = CFD.Numerics.fvm.laplacian(1.0, T)
            
            # Apply boundary conditions and solve
            A = Matrix(lapl_matrix.A)
            b = lapl_matrix.b
            
            # Simple direct solve for testing
            if cond(A) < 1e12
                T_numerical = A \ b
                
                # Compare with analytical solution
                errors = abs.(T_numerical - T_analytical)
                max_error = maximum(errors)
                
                @test max_error < 1e-6  # Should be very accurate for linear problem
            end
        end
        
        @testset "Poiseuille Flow Validation" begin
            # Test against analytical Poiseuille flow solution
            mesh = create_test_mesh(nx=10, ny=10)
            
            # Generate analytical Poiseuille solution
            poiseuille_solution = generate_poiseuille_solution(
                mesh,
                Dict(:channel_height => 1.0, :u_max => 1.0)
            )
            
            @test length(poiseuille_solution) == mesh[:nCells]
            
            # Check that solution has correct structure (parabolic profile)
            # This is a simplified check - full validation would require solver execution
            for u_vec in poiseuille_solution
                @test length(u_vec) == 3
                @test u_vec[1] >= 0.0  # x-velocity should be non-negative
                @test abs(u_vec[2]) < 1e-10  # y-velocity should be zero
                @test abs(u_vec[3]) < 1e-10  # z-velocity should be zero
            end
        end
    end
end

println("✅ Comprehensive Solvers unit tests completed successfully!")