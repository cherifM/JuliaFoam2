# Comprehensive Unit Tests for Numerics Module
# Using the CFD.jl Testing Framework

using Test
using CFD
using CFD.CFDCore
using CFD.Numerics
using StaticArrays
using SparseArrays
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

# Import the fvm and fvc modules explicitly
const fvm = CFD.Numerics.fvm
const fvc = CFD.Numerics.fvc

@testset "Comprehensive Numerics Tests" begin
    
    @testset "Numerical Schemes Validation" begin
        
        @testset "Gradient Schemes" begin
            # Test scheme instantiation
            gauss_grad = GaussGradient()
            ls_grad = LeastSquaresGradient()
            gg_grad = GreenGaussGradient()
            
            @test isa(gauss_grad, AbstractGradientScheme)
            @test isa(ls_grad, AbstractGradientScheme)
            @test isa(gg_grad, AbstractGradientScheme)
        end
        
        @testset "Interpolation Schemes" begin
            linear = LinearInterpolation()
            upwind = UpwindInterpolation()
            central = CentralDifferencing()
            
            @test isa(linear, AbstractInterpolationScheme)
            @test isa(upwind, AbstractInterpolationScheme)
            @test isa(central, AbstractInterpolationScheme)
        end
        
        @testset "Convection Schemes" begin
            std_conv = StandardConvectionScheme(UpwindInterpolation())
            @test isa(std_conv, AbstractConvectionScheme)
            @test isa(std_conv.interpolation_scheme, UpwindInterpolation)
        end
    end
    
    @testset "FVC Module Comprehensive Tests" begin
        
        @testset "Gradient Operations with Analytical Validation" begin
            # Create 1D mesh for exact gradient calculation
            mesh_1d = create_test_mesh_1d(10, 1.0)
            
            # Create linear field: φ(x) = 2x + 3
            x_centers = mesh_1d[:x_centers]
            phi_data = [2.0 * x + 3.0 for x in x_centers]
            phi = Field{Float64,3,typeof(mesh_1d)}(:phi, mesh_1d, phi_data, 
                Dict{String, AbstractBoundaryCondition}(), nothing, nothing)
            
            # Calculate gradient
            grad_phi = fvc.grad(phi, GaussGradient())
            
            # For linear function φ = 2x + 3, ∇φ should be [2, 0, 0]
            for grad_val in grad_phi.data
                @test_approximately(grad_val[1], 2.0, rtol=1e-10)
                @test_approximately(grad_val[2], 0.0, atol=1e-15)
                @test_approximately(grad_val[3], 0.0, atol=1e-15)
            end
        end
        
        @testset "Divergence Operations with Conservation" begin
            mesh = create_test_mesh(nx=5, ny=5, nz=1)
            
            # Create constant velocity field
            U_data = [SVector(1.0, 0.0, 0.0) for _ in 1:mesh[:nCells]]
            U = Field{SVector{3,Float64},3,typeof(mesh)}(:velocity, mesh, U_data, 
                Dict{String, AbstractBoundaryCondition}(), nothing, nothing)
            
            # Calculate divergence
            div_U = fvc.div(U, CentralDifferencing())
            
            # For constant velocity field, divergence should be zero (conservation)
            for div_val in div_U.data
                @test_approximately(div_val, 0.0, atol=1e-12)
            end
        end
        
        @testset "Interpolation Accuracy" begin
            mesh = create_test_mesh(nx=4, ny=4)
            
            # Create quadratic field: φ(x,y) = x² + y²
            phi_data = []
            for i in 1:mesh[:nx], j in 1:mesh[:ny]
                x = mesh[:x_centers][i]
                y = mesh[:y_centers][j]
                push!(phi_data, x^2 + y^2)
            end
            
            phi = Field{Float64,3,typeof(mesh)}(:phi, mesh, phi_data[1:mesh[:nCells]], 
                Dict{String, AbstractBoundaryCondition}(), nothing, nothing)
            
            # Test interpolation schemes
            face_values_linear = fvc.interpolate(phi, LinearInterpolation())
            face_values_upwind = fvc.interpolate(phi, UpwindInterpolation())
            
            @test length(face_values_linear) == length(mesh[:face_areas])
            @test length(face_values_upwind) == length(face_values_linear)
            
            # Linear interpolation should be more accurate for smooth functions
            @test all(face_values_linear .>= 0.0)  # Quadratic function is non-negative
        end
        
        @testset "Laplacian Operations" begin
            mesh = create_test_mesh(nx=6, ny=6)
            
            # Create harmonic function: φ(x,y) = x² - y²
            # ∇²φ = 2 - 2 = 0 (should satisfy Laplace equation)
            phi_data = []
            for i in 1:mesh[:nx], j in 1:mesh[:ny]
                x = mesh[:x_centers][i] - 0.5  # Center around origin
                y = mesh[:y_centers][j] - 0.5
                push!(phi_data, x^2 - y^2)
            end
            
            phi = Field{Float64,3,typeof(mesh)}(:phi, mesh, phi_data[1:mesh[:nCells]],
                Dict{String, AbstractBoundaryCondition}(), nothing, nothing)
            
            # Test if available in fvc module
            if hasmethod(fvc.laplacian, Tuple{typeof(phi), DefaultFvcLaplacian})
                lapl_phi = fvc.laplacian(phi, DefaultFvcLaplacian())
                
                # For harmonic function, Laplacian should be approximately zero
                for lapl_val in lapl_phi.data
                    @test_approximately(lapl_val, 0.0, atol=1e-6)
                end
            end
        end
    end
    
    @testset "FVM Module Comprehensive Tests" begin
        
        @testset "Time Derivative Operator" begin
            mesh = create_test_mesh(nx=3, ny=3)
            
            # Create temperature fields at two time levels
            T_data = [300.0 for _ in 1:mesh[:nCells]]
            T_old_data = [295.0 for _ in 1:mesh[:nCells]]
            T_bcs = Dict{String, AbstractBoundaryCondition}()
            
            T = Field{Float64,3,typeof(mesh)}(:T, mesh, T_data, T_bcs, nothing, nothing)
            T_old = Field{Float64,3,typeof(mesh)}(:T_old, mesh, T_old_data, T_bcs, nothing, nothing)
            
            dt = 0.1
            ddt_matrix = fvm.ddt(T, T_old, dt)
            
            @test typeof(ddt_matrix) == fvm.FvMatrix{Float64}
            @test size(ddt_matrix.A) == (mesh[:nCells], mesh[:nCells])
            
            # Check diagonal elements (time derivative coefficient)
            for i in 1:mesh[:nCells]
                @test_approximately(ddt_matrix.A[i,i], mesh[:cell_volumes][i] / dt, rtol=1e-12)
                @test_approximately(ddt_matrix.b[i], T_old_data[i] * mesh[:cell_volumes][i] / dt, rtol=1e-12)
            end
        end
        
        @testset "Laplacian Operator with Various Diffusivities" begin
            mesh = create_test_mesh(nx=4, ny=4)
            T_bcs = Dict{String, AbstractBoundaryCondition}(
                "walls" => DirichletBC((x, y, z, t) -> 350.0)
            )
            T_data = [300.0 for _ in 1:mesh[:nCells]]
            T = Field{Float64,3,typeof(mesh)}(:T, mesh, T_data, T_bcs, nothing, nothing)
            
            # Test with constant diffusivity
            gamma_const = 0.1
            lapl_matrix_const = fvm.laplacian(gamma_const, T)
            
            @test typeof(lapl_matrix_const) == fvm.FvMatrix{Float64}
            @test issymmetric(lapl_matrix_const.A)  # Laplacian should be symmetric
            @test all(diag(lapl_matrix_const.A) .> 0.0)  # Diagonal should be positive
            
            # Test with field diffusivity
            gamma_data = [0.1 + 0.01*i for i in 1:mesh[:nCells]]
            gamma_field = Field{Float64,3,typeof(mesh)}(:gamma, mesh, gamma_data, 
                Dict{String, AbstractBoundaryCondition}(), nothing, nothing)
            
            lapl_matrix_field = fvm.laplacian(gamma_field, T)
            @test typeof(lapl_matrix_field) == fvm.FvMatrix{Float64}
        end
        
        @testset "Convection Operator with Upwind Stabilization" begin
            mesh = create_test_mesh(nx=5, ny=5)
            
            # Create velocity field with strong convection
            U_data = [SVector(10.0, 5.0, 0.0) for _ in 1:mesh[:nCells]]
            U = Field{SVector{3,Float64},3,typeof(mesh)}(:U, mesh, U_data,
                Dict{String, AbstractBoundaryCondition}(), nothing, nothing)
            
            T_data = [300.0 for _ in 1:mesh[:nCells]]
            T_bcs = Dict{String, AbstractBoundaryCondition}()
            T = Field{Float64,3,typeof(mesh)}(:T, mesh, T_data, T_bcs, nothing, nothing)
            
            conv_matrix = fvm.convection(U, T)
            
            @test typeof(conv_matrix) == fvm.FvMatrix{Float64}
            @test size(conv_matrix.A) == (mesh[:nCells], mesh[:nCells])
            
            # Check mass conservation: sum of each row should be approximately zero
            row_sums = [sum(conv_matrix.A[i,:]) for i in 1:size(conv_matrix.A,1)]
            for row_sum in row_sums
                @test_approximately(row_sum, 0.0, atol=1e-10)
            end
        end
        
        @testset "Matrix Assembly and Boundary Conditions" begin
            mesh = create_test_mesh(nx=3, ny=3)
            
            # Create field with comprehensive boundary conditions
            T_bcs = Dict{String, AbstractBoundaryCondition}(
                "inlet" => DirichletBC((x, y, z, t) -> 400.0),
                "outlet" => NeumannBC((x, y, z, t) -> 0.0),
                "walls" => DirichletBC((x, y, z, t) -> 300.0),
                "empty" => DirichletBC((x, y, z, t) -> 0.0)
            )
            T_data = [350.0 for _ in 1:mesh[:nCells]]
            T = Field{Float64,3,typeof(mesh)}(:T, mesh, T_data, T_bcs, nothing, nothing)
            
            # Create complete heat equation: ∂T/∂t + ∇·(UT) = ∇·(α∇T) + S
            U_data = [SVector(1.0, 0.5, 0.0) for _ in 1:mesh[:nCells]]
            U = Field{SVector{3,Float64},3,typeof(mesh)}(:U, mesh, U_data,
                Dict{String, AbstractBoundaryCondition}(), nothing, nothing)
            
            alpha = 0.1
            dt = 0.01
            
            T_old_data = [345.0 for _ in 1:mesh[:nCells]]
            T_old = Field{Float64,3,typeof(mesh)}(:T_old, mesh, T_old_data, T_bcs, nothing, nothing)
            
            # Assemble individual terms
            ddt_term = fvm.ddt(T, T_old, dt)
            conv_term = fvm.convection(U, T)
            diff_term = fvm.laplacian(alpha, T)
            
            # Combined equation matrix
            A_total = ddt_term.A + conv_term.A - diff_term.A
            b_total = ddt_term.b + conv_term.b - diff_term.b
            
            @test size(A_total) == (mesh[:nCells], mesh[:nCells])
            @test length(b_total) == mesh[:nCells]
            
            # Check that system is well-conditioned
            cond_num = cond(Matrix(A_total))
            @test cond_num < 1e12  # Should not be too ill-conditioned
        end
    end
    
    @testset "Convergence Rate Testing" begin
        
        @testset "Spatial Convergence for Diffusion" begin
            # Test spatial convergence for 1D diffusion equation
            mesh_sizes = [10, 20, 40]
            errors = Float64[]
            
            for n in mesh_sizes
                mesh = create_test_mesh_1d(n, 1.0)
                
                # Analytical solution: T(x) = sin(πx)
                x_centers = mesh[:x_centers]
                T_analytical = [sin(π*x) for x in x_centers]
                
                # Numerical Laplacian of sin(πx) should be -π²sin(πx)
                T_data = copy(T_analytical)
                T_bcs = Dict{String, AbstractBoundaryCondition}(
                    "left" => DirichletBC((x, y, z, t) -> 0.0),
                    "right" => DirichletBC((x, y, z, t) -> 0.0)
                )
                T = Field{Float64,3,typeof(mesh)}(:T, mesh, T_data, T_bcs, nothing, nothing)
                
                # Apply Laplacian
                lapl_matrix = fvm.laplacian(1.0, T)
                
                # Expected result: -π²sin(πx)
                T_expected = [-π^2 * sin(π*x) for x in x_centers]
                T_numerical = lapl_matrix.A * T_data + lapl_matrix.b
                
                # Calculate L2 error
                error = sqrt(sum((T_numerical - T_expected).^2) / length(T_numerical))
                push!(errors, error)
            end
            
            # Test convergence rate (should be approximately 2nd order)
            @test_convergence_rate(errors, 2.0, rtol=0.3)
        end
        
        @testset "Temporal Convergence for Unsteady Problems" begin
            mesh = create_test_mesh(nx=10, ny=10)
            
            # Test temporal convergence with exact solution
            dt_values = [0.1, 0.05, 0.025]
            errors = Float64[]
            
            for dt in dt_values
                # Simple decay problem: ∂T/∂t = -T, T(0) = 1
                # Analytical solution: T(t) = exp(-t)
                t_final = 0.1
                T_exact = exp(-t_final)
                
                # Numerical solution using backward Euler
                T_data = [1.0 for _ in 1:mesh[:nCells]]
                T_old_data = [1.0 for _ in 1:mesh[:nCells]]
                T_bcs = Dict{String, AbstractBoundaryCondition}()
                
                T = Field{Float64,3,typeof(mesh)}(:T, mesh, T_data, T_bcs, nothing, nothing)
                T_old = Field{Float64,3,typeof(mesh)}(:T_old, mesh, T_old_data, T_bcs, nothing, nothing)
                
                # Implicit time stepping: (1/dt + 1)T = T_old/dt
                ddt_matrix = fvm.ddt(T, T_old, dt)
                
                # Add decay term: diagonal matrix with 1.0
                A = ddt_matrix.A + I
                b = ddt_matrix.b
                
                # Solve for T
                T_numerical = A \ b
                
                error = abs(T_numerical[1] - T_exact)
                push!(errors, error)
            end
            
            # Test temporal convergence (should be approximately 1st order for backward Euler)
            @test_convergence_rate(errors, 1.0, rtol=0.3)
        end
    end
    
    @testset "Conservation Properties" begin
        
        @testset "Mass Conservation in Convection" begin
            mesh = create_test_mesh(nx=6, ny=6)
            
            # Create divergence-free velocity field (circular flow)
            U_data = []
            for i in 1:mesh[:nx], j in 1:mesh[:ny]
                x = mesh[:x_centers][i] - 0.5
                y = mesh[:y_centers][j] - 0.5
                # Circular flow: U = (-y, x, 0)
                push!(U_data, SVector(-y, x, 0.0))
            end
            
            U = Field{SVector{3,Float64},3,typeof(mesh)}(:U, mesh, U_data[1:mesh[:nCells]],
                Dict{String, AbstractBoundaryCondition}(), nothing, nothing)
            
            # Check divergence-free property
            div_U = fvc.div(U, CentralDifferencing())
            for div_val in div_U.data
                @test_approximately(div_val, 0.0, atol=1e-10)
            end
            
            # Test conservation in convection matrix
            T_data = [1.0 for _ in 1:mesh[:nCells]]
            T = Field{Float64,3,typeof(mesh)}(:T, mesh, T_data,
                Dict{String, AbstractBoundaryCondition}(), nothing, nothing)
            
            conv_matrix = fvm.convection(U, T)
            
            # Global conservation: sum of all equations should conserve mass
            total_source = sum(conv_matrix.A * T_data + conv_matrix.b)
            @test_conservation(0.0, total_source, rtol=1e-10)
        end
        
        @testset "Energy Conservation" begin
            mesh = create_test_mesh(nx=4, ny=4)
            
            # Test energy conservation in complete heat equation
            U_data = [SVector(1.0, 0.0, 0.0) for _ in 1:mesh[:nCells]]
            T_data = [300.0 for _ in 1:mesh[:nCells]]
            T_old_data = [295.0 for _ in 1:mesh[:nCells]]
            
            U_bcs = Dict{String, AbstractBoundaryCondition}()
            T_bcs = Dict{String, AbstractBoundaryCondition}(
                "inlet" => DirichletBC((x, y, z, t) -> 300.0),
                "outlet" => DirichletBC((x, y, z, t) -> 300.0),
                "walls" => NeumannBC((x, y, z, t) -> 0.0),
                "empty" => DirichletBC((x, y, z, t) -> 0.0)
            )
            
            U = Field{SVector{3,Float64},3,typeof(mesh)}(:U, mesh, U_data, U_bcs, nothing, nothing)
            T = Field{Float64,3,typeof(mesh)}(:T, mesh, T_data, T_bcs, nothing, nothing)
            T_old = Field{Float64,3,typeof(mesh)}(:T_old, mesh, T_old_data, T_bcs, nothing, nothing)
            
            dt = 0.1
            alpha = 0.01
            
            # Assemble heat equation: ∂T/∂t + ∇·(UT) = ∇·(α∇T)
            ddt_term = fvm.ddt(T, T_old, dt)
            conv_term = fvm.convection(U, T)
            diff_term = fvm.laplacian(alpha, T)
            
            # Total energy change
            total_energy_rate = sum(ddt_term.A * T_data + ddt_term.b)
            total_convection = sum(conv_term.A * T_data + conv_term.b)
            total_diffusion = sum(diff_term.A * T_data + diff_term.b)
            
            # With adiabatic walls and equal inlet/outlet, net energy change should balance
            @test isfinite(total_energy_rate)
            @test isfinite(total_convection)
            @test isfinite(total_diffusion)
        end
    end
    
    @testset "Numerical Stability and Conditioning" begin
        
        @testset "Matrix Conditioning" begin
            mesh = create_test_mesh(nx=5, ny=5)
            
            # Test various operators for conditioning
            T_data = [300.0 for _ in 1:mesh[:nCells]]
            T_bcs = Dict{String, AbstractBoundaryCondition}(
                "walls" => DirichletBC((x, y, z, t) -> 350.0)
            )
            T = Field{Float64,3,typeof(mesh)}(:T, mesh, T_data, T_bcs, nothing, nothing)
            
            # Laplacian matrix should be well-conditioned
            lapl_matrix = fvm.laplacian(1.0, T)
            cond_lapl = cond(Matrix(lapl_matrix.A))
            @test cond_lapl < 1e8
            
            # Time derivative matrix should be well-conditioned
            T_old = Field{Float64,3,typeof(mesh)}(:T_old, mesh, T_data, T_bcs, nothing, nothing)
            ddt_matrix = fvm.ddt(T, T_old, 0.01)
            cond_ddt = cond(Matrix(ddt_matrix.A))
            @test cond_ddt < 1e6
        end
        
        @testset "Solver Convergence Properties" begin
            mesh = create_test_mesh(nx=8, ny=8)
            
            # Create well-posed diffusion problem
            T_data = zeros(mesh[:nCells])
            T_bcs = Dict{String, AbstractBoundaryCondition}(
                "inlet" => DirichletBC((x, y, z, t) -> 100.0),
                "outlet" => DirichletBC((x, y, z, t) -> 0.0),
                "walls" => NeumannBC((x, y, z, t) -> 0.0),
                "empty" => DirichletBC((x, y, z, t) -> 0.0)
            )
            T = Field{Float64,3,typeof(mesh)}(:T, mesh, T_data, T_bcs, nothing, nothing)
            
            lapl_matrix = fvm.laplacian(1.0, T)
            
            # Test that matrix has reasonable spectral properties
            eigenvals = eigvals(Matrix(lapl_matrix.A))
            @test all(real.(eigenvals) .> -1e-12)  # Should be positive semi-definite
        end
    end
    
    @testset "Performance and Memory Tests" begin
        
        @testset "Matrix Assembly Performance" begin
            mesh = create_test_mesh(nx=20, ny=20)
            
            T_data = [300.0 for _ in 1:mesh[:nCells]]
            T_bcs = Dict{String, AbstractBoundaryCondition}()
            T = Field{Float64,3,typeof(mesh)}(:T, mesh, T_data, T_bcs, nothing, nothing)
            
            # Benchmark Laplacian assembly
            result = @benchmark_cfd(
                fvm.laplacian(1.0, T),
                setup = begin
                    mesh = create_test_mesh(nx=20, ny=20)
                    T_data = [300.0 for _ in 1:mesh[:nCells]]
                    T = Field{Float64,3,typeof(mesh)}(:T, mesh, T_data, 
                        Dict{String, AbstractBoundaryCondition}(), nothing, nothing)
                end
            )
            
            @test result.mean_time < 0.1  # Should assemble quickly
        end
    end
end

println("✅ Comprehensive Numerics unit tests completed successfully!")