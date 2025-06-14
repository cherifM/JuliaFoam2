"""
Comprehensive Numerical Methods Verification Tests

Verifies the accuracy, correctness, and performance of finite volume calculus (fvc)
and finite volume method (fvm) operators in the CFD.jl framework.
"""

using Test
using LinearAlgebra
using SparseArrays
using CFD
using CFD.CFDCore
using CFD.Numerics
using CFD.Numerics.FVC
using CFD.Numerics.FVM
using CFD.Numerics.NumericalSchemes

# Test utilities
include("../framework/TestFramework.jl")
include("../framework/TestUtilities.jl")
include("../framework/MockObjects.jl")

@testset "Comprehensive Numerical Methods Verification Tests" begin
    
    @testset "FVC and FVM Module Loading" begin
        @test isdefined(CFD.Numerics, :FVC)
        @test FVC isa Module
        @test isdefined(CFD.Numerics, :FVM)
        @test FVM isa Module
        @test isdefined(CFD.Numerics, :NumericalSchemes)
        @test NumericalSchemes isa Module
        
        # Core FVC functions
        @test isdefined(FVC, :grad)
        @test isdefined(FVC, :div)
        @test isdefined(FVC, :laplacian)
        @test isdefined(FVC, :interpolate)
        
        # Core FVM functions
        @test isdefined(FVM, :FvMatrix)
        @test isdefined(FVM, :laplacian)
        @test isdefined(FVM, :div)
        @test isdefined(FVM, :ddt)
        @test isdefined(FVM, :solve)
    end
    
    @testset "Gradient Operator Verification" begin
        @testset "Linear Function Exactness" begin
            mesh = create_test_mesh_2d()
            
            # Create linear scalar field: φ = 2x + 3y + 1
            φ = ScalarField("phi", mesh)
            for (i, cell) in enumerate(mesh.cells)
                center = cell_center(cell)
                φ.values[i] = 2.0 * center[1] + 3.0 * center[2] + 1.0
            end
            
            # Test Gauss gradient
            grad_phi_gauss = FVC.grad(φ, scheme=:Gauss)
            @test grad_phi_gauss isa VectorField
            @test grad_phi_gauss.name == "grad(phi)"
            
            # For linear function, gradient should be exact: ∇φ = (2, 3, 0)
            @test_approximately grad_phi_gauss.values[1, :] fill(2.0, length(mesh.cells)) 0.1
            @test_approximately grad_phi_gauss.values[2, :] fill(3.0, length(mesh.cells)) 0.1
            @test_approximately grad_phi_gauss.values[3, :] fill(0.0, length(mesh.cells)) 0.1
            
            # Test Least Squares gradient
            grad_phi_ls = FVC.grad(φ, scheme=:LeastSquares)
            @test grad_phi_ls isa VectorField
            @test_approximately grad_phi_ls.values[1, :] fill(2.0, length(mesh.cells)) 0.15
            @test_approximately grad_phi_ls.values[2, :] fill(3.0, length(mesh.cells)) 0.15
        end
        
        @testset "Quadratic Function Convergence" begin
            # Test convergence for quadratic function: φ = x² + y²
            mesh_sizes = [10, 20, 40]
            errors = Float64[]
            
            for n in mesh_sizes
                mesh = create_uniform_mesh_2d(n, n)
                φ = ScalarField("phi", mesh)
                
                # Set quadratic field
                for (i, cell) in enumerate(mesh.cells)
                    center = cell_center(cell)
                    φ.values[i] = center[1]^2 + center[2]^2
                end
                
                # Compute gradient
                grad_phi = FVC.grad(φ, scheme=:Gauss)
                
                # Analytical gradient: ∇φ = (2x, 2y, 0)
                error = 0.0
                for (i, cell) in enumerate(mesh.cells)
                    center = cell_center(cell)
                    analytical = [2.0 * center[1], 2.0 * center[2], 0.0]
                    computed = grad_phi.values[:, i]
                    error += norm(computed - analytical)^2
                end
                push!(errors, sqrt(error / length(mesh.cells)))
            end
            
            # Verify convergence rate (should be ~2nd order)
            @test_convergence_rate errors [2.0, 2.0] 0.5
        end
        
        @testset "Vector Field Gradient" begin
            mesh = create_test_mesh_2d()
            
            # Create vector field: U = (x, y, 0)
            U = VectorField("U", mesh, 3)
            for (i, cell) in enumerate(mesh.cells)
                center = cell_center(cell)
                U.values[1, i] = center[1]
                U.values[2, i] = center[2]
                U.values[3, i] = 0.0
            end
            
            # Compute gradient tensor
            grad_U = FVC.grad(U)
            @test grad_U isa TensorField
            @test grad_U.name == "grad(U)"
            
            # For U = (x, y, 0), grad(U) should be identity matrix
            expected_grad = [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 0.0]
            for i in 1:length(mesh.cells)
                @test_approximately grad_U.values[:, :, i] expected_grad 0.1
            end
        end
    end
    
    @testset "Divergence Operator Verification" begin
        @testset "Constant Divergence Field" begin
            mesh = create_test_mesh_2d()
            
            # Create divergent vector field: U = (x, y, 0)
            U = VectorField("U", mesh, 3)
            for (i, cell) in enumerate(mesh.cells)
                center = cell_center(cell)
                U.values[1, i] = center[1]
                U.values[2, i] = center[2]
                U.values[3, i] = 0.0
            end
            
            # Compute divergence
            div_U = FVC.div(U)
            @test div_U isa ScalarField
            @test div_U.name == "div(U)"
            
            # For U = (x, y, 0), div(U) = ∂x/∂x + ∂y/∂y + ∂0/∂z = 2
            @test_approximately div_U.values fill(2.0, length(mesh.cells)) 0.2
        end
        
        @testset "Divergence-Free Field" begin
            mesh = create_test_mesh_2d()
            
            # Create divergence-free field: U = (-y, x, 0)
            U = VectorField("U", mesh, 3)
            for (i, cell) in enumerate(mesh.cells)
                center = cell_center(cell)
                U.values[1, i] = -center[2]
                U.values[2, i] = center[1]
                U.values[3, i] = 0.0
            end
            
            # Compute divergence
            div_U = FVC.div(U)
            
            # For U = (-y, x, 0), div(U) = ∂(-y)/∂x + ∂x/∂y + ∂0/∂z = 0
            @test_approximately div_U.values zeros(length(mesh.cells)) 0.1
        end
        
        @testset "Surface Flux Divergence" begin
            mesh = create_test_mesh_2d()
            
            # Create uniform flow field: U = (1, 0, 0)
            U = VectorField("U", mesh, 3)
            U.values[1, :] .= 1.0
            U.values[2, :] .= 0.0
            U.values[3, :] .= 0.0
            
            # Compute surface flux
            surface_flux = FVC.surface_flux(U)
            @test surface_flux isa Vector{Float64}
            @test length(surface_flux) == length(mesh.faces)
            
            # Test flux conservation
            @test_conservation sum(surface_flux) 0.0 1e-10
        end
    end
    
    @testset "Laplacian Operator Verification" begin
        @testset "Quadratic Function Exactness" begin
            mesh = create_test_mesh_2d()
            
            # Create quadratic field: φ = x² + y²
            φ = ScalarField("phi", mesh)
            for (i, cell) in enumerate(mesh.cells)
                center = cell_center(cell)
                φ.values[i] = center[1]^2 + center[2]^2
            end
            
            # Compute Laplacian
            laplacian_phi = FVC.laplacian(φ)
            @test laplacian_phi isa ScalarField
            @test laplacian_phi.name == "laplacian(phi)"
            
            # For φ = x² + y², ∇²φ = 2 + 2 = 4
            @test_approximately laplacian_phi.values fill(4.0, length(mesh.cells)) 0.5
        end
        
        @testset "Sinusoidal Function" begin
            mesh = create_test_mesh_2d()
            
            # Create sinusoidal field: φ = sin(πx) * sin(πy)
            φ = ScalarField("phi", mesh)
            for (i, cell) in enumerate(mesh.cells)
                center = cell_center(cell)
                φ.values[i] = sin(π * center[1]) * sin(π * center[2])
            end
            
            # Compute Laplacian
            laplacian_phi = FVC.laplacian(φ)
            
            # Analytical Laplacian: ∇²φ = -2π²sin(πx)sin(πy)
            analytical_laplacian = ScalarField("analytical", mesh)
            for (i, cell) in enumerate(mesh.cells)
                center = cell_center(cell)
                analytical_laplacian.values[i] = -2.0 * π^2 * sin(π * center[1]) * sin(π * center[2])
            end
            
            # Compare with analytical solution
            @test_approximately laplacian_phi.values analytical_laplacian.values 0.5
        end
        
        @testset "Laplacian with Boundary Conditions" begin
            mesh = create_test_mesh_2d()
            
            # Create field with Dirichlet BC: φ = 0 on boundary
            φ = ScalarField("phi", mesh)
            for (i, cell) in enumerate(mesh.cells)
                center = cell_center(cell)
                φ.values[i] = (1.0 - center[1]^2) * (1.0 - center[2]^2)
            end
            
            # Apply Dirichlet BC
            bcs = Dict(
                :boundary => DirichletBC(0.0)
            )
            
            # Compute Laplacian with BC
            laplacian_phi = FVC.laplacian(φ, bcs)
            
            # Verify boundary treatment
            @test laplacian_phi isa ScalarField
            @test all(isfinite.(laplacian_phi.values))
        end
    end
    
    @testset "Interpolation Operator Verification" begin
        @testset "Linear Interpolation Exactness" begin
            mesh = create_test_mesh_2d()
            
            # Create linear field: φ = 2x + 3y + 1
            φ = ScalarField("phi", mesh)
            for (i, cell) in enumerate(mesh.cells)
                center = cell_center(cell)
                φ.values[i] = 2.0 * center[1] + 3.0 * center[2] + 1.0
            end
            
            # Interpolate to faces
            phi_faces = FVC.interpolate(φ)
            @test phi_faces isa Vector{Float64}
            @test length(phi_faces) == length(mesh.faces)
            
            # Verify interpolation accuracy
            for (i, face) in enumerate(mesh.faces)
                face_center = face_center(face)
                analytical = 2.0 * face_center[1] + 3.0 * face_center[2] + 1.0
                @test abs(phi_faces[i] - analytical) < 0.1
            end
        end
        
        @testset "Vector Field Interpolation" begin
            mesh = create_test_mesh_2d()
            
            # Create vector field: U = (x, y, 0)
            U = VectorField("U", mesh, 3)
            for (i, cell) in enumerate(mesh.cells)
                center = cell_center(cell)
                U.values[1, i] = center[1]
                U.values[2, i] = center[2]
                U.values[3, i] = 0.0
            end
            
            # Interpolate to faces
            U_faces = FVC.interpolate_vector_to_faces(U)
            @test U_faces isa Matrix{Float64}
            @test size(U_faces) == (3, length(mesh.faces))
            
            # Verify interpolation accuracy
            for (i, face) in enumerate(mesh.faces)
                face_center = face_center(face)
                analytical = [face_center[1], face_center[2], 0.0]
                computed = U_faces[:, i]
                @test norm(computed - analytical) < 0.1
            end
        end
    end
    
    @testset "FVM Matrix Assembly Verification" begin
        @testset "Laplacian Matrix Properties" begin
            mesh = create_test_mesh_2d()
            φ = ScalarField("phi", mesh)
            
            # Create Laplacian matrix
            A = FVM.laplacian(φ)
            @test A isa FVM.FvMatrix
            @test A.matrix isa SparseMatrixCSC
            @test size(A.matrix) == (length(mesh.cells), length(mesh.cells))
            
            # Test matrix properties
            @test issymmetric(A.matrix) || isapprox(A.matrix, A.matrix', atol=1e-10)
            @test all(diag(A.matrix) .> 0)  # Positive diagonal
            @test sum(A.matrix, dims=2) ≈ zeros(length(mesh.cells))  # Row sum ≈ 0 for interior cells
        end
        
        @testset "Divergence Matrix for Convection" begin
            mesh = create_test_mesh_2d()
            φ = ScalarField("phi", mesh)
            U = VectorField("U", mesh, 3)
            U.values[1, :] .= 1.0  # Uniform flow in x-direction
            
            # Create divergence matrix
            A = FVM.div(φ, U, scheme=:upwind)
            @test A isa FVM.FvMatrix
            @test A.matrix isa SparseMatrixCSC
            
            # Test sparsity pattern
            @test nnz(A.matrix) > 0
            @test nnz(A.matrix) < length(mesh.cells)^2  # Should be sparse
        end
        
        @testset "Time Derivative Matrix" begin
            mesh = create_test_mesh_2d()
            φ = ScalarField("phi", mesh)
            φ_old = ScalarField("phi_old", mesh)
            dt = 0.1
            
            # Create time derivative matrix
            A = FVM.ddt(φ, φ_old, dt)
            @test A isa FVM.FvMatrix
            
            # Should be diagonal matrix with 1/dt on diagonal
            @test isdiag(A.matrix)
            @test all(diag(A.matrix) .≈ 1.0/dt)
        end
        
        @testset "Matrix Combination and Solving" begin
            mesh = create_test_mesh_2d()
            φ = ScalarField("phi", mesh)
            
            # Create individual matrices
            A_laplacian = FVM.laplacian(φ)
            A_time = FVM.ddt(φ, φ, 0.1)
            
            # Combine matrices
            A_combined = A_time + A_laplacian
            @test A_combined isa FVM.FvMatrix
            @test A_combined.matrix isa SparseMatrixCSC
            
            # Set up simple heat equation: ∂φ/∂t = ∇²φ
            rhs = zeros(length(mesh.cells))
            solution = FVM.solve(A_combined, rhs)
            @test solution isa Vector{Float64}
            @test length(solution) == length(mesh.cells)
            @test all(isfinite.(solution))
        end
    end
    
    @testset "Numerical Scheme Selection and Optimization" begin
        @testset "Scheme Availability" begin
            # Test gradient schemes
            @test :Gauss in NumericalSchemes.available_gradient_schemes()
            @test :LeastSquares in NumericalSchemes.available_gradient_schemes()
            @test :CellLimited in NumericalSchemes.available_gradient_schemes()
            
            # Test divergence schemes
            @test :Gauss in NumericalSchemes.available_divergence_schemes()
            @test :Upwind in NumericalSchemes.available_divergence_schemes()
            @test :LinearUpwind in NumericalSchemes.available_divergence_schemes()
            @test :VanLeer in NumericalSchemes.available_divergence_schemes()
            
            # Test laplacian schemes
            @test :LinearCorrected in NumericalSchemes.available_laplacian_schemes()
            @test :LinearUncorrected in NumericalSchemes.available_laplacian_schemes()
        end
        
        @testset "Automatic Scheme Selection" begin
            mesh = create_test_mesh_2d()
            φ = ScalarField("phi", mesh)
            
            # Test automatic scheme selection based on mesh quality
            mesh_quality = NumericalSchemes.analyze_mesh_quality(mesh)
            @test mesh_quality isa Dict
            @test haskey(mesh_quality, :orthogonality)
            @test haskey(mesh_quality, :skewness)
            @test haskey(mesh_quality, :aspect_ratio)
            
            # Test scheme recommendation
            recommended = NumericalSchemes.recommend_schemes(mesh_quality)
            @test recommended isa Dict
            @test haskey(recommended, :gradient)
            @test haskey(recommended, :divergence)
            @test haskey(recommended, :laplacian)
        end
        
        @testset "Scheme Performance Benchmarking" begin
            mesh = create_test_mesh_2d()
            φ = ScalarField("phi", mesh)
            
            # Create linear field for performance testing
            for (i, cell) in enumerate(mesh.cells)
                center = cell_center(cell)
                φ.values[i] = center[1] + center[2]
            end
            
            # Benchmark different gradient schemes
            schemes = [:Gauss, :LeastSquares]
            times = Dict()
            
            for scheme in schemes
                time_start = time()
                for _ in 1:10
                    grad_phi = FVC.grad(φ, scheme=scheme)
                end
                times[scheme] = time() - time_start
            end
            
            @test all(t -> t > 0, values(times))
            
            # Verify performance is reasonable
            @test times[:Gauss] < 1.0  # Should complete in reasonable time
            @test times[:LeastSquares] < 1.0
        end
    end
    
    @testset "Conservation Properties" begin
        @testset "Mass Conservation" begin
            mesh = create_test_mesh_2d()
            
            # Create uniform density field
            ρ = ScalarField("rho", mesh)
            ρ.values .= 1000.0
            
            # Create velocity field
            U = VectorField("U", mesh, 3)
            U.values[1, :] .= 1.0  # Uniform flow
            
            # Compute mass flux
            mass_flux = FVC.surface_flux(ρ, U)
            
            # Total mass flux should be conserved (sum ≈ 0 for closed domain)
            @test_conservation sum(mass_flux) 0.0 1e-10
        end
        
        @testset "Momentum Conservation" begin
            mesh = create_test_mesh_2d()
            
            # Create momentum field
            ρU = VectorField("rhoU", mesh, 3)
            ρU.values[1, :] .= 1000.0  # ρu = 1000 kg/m²/s
            ρU.values[2, :] .= 0.0
            ρU.values[3, :] .= 0.0
            
            # Compute momentum flux
            momentum_flux = FVC.surface_flux(ρU)
            
            # Each component should be conserved
            @test_conservation sum(momentum_flux[1, :]) 0.0 1e-10
            @test_conservation sum(momentum_flux[2, :]) 0.0 1e-10
            @test_conservation sum(momentum_flux[3, :]) 0.0 1e-10
        end
        
        @testset "Energy Conservation" begin
            mesh = create_test_mesh_2d()
            
            # Create energy field
            E = ScalarField("E", mesh)
            E.values .= 2.5e5  # Internal energy
            
            # Create velocity field
            U = VectorField("U", mesh, 3)
            U.values[1, :] .= 1.0
            
            # Compute energy flux
            energy_flux = FVC.surface_flux(E, U)
            
            # Energy should be conserved
            @test_conservation sum(energy_flux) 0.0 1e-8
        end
    end
    
    @testset "Boundary Condition Integration" begin
        @testset "Dirichlet Boundary Conditions" begin
            mesh = create_test_mesh_2d()
            φ = ScalarField("phi", mesh)
            
            # Set interior values
            φ.values .= 1.0
            
            # Apply Dirichlet BC: φ = 0 on walls
            bcs = Dict(
                :walls => DirichletBC(0.0)
            )
            
            # Compute gradient with BC
            grad_phi = FVC.grad(φ, bcs)
            @test grad_phi isa VectorField
            @test all(isfinite.(grad_phi.values))
            
            # Compute Laplacian with BC
            laplacian_phi = FVC.laplacian(φ, bcs)
            @test laplacian_phi isa ScalarField
            @test all(isfinite.(laplacian_phi.values))
        end
        
        @testset "Neumann Boundary Conditions" begin
            mesh = create_test_mesh_2d()
            φ = ScalarField("phi", mesh)
            φ.values .= 1.0
            
            # Apply Neumann BC: ∂φ/∂n = 0 on walls
            bcs = Dict(
                :walls => NeumannBC(0.0)
            )
            
            # Compute gradient with BC
            grad_phi = FVC.grad(φ, bcs)
            @test grad_phi isa VectorField
            @test all(isfinite.(grad_phi.values))
            
            # Compute Laplacian with BC
            laplacian_phi = FVC.laplacian(φ, bcs)
            @test laplacian_phi isa ScalarField
            @test all(isfinite.(laplacian_phi.values))
        end
        
        @testset "Mixed Boundary Conditions" begin
            mesh = create_test_mesh_2d()
            φ = ScalarField("phi", mesh)
            φ.values .= 1.0
            
            # Apply mixed BC
            bcs = Dict(
                :inlet => DirichletBC(2.0),
                :outlet => NeumannBC(0.0),
                :walls => DirichletBC(0.0)
            )
            
            # Compute operators with mixed BC
            grad_phi = FVC.grad(φ, bcs)
            div_grad_phi = FVC.div(grad_phi, bcs)
            laplacian_phi = FVC.laplacian(φ, bcs)
            
            @test all(isfinite.(grad_phi.values))
            @test all(isfinite.(div_grad_phi.values))
            @test all(isfinite.(laplacian_phi.values))
        end
    end
    
    @testset "Performance and Memory Efficiency" begin
        @testset "Operator Performance" begin
            mesh = create_test_mesh_2d()
            φ = ScalarField("phi", mesh)
            φ.values .= 1.0
            
            U = VectorField("U", mesh, 3)
            U.values[1, :] .= 1.0
            
            # Benchmark key operations
            @timed_test "Gradient computation" 0.01 begin
                FVC.grad(φ)
            end
            
            @timed_test "Divergence computation" 0.01 begin
                FVC.div(U)
            end
            
            @timed_test "Laplacian computation" 0.01 begin
                FVC.laplacian(φ)
            end
            
            @timed_test "Interpolation computation" 0.005 begin
                FVC.interpolate(φ)
            end
        end
        
        @testset "Matrix Assembly Performance" begin
            mesh = create_test_mesh_2d()
            φ = ScalarField("phi", mesh)
            
            @timed_test "Laplacian matrix assembly" 0.01 begin
                FVM.laplacian(φ)
            end
            
            @timed_test "Time derivative matrix assembly" 0.005 begin
                FVM.ddt(φ, φ, 0.1)
            end
        end
        
        @testset "Memory Efficiency" begin
            mesh = create_test_mesh_2d()
            φ = ScalarField("phi", mesh)
            
            # Check memory usage for sparse matrices
            A = FVM.laplacian(φ)
            matrix_memory = sizeof(A.matrix)
            dense_memory = sizeof(Matrix{Float64}(undef, length(mesh.cells), length(mesh.cells)))
            
            # Sparse matrix should use significantly less memory
            @test matrix_memory < 0.1 * dense_memory
        end
    end
    
    @testset "Mathematical Correctness Edge Cases" begin
        @testset "Zero Field Operations" begin
            mesh = create_test_mesh_2d()
            
            # Zero scalar field
            φ_zero = ScalarField("phi_zero", mesh)
            φ_zero.values .= 0.0
            
            grad_zero = FVC.grad(φ_zero)
            @test all(grad_zero.values .≈ 0.0)
            
            laplacian_zero = FVC.laplacian(φ_zero)
            @test all(laplacian_zero.values .≈ 0.0)
            
            # Zero vector field
            U_zero = VectorField("U_zero", mesh, 3)
            U_zero.values .= 0.0
            
            div_zero = FVC.div(U_zero)
            @test all(div_zero.values .≈ 0.0)
        end
        
        @testset "Constant Field Operations" begin
            mesh = create_test_mesh_2d()
            
            # Constant scalar field
            φ_const = ScalarField("phi_const", mesh)
            φ_const.values .= 5.0
            
            grad_const = FVC.grad(φ_const)
            @test_approximately grad_const.values zeros(3, length(mesh.cells)) 0.1
            
            laplacian_const = FVC.laplacian(φ_const)
            @test_approximately laplacian_const.values zeros(length(mesh.cells)) 0.1
        end
        
        @testset "Discontinuous Field Handling" begin
            mesh = create_test_mesh_2d()
            
            # Create discontinuous field (step function)
            φ_disc = ScalarField("phi_disc", mesh)
            for (i, cell) in enumerate(mesh.cells)
                center = cell_center(cell)
                φ_disc.values[i] = center[1] > 0.5 ? 1.0 : 0.0
            end
            
            # Compute operators (should not crash)
            grad_disc = FVC.grad(φ_disc)
            @test all(isfinite.(grad_disc.values))
            
            laplacian_disc = FVC.laplacian(φ_disc)
            @test all(isfinite.(laplacian_disc.values))
        end
    end
end