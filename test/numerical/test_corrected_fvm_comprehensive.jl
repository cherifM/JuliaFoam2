# Comprehensive test suite for corrected FVM implementation
# Based on claude.txt instructions for validation

push!(LOAD_PATH, joinpath(@__DIR__, "..", "..", "src"))
using CFD
using Test
using LinearAlgebra
using SparseArrays
using StaticArrays
using CFD.CFDCore: ScalarField, VectorField, Face, Cell, Node, UnstructuredMesh
import CFD.Numerics.fvm

@testset "Corrected FVM Implementation Tests" begin

    # Helper function to create 1D mesh
    function create_1d_mesh(n_cells=4)
        dx = 1.0 / n_cells
        
        # Create nodes
        nodes = [Node(i, SVector((i-1)*dx, 0.0, 0.0), i==1 || i==n_cells+1) for i in 1:n_cells+1]
        
        # Create cells
        cells = [Cell(i, [i,i+1], [i,i+1], SVector((i-0.5)*dx, 0.0, 0.0), dx) for i in 1:n_cells]
        
        # Create faces
        faces = Vector{Face}()
        
        # Left boundary face
        push!(faces, Face(1, [1,2], SVector(0.0, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 1, -1, true))
        
        # Internal faces
        for i in 1:n_cells-1
            push!(faces, Face(i+1, [i,i+1], SVector(i*dx, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), i, i+1, false))
        end
        
        # Right boundary face
        push!(faces, Face(n_cells+1, [n_cells,n_cells+1], SVector(1.0, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), n_cells, -1, true))
        
        # Create boundaries
        boundaries = Dict{String, Vector{Int}}(
            "left" => [1],
            "right" => [n_cells+1]
        )
        
        # Create connectivity (simplified)
        cell_to_cell = Vector{Vector{Int}}()
        for i in 1:n_cells
            neighbors = Int[]
            if i > 1; push!(neighbors, i-1); end
            if i < n_cells; push!(neighbors, i+1); end
            push!(cell_to_cell, neighbors)
        end
        
        face_to_cell = [(1,-1)]
        for i in 1:n_cells-1
            push!(face_to_cell, (i,i+1))
        end
        push!(face_to_cell, (n_cells,-1))
        
        bbox = (SVector(0.0, 0.0, 0.0), SVector(1.0, 0.0, 0.0))
        
        return UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)
    end

    @testset "Matrix Sign Convention Tests" begin
        mesh = create_1d_mesh(4)
        phi_data = [1.0, 2.0, 3.0, 4.0]
        
        bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
            "left" => CFDCore.DirichletBC((x,y,z,t) -> 0.0),
            "right" => CFDCore.DirichletBC((x,y,z,t) -> 5.0)
        )
        
        phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)
        
        @testset "Laplacian Matrix Properties" begin
            lap_matrix = fvm.laplacian(1.0, phi_field)
            A = lap_matrix.A
            
            # Test 1: Positive diagonal elements
            diag_elements = [A[i,i] for i in 1:size(A,1)]
            @test all(d > 0 for d in diag_elements) "All diagonal elements should be positive"
            
            # Test 2: Negative off-diagonal elements
            off_diag_positive = false
            for i in 1:size(A,1), j in 1:size(A,2)
                if i != j && abs(A[i,j]) > 1e-12 && A[i,j] > 0
                    off_diag_positive = true
                    break
                end
            end
            @test !off_diag_positive "All off-diagonal elements should be negative"
            
            # Test 3: Matrix symmetry (for constant diffusion coefficient)
            @test norm(A - A') < 1e-10 "Laplacian matrix should be symmetric"
        end
        
        @testset "Conservation Properties" begin
            lap_matrix = fvm.laplacian(1.0, phi_field)
            A = lap_matrix.A
            b = lap_matrix.b
            
            # Test row sums for conservation (should be close to zero for interior cells)
            row_sums = [sum(A[i,:]) for i in 1:size(A,1)]
            max_row_sum = maximum(abs.(row_sums))
            @test max_row_sum < 1e-8 "Row sums should be close to zero for conservation"
        end
    end

    @testset "Numerical Accuracy Tests" begin
        @testset "1D Diffusion with Analytical Solution" begin
            # Test problem: d²φ/dx² = -2 with φ(0) = 0, φ(1) = 1
            # Analytical solution: φ = x² - x + x = x²
            
            for n_cells in [4, 8, 16]
                mesh = create_1d_mesh(n_cells)
                dx = 1.0 / n_cells
                
                # Create field with zero initial values
                phi_data = zeros(n_cells)
                
                bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
                    "left" => CFDCore.DirichletBC((x,y,z,t) -> 0.0),
                    "right" => CFDCore.DirichletBC((x,y,z,t) -> 1.0)
                )
                
                phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)
                
                # Apply laplacian operator
                lap_matrix = fvm.laplacian(1.0, phi_field)
                
                # Source term: -2 everywhere
                source = -2.0 * ones(n_cells)
                rhs = source + lap_matrix.b
                
                # Solve
                solution = lap_matrix.A \ rhs
                
                # Analytical solution at cell centers
                analytical = [(i-0.5)*dx^2 for i in 1:n_cells]  # φ = x² at x = (i-0.5)*dx
                
                # Check error
                error = norm(solution - analytical) / norm(analytical)
                
                # Error should decrease with mesh refinement
                @test error < 0.1 "Relative error should be less than 10% for n_cells=$n_cells"
                
                if n_cells == 16
                    @test error < 0.01 "Fine mesh should have error < 1%"
                end
            end
        end
        
        @testset "Convergence Rate Test" begin
            # Test convergence rate for 1D diffusion
            errors = Float64[]
            mesh_sizes = [8, 16, 32]
            
            for n_cells in mesh_sizes
                mesh = create_1d_mesh(n_cells)
                dx = 1.0 / n_cells
                
                phi_data = zeros(n_cells)
                
                bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
                    "left" => CFDCore.DirichletBC((x,y,z,t) -> 0.0),
                    "right" => CFDCore.DirichletBC((x,y,z,t) -> 1.0)
                )
                
                phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)
                lap_matrix = fvm.laplacian(1.0, phi_field)
                
                source = -2.0 * ones(n_cells)
                rhs = source + lap_matrix.b
                solution = lap_matrix.A \ rhs
                
                analytical = [(i-0.5)*dx^2 for i in 1:n_cells]
                error = norm(solution - analytical) / norm(analytical)
                push!(errors, error)
            end
            
            # Check that error decreases with mesh refinement
            @test errors[2] < errors[1] "Error should decrease with mesh refinement"
            @test errors[3] < errors[2] "Error should continue to decrease"
            
            # Estimate convergence rate (should be close to 2 for second-order method)
            if length(errors) >= 2
                conv_rate = log(errors[1]/errors[2]) / log(2.0)
                @test conv_rate > 1.5 "Convergence rate should be > 1.5"
            end
        end
    end

    @testset "Boundary Condition Tests" begin
        mesh = create_1d_mesh(4)
        phi_data = [1.0, 2.0, 3.0, 4.0]
        
        @testset "Dirichlet BC Test" begin
            bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
                "left" => CFDCore.DirichletBC((x,y,z,t) -> 10.0),
                "right" => CFDCore.DirichletBC((x,y,z,t) -> 20.0)
            )
            
            phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)
            lap_matrix = fvm.laplacian(1.0, phi_field)
            
            # Check that boundary contributions are in RHS
            @test abs(lap_matrix.b[1]) > 1e-10 "Left boundary should contribute to RHS"
            @test abs(lap_matrix.b[end]) > 1e-10 "Right boundary should contribute to RHS"
        end
        
        @testset "Neumann BC Test" begin
            bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
                "left" => CFDCore.NeumannBC((x,y,z,t) -> 1.0),  # dφ/dn = 1
                "right" => CFDCore.NeumannBC((x,y,z,t) -> -1.0) # dφ/dn = -1
            )
            
            phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)
            lap_matrix = fvm.laplacian(1.0, phi_field)
            
            # Check that gradient BCs contribute to RHS
            @test lap_matrix.b[1] != 0.0 "Left Neumann BC should contribute to RHS"
            @test lap_matrix.b[end] != 0.0 "Right Neumann BC should contribute to RHS"
        end
    end

    @testset "Matrix Structure Tests" begin
        mesh = create_1d_mesh(5)
        phi_data = ones(5)
        
        bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
            "left" => CFDCore.DirichletBC((x,y,z,t) -> 0.0),
            "right" => CFDCore.DirichletBC((x,y,z,t) -> 1.0)
        )
        
        phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)
        lap_matrix = fvm.laplacian(1.0, phi_field)
        A = lap_matrix.A
        
        @testset "Sparsity Pattern" begin
            # Check that matrix has correct sparsity pattern (tridiagonal for 1D)
            @test nnz(A) <= 3*size(A,1) - 2 "Matrix should be sparse (tridiagonal for 1D)"
            
            # Check diagonal dominance for stability
            for i in 1:size(A,1)
                diag_val = abs(A[i,i])
                off_diag_sum = sum(abs(A[i,j]) for j in 1:size(A,2) if j != i)
                @test diag_val >= off_diag_sum "Matrix should be diagonally dominant"
            end
        end
    end

end

# Run additional performance tests
@testset "Performance Tests" begin
    @testset "Large Matrix Assembly" begin
        # Test that large matrices can be assembled efficiently
        mesh = create_1d_mesh(1000)
        phi_data = zeros(1000)
        
        bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
            "left" => CFDCore.DirichletBC((x,y,z,t) -> 0.0),
            "right" => CFDCore.DirichletBC((x,y,z,t) -> 1.0)
        )
        
        phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)
        
        # Time the assembly
        @time lap_matrix = fvm.laplacian(1.0, phi_field)
        
        # Basic checks
        @test size(lap_matrix.A) == (1000, 1000)
        @test length(lap_matrix.b) == 1000
        @test all(diag(lap_matrix.A) .> 0) "All diagonal elements should be positive"
    end
end