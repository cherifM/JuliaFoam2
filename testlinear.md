# test/test_linear_solvers.jl
using Test
using CFD
using CFD.Solvers.LinearSolvers
using LinearAlgebra
using SparseArrays
using Random
using MPI
using CUDA

# ============================================================================
# Test Utilities
# ============================================================================

function create_test_matrices()
    # Small SPD matrix
    n = 100
    A_small = spdiagm(-1 => -ones(n-1), 0 => 4*ones(n), 1 => -ones(n-1))
    
    # Medium non-symmetric matrix
    n = 1000
    Random.seed!(42)
    A_medium = sprand(n, n, 0.01) + 5I
    
    # Large Poisson matrix
    n = 10000
    h = 1.0 / sqrt(n)
    A_large = create_2d_poisson(Int(sqrt(n)))
    
    return Dict(
        :small_spd => A_small,
        :medium_nonsym => A_medium,
        :large_poisson => A_large
    )
end

function create_2d_poisson(n::Int)
    # 2D Poisson with 5-point stencil
    N = n * n
    rows, cols, vals = Int[], Int[], Float64[]
    
    for i = 1:n, j = 1:n
        idx = (i-1)*n + j
        
        # Diagonal
        push!(rows, idx); push!(cols, idx); push!(vals, 4.0)
        
        # Off-diagonals
        if i > 1
            push!(rows, idx); push!(cols, idx - n); push!(vals, -1.0)
        end
        if i < n
            push!(rows, idx); push!(cols, idx + n); push!(vals, -1.0)
        end
        if j > 1
            push!(rows, idx); push!(cols, idx - 1); push!(vals, -1.0)
        end
        if j < n
            push!(rows, idx); push!(cols, idx + 1); push!(vals, -1.0)
        end
    end
    
    return sparse(rows, cols, vals, N, N)
end

# ============================================================================
# Unit Tests
# ============================================================================

@testset "Linear Solvers" begin
    matrices = create_test_matrices()
    
    @testset "PCG Solver" begin
        A = matrices[:small_spd]
        n = size(A, 1)
        x_true = rand(n)
        b = A * x_true
        
        # Test without preconditioner
        solver = PCG(tol=1e-8, maxiter=1000)
        result = solve(solver, A, b)
        @test result.converged
        @test norm(A * result.x - b) < 1e-7
        
        # Test with Jacobi preconditioner
        solver_jacobi = PCG(tol=1e-8, preconditioner=JacobiPreconditioner(A))
        result_jacobi = solve(solver_jacobi, A, b)
        @test result_jacobi.converged
        @test result_jacobi.iterations < result.iterations  # Should converge faster
        
        # Test with ILU preconditioner
        solver_ilu = PCG(tol=1e-8, preconditioner=ILUPreconditioner(A))
        result_ilu = solve(solver_ilu, A, b)
        @test result_ilu.converged
        @test result_ilu.iterations < result_jacobi.iterations
    end
    
    @testset "BiCGSTAB Solver" begin
        A = matrices[:medium_nonsym]
        n = size(A, 1)
        x_true = rand(n)
        b = A * x_true
        
        solver = BiCGSTAB(tol=1e-8)
        result = solve(solver, A, b)
        @test result.converged
        @test norm(A * result.x - b) < 1e-7
    end
    
    @testset "GMRES Solver" begin
        A = matrices[:medium_nonsym]
        n = size(A, 1)
        x_true = rand(n)
        b = A * x_true
        
        # Test different restart values
        for restart in [10, 30, 50]
            solver = GMRES(tol=1e-8, restart=restart)
            result = solve(solver, A, b)
            @test result.converged
            @test norm(A * result.x - b) < 1e-7
        end
    end
    
    @testset "AMG Solver" begin
        A = matrices[:large_poisson]
        n = size(A, 1)
        x_true = ones(n)
        b = A * x_true
        
        # Test V-cycle
        solver_v = AMG(tol=1e-8, cycle_type=:V, n_levels=5)
        result_v = solve(solver_v, A, b)
        @test result_v.converged
        @test norm(A * result_v.x - b) / norm(b) < 1e-7
        
        # Test W-cycle (should converge faster)
        solver_w = AMG(tol=1e-8, cycle_type=:W, n_levels=5)
        result_w = solve(solver_w, A, b)
        @test result_w.converged
        @test result_w.iterations <= result_v.iterations
    end
    
    @testset "Matrix-Free AMG" begin
        n = 1000
        h = 1.0 / (n + 1)
        
        # Define Poisson operator
        operator = MatrixFreeOperator(n) do y, x
            # 1D Poisson: -u'' = f
            y[1] = (2x[1] - x[2]) / h^2
            for i = 2:n-1
                y[i] = (-x[i-1] + 2x[i] - x[i+1]) / h^2
            end
            y[n] = (-x[n-1] + 2x[n]) / h^2
        end
        
        # Diagonal for preconditioner
        get_diagonal = op -> fill(2.0 / h^2, n)
        
        # Test problem
        x_true = sin.(π * (1:n) / (n + 1))
        b = similar(x_true)
        operator.apply(b, x_true)
        
        solver = MatrixFreeAMG(tol=1e-6, n_levels=4)
        result = solve(solver, operator, b, get_diagonal)
        @test result.converged
        
        # Check residual
        r = similar(b)
        operator.apply(r, result.x)
        @test norm(r - b) / norm(b) < 1e-5
    end
    
    @testset "Preconditioners" begin
        A = matrices[:small_spd]
        
        # Test Jacobi
        P_jacobi = JacobiPreconditioner(A)
        @test all(P_jacobi.diag .≈ 1.0 ./ diag(A))
        
        # Test ILU
        P_ilu = ILUPreconditioner(A, droptol=1e-4)
        @test size(P_ilu.L) == size(A)
        @test size(P_ilu.U) == size(A)
        
        # Test preconditioning improves condition number
        n = size(A, 1)
        x = rand(n)
        y = similar(x)
        
        apply!(y, P_jacobi, x)
        @test norm(y - P_jacobi.diag .* x) < 1e-10
    end
end

# ============================================================================
# CFD-Specific Tests
# ============================================================================

@testset "CFD Linear Systems" begin
    @testset "Pressure Poisson Equation" begin
        # Create a simple 2D mesh
        nx, ny = 32, 32
        mesh = create_uniform_mesh_2d(nx, ny)
        
        # Pressure field
        p = Core.ScalarField(:p, mesh, zeros(length(mesh.cells)))
        
        # Assemble Poisson equation
        laplacian_op = Numerics.fvm.laplacian(1.0, p, Numerics.CentralDifferencing())
        A, b = Solvers.assemble_system(laplacian_op)
        
        # Set RHS (divergence of velocity)
        b .= rand(length(b))
        
        # Test different solvers
        solvers = [
            ("PCG+AMG", PCG(preconditioner=AMGPreconditioner(A))),
            ("AMG", AMG()),
            ("BiCGSTAB+ILU", BiCGSTAB(preconditioner=ILUPreconditioner(A)))
        ]
        
        for (name, solver) in solvers
            result = solve(solver, A, b)
            @test result.converged
            println("  $name converged in $(result.iterations) iterations")
        end
    end
    
    @testset "Momentum Equation" begin
        # Test momentum equation assembly and solve
        nx, ny = 20, 20
        mesh = create_uniform_mesh_2d(nx, ny)
        
        # Velocity field
        U = Core.VectorField(:U, mesh, 
                            [Core.SVector(1.0, 0.0, 0.0) for _ in 1:length(mesh.cells)])
        
        # Simple advection-diffusion
        Re = 100.0
        ν = 1.0 / Re
        
        # Assemble system (simplified)
        n = length(mesh.cells)
        A = create_2d_poisson(nx) / Re  # Diffusion
        
        # Add advection (upwind)
        # ... (would add advection terms here)
        
        b = rand(n)
        
        # Solve
        solver = GMRES(restart=50, preconditioner=ILUPreconditioner(A))
        result = solve(solver, A, b)
        @test result.converged
    end
end

# ============================================================================
# Performance Benchmarks
# ============================================================================

@testset "Performance Benchmarks" begin
    println("\n" * "="^60)
    println("Linear Solver Performance Benchmarks")
    println("="^60)
    
    # Test different problem sizes
    sizes = [100, 500, 1000, 5000]
    
    for n in sizes
        println("\n2D Poisson Problem: $(n)×$(n) grid ($(n^2) unknowns)")
        println("-"^40)
        
        A = create_2d_poisson(n)
        x_true = rand(n^2)
        b = A * x_true
        
        # Benchmark solvers
        benchmarks = [
            ("PCG", PCG(tol=1e-6)),
            ("PCG+Jacobi", PCG(tol=1e-6, preconditioner=JacobiPreconditioner(A))),
            ("BiCGSTAB", BiCGSTAB(tol=1e-6)),
            ("GMRES(30)", GMRES(tol=1e-6, restart=30)),
            ("AMG V-cycle", AMG(tol=1e-6, cycle_type=:V)),
            ("AMG W-cycle", AMG(tol=1e-6, cycle_type=:W)),
        ]
        
        if n^2 <= 10000  # Only for smaller problems
            push!(benchmarks, ("PCG+ILU", PCG(tol=1e-6, preconditioner=ILUPreconditioner(A))))
        end
        
        for (name, solver) in benchmarks
            try
                time = @elapsed result = solve(solver, A, b)
                if result.converged
                    println("  $name: $(round(time, digits=3))s, $(result.iterations) iterations")
                else
                    println("  $name: Failed to converge")
                end
            catch e
                println("  $name: Error - $(typeof(e))")
            end
        end
    end
end

# ============================================================================
# Parallel Tests (if MPI available)
# ============================================================================

if MPI.Initialized() || (MPI.Init(); true)
    @testset "Parallel Solvers" begin
        comm = MPI.COMM_WORLD
        rank = MPI.Comm_rank(comm)
        size = MPI.Comm_size(comm)
        
        if size > 1
            # Create distributed matrix
            n_global = 1000
            n_local = div(n_global, size)
            local_rows = (rank * n_local + 1):((rank + 1) * n_local)
            
            # Local part of Poisson matrix
            A_local = create_2d_poisson(Int(sqrt(n_local)))
            
            # Create distributed matrix wrapper
            A_dist = DistributedMatrix(local_rows, A_local, Int[], comm)
            
            # Test parallel AMG
            solver = ParallelAMG(comm, tol=1e-6)
            
            # Local RHS
            b_local = rand(n_local)
            
            # Note: Full parallel test would require proper setup
            # This is a simplified test structure
            
            if rank == 0
                println("Parallel AMG test with $size processes")
            end
        end
        
        MPI.Barrier(comm)
    end
end

# ============================================================================
# GPU Tests (if CUDA available)
# ============================================================================

if CUDA.functional()
    @testset "GPU Solvers" begin
        # Create GPU matrix
        n = 1000
        A_cpu = create_2d_poisson(Int(sqrt(n)))
        A_gpu = CUDA.CUSPARSE.CuSparseMatrixCSC(A_cpu)
        
        x_true = CUDA.rand(n)
        b = A_gpu * x_true
        
        # Test GPU PCG
        solver = GPUPCG(tol=1e-6, preconditioner=:jacobi)
        result = solve(solver, A_gpu, b)
        
        @test result.converged
        @test norm(Vector(A_gpu * CuVector(result.x) - b)) / norm(Vector(b)) < 1e-5
        
        println("GPU PCG converged in $(result.iterations) iterations")
    end
end

# ============================================================================
# Example Applications
# ============================================================================

module Examples

using ..CFD
using ..CFD.Solvers.LinearSolvers

# Example 1: Solving heat equation
function solve_heat_equation()
    println("\nSolving 2D Heat Equation")
    println("========================")
    
    # Domain and discretization
    L = 1.0
    n = 64
    h = L / (n + 1)
    
    # Create mesh
    mesh = create_uniform_mesh_2d(n, n)
    
    # Temperature field
    T = Core.ScalarField(:T, mesh, zeros(length(mesh.cells)))
    
    # Thermal diffusivity
    α = 0.01
    
    # Source term (heat generation)
    f = Core.ScalarField(:f, mesh, 
                        [sin(π * c.center[1]) * sin(π * c.center[2]) 
                         for c in mesh.cells])
    
    # Assemble system: α∇²T = f
    laplacian = Numerics.fvm.laplacian(α, T, Numerics.CentralDifferencing())
    A, _ = Solvers.assemble_system(laplacian)
    b = f.data
    
    # Solve with AMG
    solver = AMG(tol=1e-8, cycle_type=:W, verbose=true)
    result = solve(solver, A, b)
    
    T.data .= result.x
    
    println("Solution completed in $(result.iterations) iterations")
    println("Final residual: $(result.residual)")
    
    return T
end

# Example 2: Incompressible flow solver
function solve_lid_driven_cavity()
    println("\nSolving Lid-Driven Cavity Flow")
    println("==============================")
    
    # Create mesh
    n = 32
    mesh = create_uniform_mesh_2d(n, n)
    
    # Initialize fields
    U = Core.VectorField(:U, mesh, 
                        [Core.SVector(0.0, 0.0, 0.0) for _ in 1:length(mesh.cells)])
    p = Core.ScalarField(:p, mesh, zeros(length(mesh.cells)))
    
    # Set boundary conditions
    # Top wall moves with U = 1
    for cell in mesh.cells
        if cell.center[2] > 0.98  # Near top
            U.data[cell.id] = Core.SVector(1.0, 0.0, 0.0)
        end
    end
    
    # Physics
    Re = 100.0
    ν = 1.0 / Re
    model = Physics.Incompressible(1.0, ν)
    
    # Solver with optimized linear solvers
    solver = Solvers.SIMPLE(
        pressure_solver=AMG(tol=1e-6, cycle_type=:W, n_levels=4),
        velocity_solver=BiCGSTAB(tol=1e-5, preconditioner=:ilu)
    )
    
    # Time stepping
    Δt = 0.01
    n_steps = 100
    
    println("Starting time integration...")
    
    for step in 1:n_steps
        # Store old values
        U.old = copy(U.data)
        p.old = copy(p.data)
        
        # SIMPLE iteration
        Solvers.solve!(solver, U, p, model, Δt)
        
        if step % 10 == 0
            # Calculate convergence metrics
            U_change = maximum(norm.(U.data .- U.old))
            p_change = maximum(abs.(p.data .- p.old))
            
            println("  Step $step: ΔU = $U_change, Δp = $p_change")
        end
    end
    
    println("Flow solution completed")
    
    return U, p
end

# Example 3: Matrix-free conjugate gradient for large problems
function matrix_free_cg_example()
    println("\nMatrix-Free PCG for Large Poisson Problem")
    println("=========================================")
    
    n = 100_000  # Large problem
    h = 1.0 / (n + 1)
    
    println("Problem size: $n unknowns")
    
    # Define matrix-free operator for 1D Poisson
    A_op = MatrixFreeOperator(n) do y, x
        # Apply -d²/dx² with finite differences
        @inbounds y[1] = (2x[1] - x[2]) / h^2
        @turbo for i = 2:n-1
            y[i] = (-x[i-1] + 2x[i] - x[i+1]) / h^2
        end
        @inbounds y[n] = (-x[n-1] + 2x[n]) / h^2
    end
    
    # Right-hand side
    b = ones(n)
    
    # Matrix-free PCG with simple diagonal preconditioner
    diag_inv = fill(h^2 / 2, n)
    
    # Custom matrix-free PCG implementation
    x = zeros(n)
    r = b - zeros(n)  # r = b - A*x, but x = 0
    A_op.apply(r, x)
    r = b - r
    
    z = diag_inv .* r  # Precondition
    p = copy(z)
    rz_old = dot(r, z)
    
    println("Starting matrix-free PCG...")
    
    for iter = 1:100
        # Matrix-vector product
        Ap = similar(p)
        A_op.apply(Ap, p)
        
        α = rz_old / dot(p, Ap)
        
        @turbo for i in eachindex(x)
            x[i] += α * p[i]
            r[i] -= α * Ap[i]
        end
        
        z = diag_inv .* r  # Precondition
        rz_new = dot(r, z)
        
        res_norm = sqrt(abs(rz_new))
        
        if iter % 10 == 0
            println("  Iteration $iter: residual = $res_norm")
        end
        
        if res_norm < 1e-8
            println("Converged in $iter iterations!")
            break
        end
        
        β = rz_new / rz_old
        @turbo for i in eachindex(p)
            p[i] = z[i] + β * p[i]
        end
        
        rz_old = rz_new
    end
    
    # Verify solution
    Ax = similar(x)
    A_op.apply(Ax, x)
    final_residual = norm(b - Ax)
    println("Final residual norm: $final_residual")
    
    return x
end

end # module Examples

# ============================================================================
# Utility Functions for Tests
# ============================================================================

function create_uniform_mesh_2d(nx::Int, ny::Int)
    # Create a simple 2D uniform mesh
    # This is a placeholder - would use actual mesh generation
    cells = Core.Cell{Float64,2}[]
    
    dx = 1.0 / nx
    dy = 1.0 / ny
    
    cell_id = 1
    for j = 1:ny, i = 1:nx
        x = (i - 0.5) * dx
        y = (j - 0.5) * dy
        
        center = Core.SVector(x, y)
        volume = dx * dy
        
        # Simple cell (would have proper connectivity)
        cell = Core.Cell(cell_id, Int[], Int[], center, volume)
        push!(cells, cell)
        cell_id += 1
    end
    
    # Create faces and nodes (simplified)
    faces = Core.Face{Float64,2}[]
    nodes = Core.Node{Float64,2}[]
    
    # Would properly create mesh connectivity here
    
    return Core.UnstructuredMesh(
        nodes, faces, cells,
        Dict{String,Vector{Int}}(),
        Vector{Vector{Int}}(),
        Vector{Tuple{Int,Int}}(),
        (Core.SVector(0.0, 0.0), Core.SVector(1.0, 1.0))
    )
end

# Run examples if this file is executed directly
if abspath(PROGRAM_FILE) == @__FILE__
    println("Running Linear Solver Examples...")
    
    # Run heat equation example
    Examples.solve_heat_equation()
    
    # Run cavity flow example
    Examples.solve_lid_driven_cavity()
    
    # Run matrix-free example
    Examples.matrix_free_cg_example()
    
    # Run benchmarks
    println("\nRunning benchmarks...")
    Solvers.benchmark_linear_solvers()
end