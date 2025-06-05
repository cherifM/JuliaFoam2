# ============================================================================
# Phase 5: Convection-Diffusion
# ============================================================================

"""
Test 5.1: 1D Convection-Diffusion
Test combined convection and diffusion with analytical solution
"""
function test_convection_diffusion_1d()
    println("\n" * "="^60)
    println("TEST 5.1: 1D Convection-Diffusion")
    println("="^60)
    
    test_results = Dict{String, Bool}()
    
    # Steady convection-diffusion: U∂φ/∂x = α∂²φ/∂x²
    # BC: φ(0) = 0, φ(1) = 1
    # Analytical: φ(x) = (exp(Pe*x) - 1)/(exp(Pe) - 1), Pe = U/α
    
    n = 100
    mesh = create_unit_cube_mesh(n, 2, 2)
    
    # Test different Peclet numbers
    test_cases = [
        (U=0.1, α=0.1, name="Pe=1"),
        (U=1.0, α=0.1, name="Pe=10"),
        (U=10.0, α=0.1, name="Pe=100")
    ]
    
    for case in test_cases
        println("\n$(case.name): U=$(case.U), α=$(case.α)")
        
        # Velocity field (constant in x-direction)
        U_field = VectorField(:U, mesh,
                             [SVector(case.U, 0.0, 0.0) for _ in mesh.cells])
        
        # Scalar field
        φ = ScalarField(:phi, mesh, zeros(length(mesh.cells)))
        
        # Boundary conditions
        φ.boundary_conditions["left"] = DirichletBC((x,y,z,t) -> 0.0)
        φ.boundary_conditions["right"] = DirichletBC((x,y,z,t) -> 1.0)
        for patch in ["top", "bottom", "front", "back"]
            φ.boundary_conditions[patch] = NeumannBC((x,y,z,t) -> 0.0)
        end
        
        # Assemble system: div(U*φ) - div(α*grad(φ)) = 0
        # Using upwind for convection
        A_conv, b_conv = Numerics.fvm.div(U_field, φ, UpwindInterpolation())
        A_diff, b_diff = Numerics.fvm.laplacian(case.α, φ)
        
        A = A_conv - A_diff
        b = b_conv - b_diff
        
        # Solve
        solver = Solvers.BiCGSTAB(tol=1e-10)
        result = Solvers.solve(solver, A, b)
        
        test_results["conv_diff_$(case.name)_converged"] = result.converged
        
        # Compare with analytical
        φ.data .= result.x
        Pe = case.U / case.α
        
        errors = Float64[]
        for i in 1:length(mesh.cells)
            x = mesh.cells[i].center[1]
            if abs(Pe) < 1e-10
                analytical = x # Linear profile for Pe→0
            else
                analytical = (exp(Pe*x) - 1) / (exp(Pe) - 1)
            end
            push!(errors, abs(φ.data[i] - analytical))
        end
        
        max_error = maximum(errors)
        test_results["conv_diff_$(case.name)_accuracy"] = max_error < 0.1
        
        println(" Solver converged: $(result.converged)")
        println(" Max error: $(scientific_notation(max_error))")
    end
    
    return test_results
end
