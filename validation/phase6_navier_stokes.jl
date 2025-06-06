# ============================================================================
# Phase 6: Navier-Stokes (Incompressible Flow)
# ============================================================================

"""
Test 6.1: Taylor-Green Vortex
2D decaying vortex with analytical solution
"""
function test_taylor_green_vortex()
    println("\n" * "="^60)
    println("TEST 6.1: Taylor-Green Vortex")
    println("="^60)
    
    test_results = Dict{String, Bool}()
    
    # 2D Taylor-Green vortex - analytical solution for Navier-Stokes
    # u(x,y,t) = -cos(x)sin(y)exp(-2νt)
    # v(x,y,t) = sin(x)cos(y)exp(-2νt)  
    # p(x,y,t) = -0.25(cos(2x) + cos(2y))exp(-4νt)
    # Satisfies: ∂𝐮/∂t + ∇⋅(𝐮𝐮) = -∇p + ν∇²𝐮
    
    n = 32
    L = 2π
    mesh = create_periodic_mesh_2d(n, n, L, L)
    
    ν = 0.01
    ρ = 1.0
    
    # Initial conditions
    U = VectorField(:U, mesh, Vector{SVector{3,Float64}}())
    p = ScalarField(:p, mesh, Float64[])
    
    for cell in mesh.cells
        x, y = cell.center[1], cell.center[2]
        u = -cos(x) * sin(y)
        v = sin(x) * cos(y)
        push!(U.data, SVector(u, v, 0.0))
        push!(p.data, -0.25 * (cos(2x) + cos(2y)))
    end
    
    U.old = copy(U.data)
    p.old = copy(p.data)
    
    # Time stepping with PISO
    dt = 0.01
    t_end = 0.5
    n_steps = Int(t_end / dt)
    
    model = Physics.Incompressible(ρ, ν)
    piso_solver = Physics.PISO(
        pressure_solver=Solvers.PCG(tol=1e-8),
        velocity_solver=Solvers.BiCGSTAB(tol=1e-8),
        nCorrectors=2
    )
    
    errors_u = Float64[]
    errors_p = Float64[]
    times = Float64[]
    
    t = 0.0
    for step in 1:n_steps
        # Analytical solution at current time
        decay_factor_u = exp(-2*ν*t)
        decay_factor_p = exp(-4*ν*t)
        
        # Store current time point for plotting
        if step % 10 == 0
            push!(times, t)
            
            # Check against analytical
            error_u_max = 0.0
            error_p_max = 0.0
            
            for i in 1:length(mesh.cells)
                x, y = mesh.cells[i].center[1], mesh.cells[i].center[2]
                
                # Analytical velocity
                u_analytical = -cos(x) * sin(y) * decay_factor_u
                v_analytical = sin(x) * cos(y) * decay_factor_u
                U_analytical = SVector(u_analytical, v_analytical, 0.0)
                
                # Analytical pressure
                p_analytical = -0.25 * (cos(2x) + cos(2y)) * decay_factor_p
                
                # Errors
                error_u = norm(U.data[i] - U_analytical)
                error_p = abs(p.data[i] - p_analytical)
                
                error_u_max = max(error_u_max, error_u)
                error_p_max = max(error_p_max, error_p)
            end
            
            push!(errors_u, error_u_max)
            push!(errors_p, error_p_max)
            
            println("t=$t: max U error = $(scientific_notation(error_u_max)), max p error = $(scientific_notation(error_p_max))")
        end
        
        # Solve one timestep
        Physics.solve_timestep(piso_solver, model, U, p, mesh, dt)
        t += dt
    end
    
    # Check that errors remain bounded
    test_results["tg_velocity_bounded"] = all(e -> e < 0.01, errors_u)
    test_results["tg_pressure_bounded"] = all(e -> e < 0.01, errors_p)
    
    # Check that solution is stable
    test_results["tg_stable"] = !any(isnan, U.data) && !any(isnan, p.data)
    
    return test_results, times, errors_u, errors_p
end
