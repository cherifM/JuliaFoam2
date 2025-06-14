"""
    TestData Module
    
    Test data generators for CFD validation including analytical solutions,
    benchmark cases, and synthetic test data.
"""
module TestData

export generate_test_data, BenchmarkCase, AnalyticalSolution
export taylor_green_vortex, poiseuille_flow, couette_flow, heat_conduction_1d
export lid_driven_cavity, backward_facing_step, channel_flow
export generate_turbulent_data, generate_mesh_convergence_data

using LinearAlgebra
using Printf

# ============================================================================
# BENCHMARK CASE TYPES
# ============================================================================

"""
    AnalyticalSolution
    
Container for analytical solution data.
"""
struct AnalyticalSolution
    name::String
    description::String
    domain::Dict{Symbol, Float64}
    parameters::Dict{Symbol, Float64}
    solution_function::Function
    error_norms::Dict{Symbol, Float64}
end

"""
    BenchmarkCase
    
Container for benchmark case data and validation criteria.
"""
struct BenchmarkCase
    name::String
    description::String
    domain::Dict{Symbol, Any}
    initial_conditions::Dict{Symbol, Any}
    boundary_conditions::Dict{Symbol, Any}
    material_properties::Dict{Symbol, Float64}
    reference_data::Union{Dict, Nothing}
    validation_criteria::Dict{Symbol, Float64}
end

# ============================================================================
# ANALYTICAL SOLUTIONS
# ============================================================================

"""
    taylor_green_vortex(x, y, t; U0=1.0, L=1.0, nu=0.01)
    
Generate Taylor-Green vortex analytical solution.
"""
function taylor_green_vortex(x::Float64, y::Float64, t::Float64; 
                           U0::Float64=1.0, L::Float64=1.0, nu::Float64=0.01)
    
    # Decay factor
    decay = exp(-2.0 * nu * t / L^2)
    
    # Velocity components
    u = U0 * sin(x/L) * cos(y/L) * decay
    v = -U0 * cos(x/L) * sin(y/L) * decay
    w = 0.0
    
    # Pressure (assuming unit density)
    p = -0.25 * U0^2 * (cos(2*x/L) + cos(2*y/L)) * decay^2
    
    return (U = [u, v, w], p = p)
end

"""
    poiseuille_flow(y; U_max=1.0, H=1.0)
    
Generate Poiseuille flow analytical solution.
"""
function poiseuille_flow(y::Float64; U_max::Float64=1.0, H::Float64=1.0)
    # Parabolic velocity profile: u(y) = U_max * (1 - (2y/H)^2)
    u = U_max * (1.0 - (2.0 * y / H)^2)
    v = 0.0
    w = 0.0
    
    # Pressure gradient (constant)
    dp_dx = -8.0 * nu * U_max / H^2  # Assuming nu available in scope
    
    return (U = [u, v, w], dp_dx = dp_dx)
end

"""
    couette_flow(y; U_wall=1.0, H=1.0)
    
Generate Couette flow analytical solution.
"""
function couette_flow(y::Float64; U_wall::Float64=1.0, H::Float64=1.0)
    # Linear velocity profile: u(y) = U_wall * y / H
    u = U_wall * y / H
    v = 0.0
    w = 0.0
    
    return (U = [u, v, w])
end

"""
    heat_conduction_1d(x; T_left=400.0, T_right=300.0, L=1.0)
    
Generate 1D steady heat conduction analytical solution.
"""
function heat_conduction_1d(x::Float64; T_left::Float64=400.0, T_right::Float64=300.0, L::Float64=1.0)
    # Linear temperature profile: T(x) = T_left + (T_right - T_left) * x / L
    T = T_left + (T_right - T_left) * x / L
    
    # Heat flux (constant)
    q = -(T_right - T_left) / L  # Assuming unit thermal conductivity
    
    return (T = T, q = q)
end

# ============================================================================
# BENCHMARK CASE GENERATORS
# ============================================================================

"""
    generate_lid_driven_cavity_case(Re=100; L=1.0, U_lid=1.0)
    
Generate lid-driven cavity benchmark case.
"""
function generate_lid_driven_cavity_case(Re::Float64=100.0; L::Float64=1.0, U_lid::Float64=1.0)
    
    # Material properties
    nu = U_lid * L / Re
    rho = 1.0
    
    # Domain
    domain = Dict(
        :Lx => L, :Ly => L, :Lz => 0.1 * L,
        :nx => 64, :ny => 64, :nz => 1
    )
    
    # Initial conditions
    initial_conditions = Dict(
        :U => [0.0, 0.0, 0.0],
        :p => 0.0
    )
    
    # Boundary conditions
    boundary_conditions = Dict(
        :top => Dict(:type => "fixedValue", :U => [U_lid, 0.0, 0.0], :p => "zeroGradient"),
        :bottom => Dict(:type => "noSlip", :U => [0.0, 0.0, 0.0], :p => "zeroGradient"),
        :left => Dict(:type => "noSlip", :U => [0.0, 0.0, 0.0], :p => "zeroGradient"),
        :right => Dict(:type => "noSlip", :U => [0.0, 0.0, 0.0], :p => "zeroGradient"),
        :front => Dict(:type => "empty"),
        :back => Dict(:type => "empty")
    )
    
    # Material properties
    material_properties = Dict(
        :nu => nu,
        :rho => rho
    )
    
    # Reference data (simplified - in practice would be from literature)
    reference_data = Dict(
        :primary_vortex_center => [0.6, 0.75],  # Approximate for Re=100
        :primary_vortex_strength => 0.12,
        :secondary_vortices => 2
    )
    
    # Validation criteria
    validation_criteria = Dict(
        :mass_conservation_error => 1e-12,
        :velocity_centerline_error => 0.05,
        :pressure_reference_error => 0.1
    )
    
    return BenchmarkCase(
        "Lid-Driven Cavity Re=$Re",
        "2D lid-driven cavity flow with moving top wall",
        domain, initial_conditions, boundary_conditions,
        material_properties, reference_data, validation_criteria
    )
end

"""
    generate_backward_facing_step_case(Re=800; H=1.0, expansion_ratio=2.0)
    
Generate backward-facing step benchmark case.
"""
function generate_backward_facing_step_case(Re::Float64=800.0; H::Float64=1.0, expansion_ratio::Float64=2.0)
    
    U_inlet = 1.0
    nu = U_inlet * H / Re
    
    # Domain (step geometry)
    domain = Dict(
        :Lx => 20.0 * H,  # Long channel for flow development
        :Ly => expansion_ratio * H,
        :Lz => 0.1 * H,
        :step_height => H,
        :step_location => 5.0 * H,
        :nx => 200, :ny => 60, :nz => 1
    )
    
    # Initial conditions
    initial_conditions = Dict(
        :U => [U_inlet, 0.0, 0.0],
        :p => 0.0
    )
    
    # Boundary conditions
    boundary_conditions = Dict(
        :inlet => Dict(:type => "fixedValue", :U => [U_inlet, 0.0, 0.0], :p => "zeroGradient"),
        :outlet => Dict(:type => "zeroGradient", :U => "zeroGradient", :p => "fixedValue", :p_value => 0.0),
        :walls => Dict(:type => "noSlip", :U => [0.0, 0.0, 0.0], :p => "zeroGradient"),
        :step => Dict(:type => "noSlip", :U => [0.0, 0.0, 0.0], :p => "zeroGradient"),
        :front => Dict(:type => "empty"),
        :back => Dict(:type => "empty")
    )
    
    # Material properties
    material_properties = Dict(
        :nu => nu,
        :rho => 1.0
    )
    
    # Reference data
    reference_data = Dict(
        :reattachment_length => 6.28 * H,  # For Re=800, expansion ratio=2
        :recirculation_zones => 1,
        :max_recirculation_velocity => -0.15 * U_inlet
    )
    
    # Validation criteria
    validation_criteria = Dict(
        :reattachment_length_error => 0.1,
        :mass_conservation_error => 1e-10,
        :recirculation_strength_error => 0.2
    )
    
    return BenchmarkCase(
        "Backward-Facing Step Re=$Re",
        "2D backward-facing step with recirculation",
        domain, initial_conditions, boundary_conditions,
        material_properties, reference_data, validation_criteria
    )
end

"""
    generate_channel_flow_case(Re=4000; H=1.0, L=10.0)
    
Generate turbulent channel flow benchmark case.
"""
function generate_channel_flow_case(Re::Float64=4000.0; H::Float64=1.0, L::Float64=10.0)
    
    U_bulk = 1.0
    nu = U_bulk * H / Re
    
    # Domain
    domain = Dict(
        :Lx => L,
        :Ly => H,
        :Lz => 0.2 * H,
        :nx => 128, :ny => 64, :nz => 8
    )
    
    # Initial conditions with turbulent fluctuations
    initial_conditions = Dict(
        :U => [U_bulk, 0.0, 0.0],
        :p => 0.0,
        :k => 0.1,  # Turbulent kinetic energy
        :epsilon => 0.01  # Dissipation rate
    )
    
    # Boundary conditions
    boundary_conditions = Dict(
        :inlet => Dict(
            :type => "turbulentInlet", 
            :U => [1.5 * U_bulk, 0.0, 0.0],  # Parabolic profile
            :k => "turbulentIntensity",
            :epsilon => "turbulentMixingLength",
            :intensity => 0.05,
            :mixing_length => 0.07 * H
        ),
        :outlet => Dict(:type => "zeroGradient", :p => "fixedValue", :p_value => 0.0),
        :walls => Dict(
            :type => "wallFunction",
            :U => [0.0, 0.0, 0.0],
            :k => "kqRWallFunction",
            :epsilon => "epsilonWallFunction"
        ),
        :front => Dict(:type => "cyclic"),
        :back => Dict(:type => "cyclic")
    )
    
    # Material properties
    material_properties = Dict(
        :nu => nu,
        :rho => 1.0
    )
    
    # Reference data (DNS/experimental)
    reference_data = Dict(
        :friction_coefficient => 0.0067,  # Approximate for Re=4000
        :centerline_velocity => 1.27 * U_bulk,
        :rms_velocity_fluctuations => [0.1, 0.05, 0.02]  # u', v', w' rms
    )
    
    # Validation criteria
    validation_criteria = Dict(
        :friction_coefficient_error => 0.1,
        :velocity_profile_error => 0.05,
        :turbulence_intensity_error => 0.15
    )
    
    return BenchmarkCase(
        "Turbulent Channel Flow Re=$Re",
        "3D turbulent channel flow with wall functions",
        domain, initial_conditions, boundary_conditions,
        material_properties, reference_data, validation_criteria
    )
end

# ============================================================================
# TURBULENT DATA GENERATORS
# ============================================================================

"""
    generate_turbulent_data(n_points=1000; intensity=0.05, length_scale=0.1)
    
Generate synthetic turbulent velocity fluctuations.
"""
function generate_turbulent_data(n_points::Int=1000; 
                                intensity::Float64=0.05, 
                                length_scale::Float64=0.1)
    
    # Generate random fluctuations with specified intensity
    u_prime = intensity * randn(n_points)
    v_prime = intensity * randn(n_points) * 0.7  # Anisotropic
    w_prime = intensity * randn(n_points) * 0.5
    
    # Apply correlation (simplified)
    # In practice, would use proper turbulence generation methods
    for i in 2:n_points
        correlation = exp(-1.0 / (length_scale * 10))
        u_prime[i] = correlation * u_prime[i-1] + sqrt(1 - correlation^2) * u_prime[i]
        v_prime[i] = correlation * v_prime[i-1] + sqrt(1 - correlation^2) * v_prime[i]
        w_prime[i] = correlation * w_prime[i-1] + sqrt(1 - correlation^2) * w_prime[i]
    end
    
    # Calculate turbulence statistics
    tke = 0.5 * (var(u_prime) + var(v_prime) + var(w_prime))
    dissipation = 0.09 * tke^1.5 / length_scale  # k-ε model estimate
    
    return Dict(
        :u_prime => u_prime,
        :v_prime => v_prime,
        :w_prime => w_prime,
        :tke => tke,
        :dissipation => dissipation,
        :intensity => intensity,
        :length_scale => length_scale
    )
end

# ============================================================================
# MESH CONVERGENCE DATA
# ============================================================================

"""
    generate_mesh_convergence_data(mesh_sizes; problem=:poiseuille)
    
Generate mesh convergence study data for specified problem.
"""
function generate_mesh_convergence_data(mesh_sizes::Vector{Int}; problem::Symbol=:poiseuille)
    
    convergence_data = Dict{Symbol, Vector{Float64}}(
        :mesh_sizes => Float64.(mesh_sizes),
        :h_values => Float64[],
        :l1_errors => Float64[],
        :l2_errors => Float64[],
        :linf_errors => Float64[]
    )
    
    for n in mesh_sizes
        h = 1.0 / n  # Characteristic mesh size
        push!(convergence_data[:h_values], h)
        
        if problem == :poiseuille
            # Simulate errors for Poiseuille flow (should be 2nd order)
            l2_error = 0.1 * h^2 + 0.01 * h^3  # Leading error term + higher order
            l1_error = l2_error * 0.8
            linf_error = l2_error * 1.5
        elseif problem == :heat_conduction
            # Linear problem should have exact solution on linear elements
            l2_error = 1e-14 + 0.001 * h^2  # Machine precision + discretization
            l1_error = l2_error
            linf_error = l2_error * 2
        elseif problem == :convection_diffusion
            # Mixed order depending on Peclet number
            Pe = 10.0  # Peclet number
            if Pe * h > 2.0  # Convection dominated
                l2_error = 0.5 * h + 0.1 * h^2
            else  # Diffusion dominated
                l2_error = 0.1 * h^2
            end
            l1_error = l2_error * 0.9
            linf_error = l2_error * 1.2
        else
            # Default quadratic convergence
            l2_error = 0.1 * h^2
            l1_error = l2_error * 0.8
            linf_error = l2_error * 1.5
        end
        
        push!(convergence_data[:l1_errors], l1_error)
        push!(convergence_data[:l2_errors], l2_error)
        push!(convergence_data[:linf_errors], linf_error)
    end
    
    # Calculate convergence rates
    convergence_data[:l2_rates] = calculate_convergence_rates(
        convergence_data[:h_values], convergence_data[:l2_errors]
    )
    
    return convergence_data
end

"""
    calculate_convergence_rates(h_values, errors)
    
Calculate convergence rates from mesh size and error data.
"""
function calculate_convergence_rates(h_values::Vector{Float64}, errors::Vector{Float64})
    if length(h_values) != length(errors) || length(h_values) < 2
        return Float64[]
    end
    
    rates = Float64[]
    for i in 1:length(h_values)-1
        if errors[i] > 0 && errors[i+1] > 0 && h_values[i] > 0 && h_values[i+1] > 0
            rate = log(errors[i] / errors[i+1]) / log(h_values[i] / h_values[i+1])
            push!(rates, rate)
        else
            push!(rates, 0.0)
        end
    end
    
    return rates
end

# ============================================================================
# SYNTHETIC TEST DATA
# ============================================================================

"""
    generate_synthetic_solution(mesh, solution_type; parameters...)
    
Generate synthetic solution data for testing.
"""
function generate_synthetic_solution(mesh, solution_type::Symbol; parameters...)
    
    param_dict = Dict(parameters)
    nCells = mesh[:nCells]
    
    if solution_type == :polynomial
        degree = get(param_dict, :degree, 2)
        coeffs = get(param_dict, :coefficients, ones(degree + 1))
        
        # Generate polynomial solution on mesh
        x_centers = mesh[:x_centers]
        solution = [sum(coeffs[i] * x^(i-1) for i in 1:length(coeffs)) for x in x_centers]
        
    elseif solution_type == :sinusoidal
        amplitude = get(param_dict, :amplitude, 1.0)
        frequency = get(param_dict, :frequency, 1.0)
        
        x_centers = mesh[:x_centers]
        solution = [amplitude * sin(frequency * π * x) for x in x_centers]
        
    elseif solution_type == :exponential
        decay_rate = get(param_dict, :decay_rate, 1.0)
        amplitude = get(param_dict, :amplitude, 1.0)
        
        x_centers = mesh[:x_centers]
        solution = [amplitude * exp(-decay_rate * x) for x in x_centers]
        
    elseif solution_type == :gaussian
        center = get(param_dict, :center, 0.5)
        width = get(param_dict, :width, 0.1)
        amplitude = get(param_dict, :amplitude, 1.0)
        
        x_centers = mesh[:x_centers]
        solution = [amplitude * exp(-((x - center) / width)^2) for x in x_centers]
        
    else
        error("Unknown solution type: $solution_type")
    end
    
    return solution
end

"""
    generate_test_matrix(n; matrix_type=:tridiagonal, condition_number=100.0)
    
Generate test matrices for linear solver validation.
"""
function generate_test_matrix(n::Int; matrix_type::Symbol=:tridiagonal, condition_number::Float64=100.0)
    
    if matrix_type == :tridiagonal
        # Create symmetric tridiagonal matrix
        main_diag = 2.0 * ones(n)
        off_diag = -1.0 * ones(n-1)
        
        A = Tridiagonal(off_diag, main_diag, off_diag)
        
    elseif matrix_type == :poisson_1d
        # 1D Poisson matrix (discrete Laplacian)
        h = 1.0 / (n + 1)
        main_diag = 2.0 * ones(n) / h^2
        off_diag = -1.0 * ones(n-1) / h^2
        
        A = Tridiagonal(off_diag, main_diag, off_diag)
        
    elseif matrix_type == :random_spd
        # Random symmetric positive definite matrix
        B = randn(n, n)
        A = B' * B + I  # Ensure positive definite
        
        # Scale to achieve desired condition number
        eigenvals = eigvals(A)
        max_eigval = maximum(eigenvals)
        min_eigval = max_eigval / condition_number
        
        # Adjust smallest eigenvalue
        A = A + (min_eigval - minimum(eigenvals)) * I
        
    else
        error("Unknown matrix type: $matrix_type")
    end
    
    return Matrix(A)  # Convert to dense for testing
end

end # module TestData