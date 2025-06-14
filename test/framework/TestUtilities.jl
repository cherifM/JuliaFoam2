"""
    TestUtilities Module
    
    Helper functions and utilities for CFD testing including mesh generation,
    field creation, and common test operations.
"""
module TestUtilities

export create_test_mesh, create_test_field, create_test_case
export generate_analytical_solution, create_boundary_conditions
export setup_test_environment, cleanup_test_environment
export compare_solutions, calculate_errors, create_convergence_study

using LinearAlgebra
using Printf

# ============================================================================
# TEST MESH GENERATION
# ============================================================================

"""
    create_test_mesh(; nx=10, ny=10, nz=1, Lx=1.0, Ly=1.0, Lz=1.0)
    
Create simple structured test mesh for validation.
"""
function create_test_mesh(; nx::Int=10, ny::Int=10, nz::Int=1, 
                          Lx::Float64=1.0, Ly::Float64=1.0, Lz::Float64=1.0)
    
    # Grid spacing
    dx = Lx / nx
    dy = Ly / ny
    dz = Lz / nz
    
    # Cell centers
    x_centers = [i * dx - dx/2 for i in 1:nx]
    y_centers = [j * dy - dy/2 for j in 1:ny] 
    z_centers = [k * dz - dz/2 for k in 1:nz]
    
    # Create mesh structure
    mesh = Dict{Symbol, Any}(
        :nx => nx, :ny => ny, :nz => nz,
        :Lx => Lx, :Ly => Ly, :Lz => Lz,
        :dx => dx, :dy => dy, :dz => dz,
        :x_centers => x_centers,
        :y_centers => y_centers,
        :z_centers => z_centers,
        :nCells => nx * ny * nz,
        :is_structured => true,
        :dimension => nz == 1 ? 2 : 3,
        :exists => true
    )
    
    # Add connectivity information
    mesh[:cell_volumes] = fill(dx * dy * dz, nx * ny * nz)
    
    # Add boundary patches
    mesh[:boundary_patches] = Dict(
        :inlet => Dict(:type => "patch", :faces => []),
        :outlet => Dict(:type => "patch", :faces => []),
        :walls => Dict(:type => "wall", :faces => []),
        :empty => Dict(:type => "empty", :faces => [])  # For 2D cases
    )
    
    return mesh
end

"""
    create_test_mesh_1d(n::Int, L::Float64)
    
Create 1D test mesh for simple validation cases.
"""
function create_test_mesh_1d(n::Int, L::Float64)
    dx = L / n
    x_centers = [i * dx - dx/2 for i in 1:n]
    
    return Dict{Symbol, Any}(
        :nx => n, :ny => 1, :nz => 1,
        :Lx => L, :dx => dx,
        :x_centers => x_centers,
        :nCells => n,
        :dimension => 1,
        :cell_volumes => fill(dx, n),
        :exists => true
    )
end

# ============================================================================
# TEST FIELD CREATION
# ============================================================================

"""
    create_test_field(mesh, field_type::Symbol; initial_value=0.0)
    
Create test field with specified initial value.
"""
function create_test_field(mesh, field_type::Symbol; initial_value=0.0)
    nCells = mesh[:nCells]
    
    if field_type == :scalar
        data = fill(Float64(initial_value), nCells)
    elseif field_type == :vector
        if isa(initial_value, Number)
            data = [Float64[initial_value, 0.0, 0.0] for _ in 1:nCells]
        else
            data = [Float64.(initial_value) for _ in 1:nCells]
        end
    else
        error("Unsupported field type: $field_type")
    end
    
    field = Dict{Symbol, Any}(
        :name => string(field_type) * "_field",
        :type => field_type,
        :data => data,
        :mesh => mesh,
        :boundary_conditions => Dict{Symbol, Any}()
    )
    
    return field
end

"""
    create_test_velocity_field(mesh; u_inlet=1.0)
    
Create test velocity field with inlet condition.
"""
function create_test_velocity_field(mesh; u_inlet::Float64=1.0)
    field = create_test_field(mesh, :vector; initial_value=[u_inlet, 0.0, 0.0])
    
    # Add typical boundary conditions
    field[:boundary_conditions] = Dict(
        :inlet => Dict(:type => "fixedValue", :value => [u_inlet, 0.0, 0.0]),
        :outlet => Dict(:type => "zeroGradient"),
        :walls => Dict(:type => "noSlip", :value => [0.0, 0.0, 0.0]),
        :empty => Dict(:type => "empty")
    )
    
    return field
end

"""
    create_test_pressure_field(mesh; p_outlet=0.0)
    
Create test pressure field with outlet condition.
"""
function create_test_pressure_field(mesh; p_outlet::Float64=0.0)
    field = create_test_field(mesh, :scalar; initial_value=p_outlet)
    
    # Add typical boundary conditions
    field[:boundary_conditions] = Dict(
        :inlet => Dict(:type => "zeroGradient"),
        :outlet => Dict(:type => "fixedValue", :value => p_outlet),
        :walls => Dict(:type => "zeroGradient"),
        :empty => Dict(:type => "empty")
    )
    
    return field
end

# ============================================================================
# TEST CASE CREATION
# ============================================================================

"""
    create_test_case(case_name::String, mesh_params::Dict, physics::Symbol)
    
Create complete test case with mesh, fields, and configuration.
"""
function create_test_case(case_name::String, mesh_params::Dict, physics::Symbol)
    # Create mesh
    mesh = create_test_mesh(; mesh_params...)
    
    # Create fields based on physics
    fields = Dict{Symbol, Any}()
    
    if physics == :incompressible_flow
        fields[:U] = create_test_velocity_field(mesh)
        fields[:p] = create_test_pressure_field(mesh)
    elseif physics == :heat_transfer
        fields[:T] = create_test_field(mesh, :scalar; initial_value=300.0)
        fields[:T][:boundary_conditions] = Dict(
            :hot_wall => Dict(:type => "fixedValue", :value => 400.0),
            :cold_wall => Dict(:type => "fixedValue", :value => 300.0),
            :insulated => Dict(:type => "zeroGradient")
        )
    elseif physics == :diffusion
        fields[:phi] = create_test_field(mesh, :scalar; initial_value=0.0)
        fields[:phi][:boundary_conditions] = Dict(
            :left => Dict(:type => "fixedValue", :value => 1.0),
            :right => Dict(:type => "fixedValue", :value => 0.0),
            :walls => Dict(:type => "zeroGradient")
        )
    end
    
    # Create test case structure
    test_case = Dict{Symbol, Any}(
        :name => case_name,
        :mesh => mesh,
        :fields => fields,
        :physics => physics,
        :properties => Dict(
            :nu => 1e-6,  # Kinematic viscosity
            :alpha => 1e-7,  # Thermal diffusivity
            :rho => 1000.0   # Density
        )
    )
    
    return test_case
end

# ============================================================================
# ANALYTICAL SOLUTIONS
# ============================================================================

"""
    generate_analytical_solution(problem::Symbol, mesh, params::Dict)
    
Generate analytical solutions for common test problems.
"""
function generate_analytical_solution(problem::Symbol, mesh, params::Dict)
    if problem == :poiseuille_flow
        return generate_poiseuille_solution(mesh, params)
    elseif problem == :couette_flow
        return generate_couette_solution(mesh, params)
    elseif problem == :heat_conduction_1d
        return generate_heat_conduction_1d_solution(mesh, params)
    elseif problem == :diffusion_1d
        return generate_diffusion_1d_solution(mesh, params)
    else
        error("Unknown analytical problem: $problem")
    end
end

"""
    generate_poiseuille_solution(mesh, params)
    
Generate analytical Poiseuille flow solution: u(y) = u_max * (1 - (2y/H)^2)
"""
function generate_poiseuille_solution(mesh, params)
    H = get(params, :channel_height, 1.0)
    u_max = get(params, :u_max, 1.0)
    
    # Get cell centers
    y_centers = mesh[:y_centers]
    nx, ny = mesh[:nx], mesh[:ny]
    
    # Initialize velocity field
    U_analytical = zeros(Float64, nx, ny, 3)
    
    for j in 1:ny
        y = y_centers[j]
        # Parabolic velocity profile
        u_val = u_max * (1.0 - (2.0 * y / H)^2)
        
        for i in 1:nx
            U_analytical[i, j, 1] = u_val  # x-velocity
            U_analytical[i, j, 2] = 0.0    # y-velocity  
            U_analytical[i, j, 3] = 0.0    # z-velocity
        end
    end
    
    # Flatten to match field format
    nCells = mesh[:nCells]
    U_flat = [Float64[U_analytical[i, j, 1], U_analytical[i, j, 2], U_analytical[i, j, 3]] 
              for i in 1:nx for j in 1:ny]
    
    return U_flat[1:nCells]
end

"""
    generate_couette_solution(mesh, params)
    
Generate analytical Couette flow solution: u(y) = U_wall * y / H
"""
function generate_couette_solution(mesh, params)
    H = get(params, :gap_height, 1.0)
    U_wall = get(params, :wall_velocity, 1.0)
    
    y_centers = mesh[:y_centers]
    nx, ny = mesh[:nx], mesh[:ny]
    nCells = mesh[:nCells]
    
    U_analytical = [Float64[U_wall * y_centers[((i-1)*ny + j - 1) % ny + 1] / H, 0.0, 0.0] 
                    for i in 1:nx for j in 1:ny]
    
    return U_analytical[1:nCells]
end

"""
    generate_heat_conduction_1d_solution(mesh, params)
    
Generate 1D steady heat conduction: T(x) = T1 + (T2-T1)*x/L
"""
function generate_heat_conduction_1d_solution(mesh, params)
    T1 = get(params, :T_left, 400.0)
    T2 = get(params, :T_right, 300.0)
    L = mesh[:Lx]
    
    x_centers = mesh[:x_centers]
    
    T_analytical = [T1 + (T2 - T1) * x / L for x in x_centers]
    
    return T_analytical
end

"""
    generate_diffusion_1d_solution(mesh, params)
    
Generate 1D transient diffusion solution (if analytical form available).
"""
function generate_diffusion_1d_solution(mesh, params)
    # Placeholder for 1D diffusion analytical solution
    # For now, return linear profile
    phi1 = get(params, :phi_left, 1.0)
    phi2 = get(params, :phi_right, 0.0)
    L = mesh[:Lx]
    
    x_centers = mesh[:x_centers]
    
    phi_analytical = [phi1 + (phi2 - phi1) * x / L for x in x_centers]
    
    return phi_analytical
end

# ============================================================================
# SOLUTION COMPARISON AND ERROR ANALYSIS
# ============================================================================

"""
    compare_solutions(numerical, analytical; rtol=1e-6)
    
Compare numerical and analytical solutions with comprehensive error analysis.
"""
function compare_solutions(numerical, analytical; rtol::Float64=1e-6)
    if length(numerical) != length(analytical)
        error("Solutions must have same length")
    end
    
    # Handle vector fields
    if isa(numerical[1], AbstractArray)
        # Vector field comparison
        num_flat = vcat([sol for sol in numerical]...)
        ana_flat = vcat([sol for sol in analytical]...)
    else
        # Scalar field comparison
        num_flat = numerical
        ana_flat = analytical
    end
    
    # Calculate errors
    errors = calculate_errors(num_flat, ana_flat)
    
    # Test if within tolerance
    passed = errors[:relative_l2] < rtol
    
    return (
        passed = passed,
        errors = errors,
        tolerance = rtol
    )
end

"""
    calculate_errors(numerical, analytical)
    
Calculate comprehensive error metrics.
"""
function calculate_errors(numerical::Vector{Float64}, analytical::Vector{Float64})
    diff = numerical - analytical
    
    # Error norms
    l1_error = sum(abs.(diff)) / length(diff)
    l2_error = sqrt(sum(diff.^2) / length(diff))
    linf_error = maximum(abs.(diff))
    
    # Relative errors
    ana_norm = sqrt(sum(analytical.^2) / length(analytical))
    relative_l1 = l1_error / (ana_norm + 1e-16)
    relative_l2 = l2_error / (ana_norm + 1e-16)
    relative_linf = linf_error / (maximum(abs.(analytical)) + 1e-16)
    
    return Dict(
        :l1 => l1_error,
        :l2 => l2_error,
        :linf => linf_error,
        :relative_l1 => relative_l1,
        :relative_l2 => relative_l2,
        :relative_linf => relative_linf,
        :max_absolute_error => linf_error
    )
end

"""
    create_convergence_study(mesh_sizes, solver_function, analytical_function; 
                           problem_params=Dict())
    
Create convergence study with multiple mesh refinements.
"""
function create_convergence_study(mesh_sizes::Vector{Int}, 
                                 solver_function::Function,
                                 analytical_function::Function;
                                 problem_params::Dict=Dict())
    
    errors = Float64[]
    mesh_spacings = Float64[]
    
    for n in mesh_sizes
        # Create mesh
        mesh = create_test_mesh(nx=n, ny=n)
        dx = mesh[:dx]
        
        # Solve numerical problem
        numerical_solution = solver_function(mesh, problem_params)
        
        # Get analytical solution
        analytical_solution = analytical_function(mesh, problem_params)
        
        # Calculate error
        error_metrics = calculate_errors(numerical_solution, analytical_solution)
        l2_error = error_metrics[:l2]
        
        push!(errors, l2_error)
        push!(mesh_spacings, dx)
        
        @printf "Mesh: %dx%d, h=%.4f, L2 error=%.2e\n" n n dx l2_error
    end
    
    # Calculate convergence rates
    convergence_rates = Float64[]
    for i in 1:length(errors)-1
        rate = log(errors[i] / errors[i+1]) / log(mesh_spacings[i] / mesh_spacings[i+1])
        push!(convergence_rates, rate)
    end
    
    return Dict(
        :mesh_sizes => mesh_sizes,
        :mesh_spacings => mesh_spacings,
        :errors => errors,
        :convergence_rates => convergence_rates,
        :mean_convergence_rate => isempty(convergence_rates) ? 0.0 : mean(convergence_rates)
    )
end

# ============================================================================
# TEST ENVIRONMENT MANAGEMENT
# ============================================================================

"""
    setup_test_environment()
    
Setup test environment with temporary directories and configuration.
"""
function setup_test_environment()
    # Create temporary test directory
    test_dir = mktempdir(prefix="cfd_test_")
    
    # Set environment variables
    ENV["CFD_TEST_DIR"] = test_dir
    ENV["CFD_TEST_MODE"] = "true"
    
    @info "Test environment setup" test_directory=test_dir
    
    return test_dir
end

"""
    cleanup_test_environment()
    
Clean up test environment and temporary files.
"""
function cleanup_test_environment()
    if haskey(ENV, "CFD_TEST_DIR")
        test_dir = ENV["CFD_TEST_DIR"]
        
        try
            rm(test_dir, recursive=true, force=true)
            @info "Test environment cleaned up" test_directory=test_dir
        catch e
            @warn "Failed to cleanup test directory" error=e test_directory=test_dir
        end
        
        delete!(ENV, "CFD_TEST_DIR")
        delete!(ENV, "CFD_TEST_MODE")
    end
end

# ============================================================================
# BOUNDARY CONDITION UTILITIES
# ============================================================================

"""
    create_boundary_conditions(bc_types::Dict)
    
Create boundary condition objects for testing.
"""
function create_boundary_conditions(bc_types::Dict)
    bcs = Dict{Symbol, Any}()
    
    for (patch_name, bc_spec) in bc_types
        if isa(bc_spec, Dict)
            bc_type = bc_spec[:type]
            bc_value = get(bc_spec, :value, 0.0)
            
            if bc_type == "fixedValue"
                bcs[patch_name] = FixedValueBC(bc_value)
            elseif bc_type == "zeroGradient"
                bcs[patch_name] = ZeroGradientBC()
            elseif bc_type == "noSlip"
                bcs[patch_name] = NoSlipWallBC()
            else
                @warn "Unknown boundary condition type: $bc_type"
            end
        else
            @warn "Invalid boundary condition specification for patch: $patch_name"
        end
    end
    
    return bcs
end

end # module TestUtilities