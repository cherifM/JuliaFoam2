"""
    SolverDSL Module
    
    Provides domain-specific language for solver development with mathematical notation.
"""
module SolverDSL

export @solver, @physics, @equations, @fields, @algorithm, @customize
export @equation, @extend_solver, @composite_solver, @create_solver
export ScalarField, VectorField, TensorField

# Import physics types for DSL use
import ..Physics: IncompressibleFlow, CompressibleFlow, TurbulentFlow, HeatTransfer, MultiphaseFlow
import ..Physics: LaminarFlow, TransientFlow, SteadyFlow
import ..Physics: IncompressibleTurbulentFlow, CompressibleTurbulentFlow
import ..Physics: IncompressibleHeatTransfer, TurbulentHeatTransfer
import ..Physics: SIMPLEAlgorithm, PISOAlgorithm, PIMPLEAlgorithm, SIMPLECAlgorithm, PIMPLECAlgorithm
import ..Physics: ForwardEulerAlgorithm, BackwardEulerAlgorithm, CrankNicolsonAlgorithm
import ..Physics: ParallelSIMPLEAlgorithm, ParallelPISOAlgorithm, ParallelPIMPLEAlgorithm

# Field types
struct ScalarField
    name::String
    dimensions::Vector{Int}
    required::Bool
    properties::Bool
end

struct VectorField
    name::String
    dimensions::Vector{Int}
    required::Bool
    properties::Bool
end

struct TensorField
    name::String
    dimensions::Vector{Int}
    required::Bool
    properties::Bool
end

# Solver builder structure
mutable struct SolverBuilder
    name::Symbol
    physics::Vector{Symbol}
    equations::Dict{Symbol, Any}
    fields::Dict{Symbol, Any}
    algorithm::Dict{Symbol, Any}
    customizations::Dict{Symbol, Function}
end

SolverBuilder(name::Symbol) = SolverBuilder(
    name, Symbol[], Dict(), Dict(), Dict(), Dict()
)

"""
    @solver name block
    
Define a new solver with mathematical DSL.
"""
macro solver(name, block)
    quote
        local builder = SolverBuilder($(QuoteNode(name)))
        
        # Execute builder block
        let _builder = builder
            $(esc(block))
        end
        
        # Create solver module
        solver_module = create_solver_module(builder)
        
        # Create solver definition
        solver_def = SolverRegistry.SolverDefinition(
            builder.name,
            :custom,
            "Custom solver: $(builder.name)",
            builder.physics,
            builder.equations,
            collect(keys(filter(f -> f[2].required, builder.fields))),
            collect(keys(filter(f -> !f[2].required, builder.fields))),
            get(builder.algorithm, :type, :SIMPLE),
            solver_module,
            builder.algorithm
        )
        
        # Register solver - comment out for now to avoid circular dependencies
        # Will be registered manually after module loading
        println("✅ Solver $name defined successfully")
        
        solver_module
    end
end

"""
    @physics type
    
Specify physics model for the solver.
"""
macro physics(type)
    quote
        # Store physics reference for debugging
        physics_ref = $(esc(type))
        println("Physics reference: $physics_ref")
        physics_ref
    end
end

"""
    @fields block
    
Define required and optional fields.
"""
macro fields(block)
    quote
        $(esc(block))
    end
end

"""
    @equations block
    
Define governing equations with mathematical notation.
"""
macro equations(block)
    quote
        $(esc(block))
    end
end

"""
    @equation name expr
    
Define a single equation.
"""
macro equation(name, expr)
    quote
        _builder.equations[$(QuoteNode(name))] = $(string(expr))
    end
end

"""
    @algorithm block
    
Define solution algorithm and parameters.
"""
macro algorithm(block)
    quote
        $(esc(block))
    end
end

"""
    @customize block
    
Add custom functions to the solver.
"""
macro customize(block)
    quote
        $(esc(block))
    end
end

"""
    create_solver_module(builder::SolverBuilder)
    
Generate solver module from builder.
"""
function create_solver_module(builder::SolverBuilder)
    # Create module with solver implementation
    solver_module = Module(builder.name)
    
    # Add run function
    Core.eval(solver_module, quote
        using CFD
        
        function run(case, config)
            println("Running $($(QuoteNode(builder.name))) solver...")
            
            # Initialize fields
            fields = initialize_fields(case, config)
            
            # Main solution loop
            time = 0.0
            while time < get(config, :endTime, 1.0)
                # Time step
                dt = calculate_timestep(fields, config)
                
                # Solve equations
                solve_equations(fields, dt, config)
                
                # Update time
                time += dt
                
                # Write output
                if should_write(time, config)
                    write_fields(fields, time, case)
                end
                
                # Check convergence
                if check_convergence(fields, config)
                    println("✅ Converged at t=$time")
                    break
                end
            end
            
            return fields
        end
        
        # Placeholder implementations
        function initialize_fields(case, config)
            Dict{Symbol, Any}()
        end
        
        function calculate_timestep(fields, config)
            get(config, :deltaT, 0.01)
        end
        
        function solve_equations(fields, dt, config)
            # Implement equation solving
        end
        
        function should_write(time, config)
            false  # Placeholder
        end
        
        function write_fields(fields, time, case)
            # Implement field writing
        end
        
        function check_convergence(fields, config)
            false  # Placeholder
        end
    end)
    
    # Add custom functions from builder
    for (name, func) in builder.customizations
        Core.eval(solver_module, :($name = $func))
    end
    
    return solver_module
end

"""
    @extend_solver name from base add block
    
Extend an existing solver with modifications.
"""
macro extend_solver(name, from, base, add, block)
    quote
        # Get base solver
        base_solver = SolverRegistry.REGISTERED_SOLVERS[$(esc(base))]
        
        # Create new builder from base
        builder = SolverBuilder($(QuoteNode(name)))
        builder.physics = copy(base_solver.physics)
        builder.equations = copy(base_solver.equations)
        
        # Apply modifications
        let _builder = builder
            $(esc(block))
        end
        
        # Create extended solver
        @solver $(QuoteNode(name)) begin
            # Inherited properties are already in builder
        end
    end
end

"""
    @composite_solver name combine solvers coupling method
    
Create a solver that combines multiple solvers.
"""
macro composite_solver(name, combine, solvers, coupling, method)
    quote
        # Create composite solver
        @solver $(QuoteNode(name)) begin
            # Combine physics from all solvers
            for solver_name in $(esc(solvers))
                solver = SolverRegistry.REGISTERED_SOLVERS[solver_name]
                append!(_builder.physics, solver.physics)
                merge!(_builder.equations, solver.equations)
            end
            
            # Set coupling method
            _builder.algorithm[:coupling] = $(esc(method))
        end
    end
end

"""
    @create_solver name based_on base modify block
    
Quick solver creation based on existing solver.
"""
macro create_solver(name, based_on, base, modify, block)
    quote
        @extend_solver $(QuoteNode(name)) from $(esc(base)) add $(esc(block))
    end
end

# Mathematical operators for equations
const ∂ = :∂
const ∇ = :∇
const ∇² = :∇²
const ⊗ = :⊗

# Field creation helpers
function ScalarField(name::String; required=true, properties=false)
    ScalarField(name, [0, 0, 0, 0, 0, 0, 0], required, properties)
end

function VectorField(name::String; required=true, properties=false)
    VectorField(name, [0, 1, -1, 0, 0, 0, 0], required, properties)
end

function TensorField(name::String; required=true, properties=false)
    TensorField(name, [0, 2, -2, 0, 0, 0, 0], required, properties)
end

# Boundary condition helpers
struct WallFunction
    type::Symbol
    value::Any
end

wallFunction(; type, value) = WallFunction(type, value)

# Common wall functions
kqRWallFunction() = WallFunction(:kqRWallFunction, nothing)
epsilonWallFunction() = WallFunction(:epsilonWallFunction, nothing)
nutkWallFunction() = WallFunction(:nutkWallFunction, nothing)

end # module