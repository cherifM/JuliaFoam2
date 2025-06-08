"""
    SolverRegistry Module
    
    Manages solver registration, discovery, and usage in CFD.jl.
    Provides dual-mode architecture: simple usage for users, full control for developers.
"""
module SolverRegistry

export @register_solver, discover_solvers, solve, list_solvers, solver_info
export SolverDefinition, SolverMetadata

using TOML
# using OrderedCollections  # Temporarily commented out for testing

# Solver metadata structure
struct SolverMetadata
    name::String
    description::String
    version::String
    physics_types::Vector{String}
    algorithms::Vector{String}
    properties::Dict{Symbol, Any}
end

# Solver definition structure  
struct SolverDefinition
    name::Symbol
    type::Symbol  # :standard, :community, :custom
    description::String
    physics::Vector{Symbol}
    equations::Dict{Symbol, Any}
    required_fields::Vector{Symbol}
    optional_fields::Vector{Symbol}
    algorithm::Symbol
    implementation::Module
    metadata::Dict{Symbol, Any}
end

# Global solver registry
const REGISTERED_SOLVERS = Dict{Symbol, SolverDefinition}()  # Changed from OrderedDict for testing

# Standard solver paths
const SOLVER_PATHS = [
    joinpath(@__DIR__, "../solvers/standard/"),      # Built-in solvers
    joinpath(@__DIR__, "../solvers/community/"),     # Community contributions
    joinpath(homedir(), ".cfd/solvers/"),            # User's custom solvers
    joinpath(pwd(), "solvers/")                      # Project-specific
]

"""
    discover_solvers()
    
Auto-discover and load solvers from standard paths.
"""
function discover_solvers()
    println("🔍 Discovering CFD solvers...")
    
    for path in SOLVER_PATHS
        if isdir(path)
            load_solvers_from(path)
        end
    end
    
    println("✅ Found $(length(REGISTERED_SOLVERS)) solvers")
end

"""
    load_solvers_from(path::String)
    
Load all solvers from a directory.
"""
function load_solvers_from(path::String)
    for entry in readdir(path)
        solver_path = joinpath(path, entry)
        if isdir(solver_path)
            manifest_file = joinpath(solver_path, "solver.toml")
            if isfile(manifest_file)
                try
                    load_solver(solver_path, manifest_file)
                catch e
                    @warn "Failed to load solver from $solver_path" exception=e
                end
            end
        end
    end
end

"""
    load_solver(path::String, manifest::String)
    
Load a single solver from its manifest file.
"""
function load_solver(path::String, manifest::String)
    config = TOML.parsefile(manifest)
    
    # Load solver module
    solver_file = joinpath(path, config["main"])
    include(solver_file)
    
    # Module should have registered itself
end

"""
    @register_solver name definition
    
Register a solver in the global registry.
"""
macro register_solver(name, definition)
    quote
        local solver_def = $(esc(definition))
        REGISTERED_SOLVERS[$(QuoteNode(name))] = solver_def
        println("✅ Registered solver: ", $(QuoteNode(name)))
        export $(esc(name))
    end
end

"""
    solve(case_path::String; solver::Symbol, kwargs...)
    
User-friendly interface to run solvers.
"""
function solve(case_path::String; solver::Symbol, parallel::Int=1, time::Float64=Inf, kwargs...)
    # Check if solver exists
    if !haskey(REGISTERED_SOLVERS, solver)
        available = join(keys(REGISTERED_SOLVERS), ", ")
        error("Unknown solver: $solver. Available: $available")
    end
    
    solver_def = REGISTERED_SOLVERS[solver]
    
    # Load case
    case = load_case(case_path)
    
    # Validate required fields
    validate_case(case, solver_def)
    
    # Configure runtime
    config = merge(
        solver_def.metadata,
        Dict(:parallel => parallel, :endTime => time),
        kwargs
    )
    
    # Run solver
    println("""
    ╔═══════════════════════════════════════════╗
    ║         Running $(solver) Solver          ║
    ╚═══════════════════════════════════════════╝
    """)
    
    result = solver_def.implementation.run(case, config)
    
    return result
end

"""
    list_solvers()
    
Display all available solvers.
"""
function list_solvers()
    println("📦 Registered Solvers:")
    println("=" ^ 60)
    
    # Group by type
    for type in [:standard, :community, :custom]
        solvers = filter(s -> s[2].type == type, REGISTERED_SOLVERS)
        if !isempty(solvers)
            println("\n$(uppercase(string(type))) SOLVERS:")
            for (name, solver) in solvers
                println("  • $name - $(solver.description)")
                println("    Physics: $(join(solver.physics, ", "))")
            end
        end
    end
end

"""
    solver_info(name::Symbol)
    
Display detailed information about a solver.
"""
function solver_info(name::Symbol)
    if !haskey(REGISTERED_SOLVERS, name)
        error("Unknown solver: $name")
    end
    
    solver = REGISTERED_SOLVERS[name]
    
    println("""
    🔍 Solver: $name
    ═══════════════════
    
    Type: $(solver.type)
    Description: $(solver.description)
    
    Physics Models:
    $(join(["  • $p" for p in solver.physics], "\n"))
    
    Equations:
    $(format_equations(solver.equations))
    
    Required Fields: $(join(solver.required_fields, ", "))
    Optional Fields: $(join(solver.optional_fields, ", "))
    
    Algorithm: $(solver.algorithm)
    
    Example Usage:
    ```julia
    CFD.solve("myCase", solver=:$name)
    ```
    """)
end

"""
    suggest_solver(description::String)
    
AI-powered solver recommendation based on case description.
"""
function suggest_solver(description::String)
    # Extract keywords
    keywords = extract_keywords(lowercase(description))
    
    suggestions = []
    for (name, solver) in REGISTERED_SOLVERS
        score = calculate_match_score(keywords, solver)
        push!(suggestions, (name, score))
    end
    
    # Sort by score
    sort!(suggestions, by=x->x[2], rev=true)
    
    println("🤖 Recommended solvers for: \"$description\"")
    println("=" ^ 60)
    for (i, (name, score)) in enumerate(suggestions[1:min(5,end)])
        confidence = round(score * 100)
        println("$i. $name (confidence: $confidence%)")
        solver_info = REGISTERED_SOLVERS[name]
        println("   $(solver_info.description)")
    end
end

# Helper functions
function extract_keywords(text::String)
    # Simple keyword extraction
    keywords = String[]
    
    # Physics keywords
    for word in ["incompressible", "compressible", "turbulent", "laminar", 
                 "multiphase", "heat", "species", "combustion", "les", "rans"]
        if occursin(word, text)
            push!(keywords, word)
        end
    end
    
    return keywords
end

function calculate_match_score(keywords::Vector{String}, solver::SolverDefinition)
    score = 0.0
    
    # Check physics models
    solver_physics = lowercase.(string.(solver.physics))
    for keyword in keywords
        if any(occursin(keyword, p) for p in solver_physics)
            score += 0.3
        end
    end
    
    # Check description
    desc_lower = lowercase(solver.description)
    for keyword in keywords
        if occursin(keyword, desc_lower)
            score += 0.2
        end
    end
    
    return min(score, 1.0)
end

function format_equations(equations::Dict{Symbol, Any})
    lines = String[]
    for (name, eq) in equations
        push!(lines, "  $name: $eq")
    end
    return join(lines, "\n")
end

function validate_case(case, solver_def::SolverDefinition)
    # Check required fields
    missing_fields = String[]
    for field in solver_def.required_fields
        if !hasfield(typeof(case), field)
            push!(missing_fields, string(field))
        end
    end
    
    if !isempty(missing_fields)
        error("Missing required fields for $(solver_def.name): $(join(missing_fields, ", "))")
    end
end

function load_case(case_path::String)
    # Placeholder for case loading
    # This would load the OpenFOAM-style case structure
    return (path=case_path,)
end

# Initialize on module load
function __init__()
    discover_solvers()
end

end # module