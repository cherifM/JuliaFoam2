# CFD_LLM.jl - Main module for Agentic CFD Tool
module CFD_LLM

# Load CFD.jl module dynamically
function __init__()
    try
        # Add CFD.jl path to LOAD_PATH
        cfd_path = normpath(joinpath(@__DIR__, "..", "..", "src"))
        if !(cfd_path in LOAD_PATH)
            pushfirst!(LOAD_PATH, cfd_path)
        end
        
        # Try to load CFD module
        @eval using CFD
        @info "Successfully loaded CFD.jl module"
        
        # Initialize orchestrator with default config
        config = create_llm_config()
        ORCHESTRATOR[] = create_orchestrator(config)
        @info "CFD_LLM initialized successfully"
    catch e
        @warn "Failed to load CFD.jl: $e"
        @info "CFD_LLM will work in standalone mode"
    end
end

# Include all submodules
include("core/physics_ontology.jl")
include("core/base_agent.jl")
include("agents/physics_agent.jl")
include("agents/code_synthesis_agent.jl")
include("rag/retrieval_engine.jl")
include("agents/orchestrator_agent.jl")
include("llm/llm_interface.jl")
include("cfd_integration/cfd_interface.jl")

using .PhysicsOntology
using .BaseAgent
using .PhysicsAgent
using .CodeSynthesisAgent
using .RetrievalEngine
using .OrchestratorAgent
using .LLMInterface
using .CFDInterface

# Export main user interface
export @extend, @ask, @generate
export create_llm_config, initialize!

# Global orchestrator instance
const ORCHESTRATOR = Ref{Union{Orchestrator, Nothing}}(nothing)

# Main user interface macros
macro extend(request)
    quote
        if ORCHESTRATOR[] === nothing
            error("CFD_LLM not initialized. Call initialize!(config) first.")
        end
        
        response = handle_user_request(ORCHESTRATOR[], $(string(request)))
        
        # Execute generated code if applicable
        if response.type == :code
            try
                # Evaluate in CFD module context if available
                if isdefined(Main, :CFD)
                    Base.eval(Main.CFD, Meta.parse(response.content))
                else
                    eval(Meta.parse(response.content))
                end
            catch e
                @warn "Failed to execute generated code: $e"
            end
        end
        
        response
    end
end

macro ask(question)
    quote
        if ORCHESTRATOR[] === nothing
            error("CFD_LLM not initialized. Call initialize!(config) first.")
        end
        handle_user_request(ORCHESTRATOR[], $(string(question)))
    end
end

macro generate(spec)
    quote
        if ORCHESTRATOR[] === nothing
            error("CFD_LLM not initialized. Call initialize!(config) first.")
        end
        # Specialized code generation request
        request = "Generate code: " * $(string(spec))
        handle_user_request(ORCHESTRATOR[], request)
    end
end

# Initialization function
function initialize!(config::LLMConfig)
    try
        ORCHESTRATOR[] = create_orchestrator(config)
        @info "CFD_LLM orchestrator initialized with $(config.provider) provider"
        return true
    catch e
        @error "Failed to initialize CFD_LLM: $e"
        return false
    end
end

# Convenience initialization functions
function initialize_with_openrouter(api_key::String; model="anthropic/claude-3-sonnet")
    config = create_llm_config(
        provider="openrouter",
        api_key=api_key,
        model=model
    )
    return initialize!(config)
end

function initialize_with_local(endpoint::String="http://localhost:11434/api/generate"; model="llama2:70b")
    config = create_llm_config(
        provider="local",
        endpoint=endpoint,
        model=model
    )
    return initialize!(config)
end

# Demo and example functions
function demo()
    if ORCHESTRATOR[] === nothing
        @error "CFD_LLM not initialized. Call initialize!(config) first."
        return
    end
    
    println("=== CFD_LLM Demo ===")
    
    # Generate boundary condition
    println("\n1. Generating custom boundary condition...")
    bc_result = @extend """
    Create a boundary condition for a wall with sinusoidal temperature 
    variation: T = 300 + 50*sin(2π*t/period) where period = 10 seconds.
    It should also account for heat conduction into the wall material.
    """
    
    println("Generated BC: ", bc_result.content[1:min(200, length(bc_result.content))])
    
    # Ask for help
    println("\n2. Asking for simulation advice...")
    advice = @ask """
    My simulation of flow over a cylinder at Re=100 is showing 
    non-physical pressure oscillations. What could be wrong?
    """
    
    println("Advice: ", advice.explanation)
    if haskey(advice, :suggestions)
        println("Suggested fixes:")
        for fix in advice.suggestions
            println("- ", fix)
        end
    end
    
    # Generate solver configuration
    println("\n3. Generating solver configuration...")
    solver_result = @generate """
    PISO solver for incompressible turbulent flow with k-epsilon model,
    optimized for high Reynolds number external aerodynamics
    """
    
    println("Generated solver config: ", solver_result.content[1:min(200, length(solver_result.content))])
    
    println("\n=== Demo completed ===")
end

end # module CFD_LLM