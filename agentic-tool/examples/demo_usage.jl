# Demo Usage Examples for CFD_LLM Agentic Tool

using CFD_LLM

# Example 1: Initialize with OpenRouter (recommended for production)
function example_openrouter_setup()
    println("=== Example 1: OpenRouter Setup ===")
    
    # Set up API key (you can also set OPENROUTER_API_KEY environment variable)
    api_key = "your-openrouter-api-key-here"  # Replace with actual key
    
    # Initialize with high-quality model for code generation
    success = initialize_with_openrouter(api_key, model="anthropic/claude-3-sonnet")
    
    if success
        println("✓ CFD_LLM initialized with OpenRouter")
        return true
    else
        println("✗ Failed to initialize with OpenRouter")
        return false
    end
end

# Example 2: Initialize with local LLM (good for development/privacy)
function example_local_llm_setup()
    println("=== Example 2: Local LLM Setup ===")
    
    # Initialize with local Ollama server
    success = initialize_with_local("http://localhost:11434/api/generate", model="llama2:70b")
    
    if success
        println("✓ CFD_LLM initialized with local LLM")
        return true
    else
        println("✗ Failed to initialize with local LLM")
        println("Make sure Ollama is running with: ollama serve")
        return false
    end
end

# Example 3: Generate boundary conditions
function example_boundary_conditions()
    println("\n=== Example 3: Boundary Condition Generation ===")
    
    # Generate a wall boundary condition with heat transfer
    wall_bc = @extend """
    Create a boundary condition for a heated wall in a channel flow:
    - Wall temperature varies sinusoidally: T = 350 + 25*sin(2π*t/10)
    - No-slip condition for velocity
    - Zero gradient for pressure
    - Include proper wall function treatment for turbulence
    """
    
    println("Generated Wall BC:")
    println(wall_bc.content)
    
    # Generate an inlet boundary condition
    inlet_bc = @extend """
    Create an inlet boundary condition for supersonic flow:
    - Mach number: 2.5
    - Total temperature: 500 K
    - Total pressure: 150000 Pa
    - Flow direction: 15 degrees from horizontal
    - Include turbulence specification
    """
    
    println("\nGenerated Inlet BC:")
    println(inlet_bc.content)
end

# Example 4: Solver configuration
function example_solver_setup()
    println("\n=== Example 4: Solver Configuration ===")
    
    # Generate PISO solver for LES
    piso_config = @extend """
    Configure a PISO solver for Large Eddy Simulation of flow around a cylinder:
    - Reynolds number: 3900 (based on cylinder diameter)
    - Subgrid-scale model: Smagorinsky
    - Time step: adaptive based on CFL < 0.5
    - Pressure-velocity coupling: 2 corrector steps
    - Spatial schemes: second-order accurate
    """
    
    println("Generated PISO Configuration:")
    println(piso_config.content)
    
    # Generate SIMPLE solver for steady RANS
    simple_config = @extend """
    Set up a SIMPLE solver for steady turbulent flow in a diffuser:
    - Turbulence model: k-ω SST
    - Under-relaxation factors for robust convergence
    - Convergence criteria: 1e-6 for momentum, 1e-4 for turbulence
    - Maximum 1000 iterations
    """
    
    println("\nGenerated SIMPLE Configuration:")
    println(simple_config.content)
end

# Example 5: Physics analysis and advice
function example_physics_analysis()
    println("\n=== Example 5: Physics Analysis ===")
    
    # Analyze a complex flow problem
    analysis = @ask """
    I'm simulating hypersonic flow over a blunt body at Mach 8 and altitude 30 km.
    The flow features strong shock waves, high-temperature effects, and potential 
    chemical reactions. What physics should I consider and what are the key 
    modeling challenges?
    """
    
    println("Physics Analysis:")
    println(analysis.content)
    
    # Get troubleshooting advice
    troubleshooting = @ask """
    My k-ε simulation of separated flow over a backward-facing step is not 
    converging. The residuals oscillate and the reattachment length seems 
    wrong compared to experiments. What could be the issues and how can I fix them?
    """
    
    println("\nTroubleshooting Advice:")
    println(troubleshooting.content)
end

# Example 6: Code generation and optimization
function example_code_generation()
    println("\n=== Example 6: Code Generation ===")
    
    # Generate custom post-processing code
    postprocess_code = @generate """
    Create a function to calculate and plot pressure coefficient distribution
    on an airfoil surface. Include:
    - Cp calculation: (p - p_inf) / (0.5 * rho * U_inf^2)
    - Integration with CFD.jl field data
    - Plotting with proper labels and formatting
    - Export to CSV format
    """
    
    println("Generated Post-processing Code:")
    if postprocess_code.generated_code !== nothing
        println(postprocess_code.generated_code)
    else
        println(postprocess_code.content)
    end
    
    # Generate mesh quality assessment
    mesh_quality = @generate """
    Create a mesh quality assessment function that checks:
    - Aspect ratio distribution
    - Orthogonality angles
    - Volume ratio between neighboring cells
    - Y+ values near walls
    Return a comprehensive quality report
    """
    
    println("\nGenerated Mesh Quality Code:")
    if mesh_quality.generated_code !== nothing
        println(mesh_quality.generated_code)
    else
        println(mesh_quality.content)
    end
end

# Example 7: Advanced CFD workflows
function example_advanced_workflows()
    println("\n=== Example 7: Advanced Workflows ===")
    
    # Multiphase flow setup
    multiphase = @extend """
    Set up a Volume of Fluid (VOF) simulation for dam break analysis:
    - Two phases: water and air
    - Surface tension effects included
    - Proper interface capturing
    - Boundary conditions for walls and atmosphere
    - Time-dependent simulation setup
    """
    
    println("Multiphase Flow Setup:")
    println(multiphase.content)
    
    # Optimization workflow
    optimization = @ask """
    I want to optimize an airfoil shape for maximum lift-to-drag ratio at 
    cruise conditions. What CFD-based optimization approach would you recommend?
    Include mesh morphing, objective functions, and constraint handling.
    """
    
    println("\nOptimization Workflow:")
    println(optimization.content)
end

# Example 8: Integration with CFD.jl
function example_cfd_integration()
    println("\n=== Example 8: CFD.jl Integration ===")
    
    # Check CFD.jl availability
    cfd_status = CFD_LLM.CFDInterface.get_cfd_integration_status()
    println("CFD.jl Integration Status:")
    for (key, value) in cfd_status
        println("  $key: $value")
    end
    
    if cfd_status["cfd_available"]
        println("\n✓ CFD.jl is available - full integration enabled")
        
        # Generate code that uses CFD.jl directly
        integration_code = @generate """
        Create a complete CFD.jl workflow for lid-driven cavity:
        - Set up structured mesh
        - Define velocity and pressure fields
        - Apply boundary conditions (moving lid, stationary walls)
        - Configure SIMPLE solver
        - Run simulation and extract results
        """
        
        println("CFD.jl Integration Code:")
        if integration_code.generated_code !== nothing
            println(integration_code.generated_code)
        end
    else
        println("\n⚠ CFD.jl not available - using proxy mode")
        println("Generated code will include CFD.jl compatibility but run in fallback mode")
    end
end

# Example 9: Learning and adaptation
function example_learning_workflow()
    println("\n=== Example 9: Learning Workflow ===")
    
    # Simulate a successful workflow to demonstrate learning
    request = "Create inlet BC for turbulent pipe flow"
    
    # Generate response
    response = @extend request
    
    # Simulate successful outcome (normally this would come from actual simulation)
    using CFD_LLM.OrchestratorAgent: SimulationOutcome, learn_from_outcome
    
    if CFD_LLM.ORCHESTRATOR[] !== nothing
        successful_outcome = SimulationOutcome(
            true,  # success
            Dict("convergence_rate" => 0.95, "accuracy" => 0.98),  # metrics
            String[],  # no errors
            Dict("cpu_time" => 45.2, "memory_usage" => "2.1 GB"),  # performance
            Dict("physics_valid" => true, "conservation_error" => 1e-7)  # validation
        )
        
        # Learn from the successful outcome
        learn_from_outcome(CFD_LLM.ORCHESTRATOR[], request, response, successful_outcome)
        println("✓ Learning recorded - this pattern will improve future recommendations")
    end
end

# Main demo function
function run_complete_demo()
    println("🚀 CFD_LLM Agentic Tool Demo")
    println("=" ^ 50)
    
    # Try to initialize (prefer OpenRouter, fallback to local)
    initialized = false
    
    # First try OpenRouter if API key is available
    if haskey(ENV, "OPENROUTER_API_KEY") && !isempty(ENV["OPENROUTER_API_KEY"])
        initialized = example_openrouter_setup()
    end
    
    # Fallback to local LLM
    if !initialized
        initialized = example_local_llm_setup()
    end
    
    if !initialized
        println("❌ Could not initialize CFD_LLM")
        println("Please either:")
        println("1. Set OPENROUTER_API_KEY environment variable, or")
        println("2. Start local Ollama server with: ollama serve")
        return
    end
    
    # Run all examples
    try
        example_boundary_conditions()
        example_solver_setup()
        example_physics_analysis()
        example_code_generation()
        example_advanced_workflows()
        example_cfd_integration()
        example_learning_workflow()
        
        println("\n🎉 Demo completed successfully!")
        println("Explore the generated code and adapt it for your specific CFD needs.")
        
    catch e
        println("❌ Demo encountered an error: $e")
        println("This might be due to LLM connectivity issues or rate limits.")
    end
end

# Run individual examples for testing
function run_single_example(example_name::String)
    examples = Dict(
        "boundary_conditions" => example_boundary_conditions,
        "solver_setup" => example_solver_setup,
        "physics_analysis" => example_physics_analysis,
        "code_generation" => example_code_generation,
        "advanced_workflows" => example_advanced_workflows,
        "cfd_integration" => example_cfd_integration,
        "learning_workflow" => example_learning_workflow
    )
    
    if haskey(examples, example_name)
        # Initialize first
        if initialize_with_local() || (haskey(ENV, "OPENROUTER_API_KEY") && initialize_with_openrouter(ENV["OPENROUTER_API_KEY"]))
            examples[example_name]()
        else
            println("Failed to initialize CFD_LLM")
        end
    else
        println("Available examples: ", join(keys(examples), ", "))
    end
end

# Uncomment to run the complete demo
# run_complete_demo()

# Or run a specific example:
# run_single_example("boundary_conditions")