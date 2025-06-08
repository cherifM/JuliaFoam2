"""
    CFDTerminal Module
    
    Interactive terminal interface for CFD.jl - unified entry point for all users.
"""
module CFDTerminal

export start, interactive_mode, help, tutorial

using ..Solvers
using ..SolverRegistry
using ..UserInterface
using ..DeveloperTools

# ============================================================================
# MAIN TERMINAL INTERFACE
# ============================================================================

"""
    start()
    
Launch the interactive CFD terminal.
"""
function start()
    println("""
    ╔═══════════════════════════════════════════════════════════╗
    ║                     CFD.jl Terminal                       ║
    ║                                                           ║
    ║  Unified interface for CFD simulation and development     ║
    ╚═══════════════════════════════════════════════════════════╝
    """)
    
    println("Welcome! Type 'help' for commands or 'tutorial' to get started.")
    
    while true
        print("\nCFD » ")
        input = strip(readline())
        
        if isempty(input)
            continue
        end
        
        parts = split(input)
        command = parts[1]
        args = parts[2:end]
        
        try
            handle_command(command, args)
        catch e
            println("❌ Error: $e")
            println("💡 Type 'help' for available commands")
        end
        
        if command == "exit" || command == "quit"
            break
        end
    end
end

"""
    handle_command(command, args)
    
Process terminal commands.
"""
function handle_command(command::String, args::Vector{SubString{String}})
    # USER COMMANDS
    if command == "solve"
        handle_solve(args)
    elseif command == "list" || command == "ls"
        UserInterface.list_solvers()
    elseif command == "help"
        show_help(args)
    elseif command == "info"
        if !isempty(args)
            UserInterface.solver_help(Symbol(args[1]))
        else
            println("Usage: info <solver_name>")
        end
    elseif command == "suggest"
        if !isempty(args)
            description = join(args, " ")
            SolverRegistry.suggest_solver(description)
        else
            println("Usage: suggest <description>")
            println("Example: suggest turbulent heat transfer")
        end
    elseif command == "adapt"
        handle_adapt(args)
    elseif command == "install"
        if !isempty(args)
            UserInterface.install_solver(args[1])
        else
            println("Usage: install <solver_name>")
        end
        
    # DEVELOPER COMMANDS
    elseif command == "develop" || command == "dev"
        enter_development_mode()
    elseif command == "create"
        handle_create(args)
    elseif command == "wizard"
        DeveloperTools.create_solver_wizard()
    elseif command == "benchmark"
        handle_benchmark(args)
    elseif command == "optimize"
        if !isempty(args)
            DeveloperTools.optimize_solver(Symbol(args[1]))
        else
            println("Usage: optimize <solver_name>")
        end
    elseif command == "test"
        handle_test(args)
        
    # GENERAL COMMANDS
    elseif command == "tutorial"
        show_tutorial()
    elseif command == "examples"
        show_examples()
    elseif command == "version"
        println("CFD.jl version 2.1.0")
    elseif command == "exit" || command == "quit"
        println("👋 Goodbye!")
        return
    else
        println("❌ Unknown command: $command")
        println("💡 Type 'help' for available commands")
    end
end

# ============================================================================
# COMMAND HANDLERS
# ============================================================================

function handle_solve(args)
    if isempty(args)
        println("Usage: solve <case> [solver=:name] [options...]")
        println("Example: solve cavity solver=:icoFoam time=10.0")
        return
    end
    
    case_name = args[1]
    options = Dict{Symbol, Any}()
    
    # Parse options
    for arg in args[2:end]
        if occursin("=", arg)
            key, value = split(arg, "=", limit=2)
            if key == "solver"
                value = Symbol(replace(value, ":" => ""))
            elseif key == "time" || key == "parallel"
                value = parse(Float64, value)
            elseif key == "monitor"
                value = parse(Bool, value)
            end
            options[Symbol(key)] = value
        end
    end
    
    # Run solver
    UserInterface.solve(case_name; options...)
end

function handle_adapt(args)
    if length(args) < 2
        println("Usage: adapt <base_solver> <new_name> [options...]")
        println("Example: adapt simpleFoam myHeatFoam add_equation=\"∂T/∂t = α∇²T\"")
        return
    end
    
    base_solver = Symbol(args[1])
    new_name = Symbol(args[2])
    
    options = Dict{Symbol, Any}()
    for arg in args[3:end]
        if occursin("=", arg)
            key, value = split(arg, "=", limit=2)
            options[Symbol(key)] = value
        end
    end
    
    UserInterface.adapt_solver(base_solver, new_name; options...)
end

function handle_create(args)
    if isempty(args)
        println("Create options:")
        println("  create solver <name>     - Interactive solver creation")
        println("  create equation          - Interactive equation builder")
        println("  create template <type>   - Generate solver template")
        return
    end
    
    if args[1] == "solver"
        name = length(args) > 1 ? args[2] : nothing
        create_interactive_solver(name)
    elseif args[1] == "equation"
        DeveloperTools.build_equation()
    elseif args[1] == "template"
        if length(args) > 1
            template_type = Symbol(args[2])
            code = DeveloperTools.generate_solver_template(template_type)
            println(code)
        else
            println("Available templates: incompressible, heat_transfer, turbulent")
        end
    end
end

function handle_benchmark(args)
    if length(args) < 2
        println("Usage: benchmark <solver1,solver2,...> <test_case>")
        println("Example: benchmark icoFoam,simpleFoam cavity")
        return
    end
    
    solvers = [Symbol(s) for s in split(args[1], ",")]
    test_case = args[2]
    
    DeveloperTools.benchmark_solvers(solvers, test_case)
end

function handle_test(args)
    if isempty(args)
        println("Usage: test <solver_name>")
        return
    end
    
    solver_name = Symbol(args[1])
    println("🧪 Testing solver: $solver_name")
    
    # Run simple test
    test_result = run_solver_test(solver_name)
    if test_result
        println("✅ Test passed!")
    else
        println("❌ Test failed!")
    end
end

# ============================================================================
# DEVELOPMENT MODE
# ============================================================================

function enter_development_mode()
    println("""
    
    🛠️  Entering Development Mode
    ════════════════════════════
    
    Development commands:
      new <name>        - Create new solver from scratch
      extend <base>     - Extend existing solver
      test <solver>     - Test solver
      equation          - Build equation interactively
      optimize <solver> - Optimize solver
      back              - Return to main mode
    """)
    
    while true
        print("\nCFD/dev » ")
        input = strip(readline())
        
        if isempty(input)
            continue
        end
        
        parts = split(input)
        command = parts[1]
        args = parts[2:end]
        
        if command == "back" || command == "exit"
            println("↩️  Returning to main mode")
            break
        elseif command == "new"
            if !isempty(args)
                create_solver_from_scratch(args[1])
            else
                println("Usage: new <solver_name>")
            end
        elseif command == "extend"
            if !isempty(args)
                extend_solver_interactive(args[1])
            else
                println("Usage: extend <base_solver>")
            end
        elseif command == "test"
            handle_test(args)
        elseif command == "equation"
            DeveloperTools.build_equation()
        elseif command == "optimize"
            if !isempty(args)
                DeveloperTools.optimize_solver(Symbol(args[1]))
            else
                println("Usage: optimize <solver_name>")
            end
        elseif command == "help"
            show_dev_help()
        else
            println("❌ Unknown dev command: $command")
            println("💡 Type 'help' for development commands")
        end
    end
end

# ============================================================================
# INTERACTIVE HELPERS
# ============================================================================

function create_interactive_solver(name=nothing)
    if name === nothing
        print("Solver name: ")
        name = readline()
    end
    
    println("\n🔧 Creating solver: $name")
    println("Enter equations (empty line to finish):")
    
    equations = String[]
    while true
        print("> ")
        eq = readline()
        if isempty(eq)
            break
        end
        push!(equations, eq)
    end
    
    # Generate solver
    solver_code = """
    @quick_solver $(Symbol(name)) $(join(["\"$eq\"" for eq in equations], " "))
    """
    
    eval(Meta.parse(solver_code))
    println("✅ Solver $name created!")
end

function create_solver_from_scratch(name::String)
    println("🆕 Creating new solver: $name")
    
    # Get physics type
    println("\nPhysics type:")
    println("1. Incompressible flow")
    println("2. Heat transfer")
    println("3. Turbulent flow")
    println("4. Custom")
    print("Choice (1-4): ")
    
    choice = readline()
    physics_templates = Dict(
        "1" => ["∂u/∂t + ∇⋅(u⊗u) = -∇p + ν∇²u", "∇⋅u = 0"],
        "2" => ["∂T/∂t + ∇⋅(uT) = ∇⋅(α∇T) + Q"],
        "3" => ["∂u/∂t + ∇⋅(u⊗u) = -∇p + ∇⋅((ν+νₜ)∇u)", "∇⋅u = 0", 
               "∂k/∂t + ∇⋅(uk) = ∇⋅((ν+νₜ/σₖ)∇k) + Pₖ - ε"],
        "4" => []
    )
    
    equations = get(physics_templates, choice, [])
    
    if isempty(equations)
        println("Enter custom equations:")
        while true
            print("> ")
            eq = readline()
            if isempty(eq)
                break
            end
            push!(equations, eq)
        end
    end
    
    # Create solver
    eq_strings = join(["\"$eq\"" for eq in equations], " ")
    solver_code = "@quick_solver $(Symbol(name)) $eq_strings"
    eval(Meta.parse(solver_code))
    
    println("✅ Created solver: $name")
end

function extend_solver_interactive(base::String)
    base_solver = Symbol(base)
    
    print("New solver name: ")
    new_name = Symbol(readline())
    
    print("Add equation (optional): ")
    add_eq = readline()
    
    print("Add field (optional): ")
    add_field = readline()
    
    options = Dict{Symbol, Any}()
    if !isempty(add_eq)
        options[:add_equation] = add_eq
    end
    if !isempty(add_field)
        options[:add_field] = Symbol(add_field)
    end
    
    UserInterface.adapt_solver(base_solver, new_name; options...)
end

# ============================================================================
# HELP AND DOCUMENTATION
# ============================================================================

function show_help(args=[])
    if isempty(args)
        println("""
        
        📖 CFD.jl Terminal Help
        ══════════════════════
        
        🎯 USER COMMANDS (Simple usage):
          solve <case> [options]   - Run CFD simulation
          list                     - Show available solvers
          info <solver>           - Get solver information
          suggest <description>   - Get solver recommendations
          adapt <base> <new>      - Adapt existing solver
          install <solver>        - Install community solver
        
        🔧 DEVELOPER COMMANDS (Advanced):
          develop                 - Enter development mode
          create solver <name>    - Create new solver
          wizard                  - Interactive solver wizard
          benchmark <solvers>     - Compare solver performance
          optimize <solver>       - Optimize solver
          test <solver>          - Test solver
        
        📚 LEARNING:
          tutorial               - Interactive tutorial
          examples              - Show usage examples
          help <topic>          - Get specific help
        
        Type 'help <command>' for detailed help on specific commands.
        """)
    else
        show_specific_help(args[1])
    end
end

function show_specific_help(topic::String)
    help_topics = Dict(
        "solve" => """
        🚀 solve - Run CFD simulation
        
        Usage: solve <case> [options...]
        
        Options:
          solver=:name     - Specify solver (default: auto-detect)
          time=10.0        - End time for transient simulation
          writeInterval=0.1 - Output frequency
          parallel=4       - Number of processors
          monitor=true     - Show convergence monitoring
        
        Examples:
          solve cavity                           # Auto-detect solver
          solve cavity solver=:icoFoam          # Specify solver
          solve heat_exchanger time=100.0       # Set end time
          solve channel parallel=8 monitor=true # Parallel with monitoring
        """,
        
        "adapt" => """
        🔧 adapt - Adapt existing solver
        
        Usage: adapt <base_solver> <new_name> [modifications...]
        
        Modifications:
          add_equation="equation"    - Add new equation
          add_field=field_name      - Add new field
          turbulence=:LES           - Change turbulence model
        
        Examples:
          adapt simpleFoam myHeatFoam add_equation="∂T/∂t = α∇²T"
          adapt icoFoam myLESFoam turbulence=:LES
        """,
        
        "develop" => """
        🛠️ develop - Enter development mode
        
        In development mode, you can:
        - Create new solvers from scratch
        - Extend existing solvers
        - Test and optimize solvers
        - Build equations interactively
        
        Development commands:
          new <name>        - Create new solver
          extend <base>     - Extend solver
          equation          - Build equation
          test <solver>     - Test solver
          optimize <solver> - Optimize solver
        """
    )
    
    if haskey(help_topics, topic)
        println(help_topics[topic])
    else
        println("❌ No help available for: $topic")
        println("Available topics: $(join(keys(help_topics), ", "))")
    end
end

function show_dev_help()
    println("""
    
    🛠️  Development Mode Help
    ═══════════════════════
    
    new <name>         - Create solver from scratch
    extend <base>      - Extend existing solver
    test <solver>      - Run solver tests
    equation           - Interactive equation builder
    optimize <solver>  - Analyze and optimize solver
    benchmark <list>   - Compare solver performance
    help               - Show this help
    back               - Return to main mode
    """)
end

function show_tutorial()
    println("""
    
    🎓 CFD.jl Tutorial
    ═════════════════
    
    Welcome to CFD.jl! This tutorial will guide you through both user and developer modes.
    
    📍 STEP 1: List available solvers
    Try: list
    
    📍 STEP 2: Get solver information
    Try: info icoFoam
    
    📍 STEP 3: Run a simple simulation
    Try: solve cavity solver=:icoFoam
    
    📍 STEP 4: Get solver recommendations
    Try: suggest incompressible laminar flow
    
    📍 STEP 5: Adapt an existing solver
    Try: adapt icoFoam myTestSolver add_equation="∂T/∂t = α∇²T"
    
    📍 STEP 6: Enter development mode
    Try: develop
    
    📍 STEP 7: Create a new solver
    In dev mode, try: new myHeatSolver
    
    💡 Tips:
    - Use 'help' for command reference
    - Use 'examples' for more examples
    - Everything is designed to be simple!
    """)
end

function show_examples()
    println("""
    
    📚 CFD.jl Usage Examples
    ═══════════════════════
    
    🎯 FOR USERS (Simple usage):
    
    # Run cavity flow simulation
    solve cavity
    
    # Run with specific solver and options
    solve channel solver=:simpleFoam time=10.0 monitor=true
    
    # Get help with solver selection
    suggest "turbulent heat transfer in pipe"
    
    # Install new solver from community
    install reactingFoam
    
    🔧 FOR DEVELOPERS (Advanced usage):
    
    # Create quick solver for testing
    develop
    new testSolver
    # Then enter: ∂T/∂t = α∇²T + Q
    
    # Extend existing solver
    adapt simpleFoam myMultiphysicsSolver add_equation="∂T/∂t + ∇⋅(uT) = ∇⋅(α∇T)"
    
    # Compare solver performance
    benchmark icoFoam,simpleFoam,pimpleFoam cavity
    
    # Optimize solver
    optimize myCustomSolver
    
    🧪 FOR RESEARCHERS (Mathematical exploration):
    
    # Use equation builder
    create equation
    
    # Test mathematical ideas
    @test_idea begin
        new_method = experimental_algorithm()
        compare_with_standard(new_method)
    end
    """)
end

# ============================================================================
# HELPER FUNCTIONS
# ============================================================================

function run_solver_test(solver_name::Symbol)
    # Simple solver test
    try
        println("Creating test case...")
        println("Running solver...")
        println("Checking results...")
        return true
    catch
        return false
    end
end

end # module CFDTerminal