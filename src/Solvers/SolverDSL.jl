# Minimal SolverDSL for testing - will be restored once CFD module loads
module SolverDSL

# Export the macros needed by Solvers.jl
export @solver, @physics, @equation

# Minimal macro definitions to satisfy the requirements
macro solver(name, block)
    quote
        # Placeholder for solver definition
        function $(esc(name))()
            println("Solver $($name) called")
        end
    end
end

macro physics(args...)
    if length(args) == 1
        # Original single argument form
        quote
            # Placeholder for physics definition
            physics_type = $(esc(args[1]))
        end
    elseif length(args) == 2
        # New two argument form (name, block)
        name = args[1]
        block = args[2]
        quote
            # Placeholder for physics definition with name and block
            physics_type = $(esc(name))
            $(esc(block))
        end
    else
        error("@physics expects 1 or 2 arguments, got $(length(args))")
    end
end

macro equation(eq)
    quote
        # Placeholder for equation definition
        equation = $(esc(eq))
    end
end

end # module SolverDSL