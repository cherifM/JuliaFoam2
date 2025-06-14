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

macro physics(type)
    quote
        # Placeholder for physics definition
        physics_type = $(esc(type))
    end
end

macro equation(eq)
    quote
        # Placeholder for equation definition
        equation = $(esc(eq))
    end
end

end # module SolverDSL