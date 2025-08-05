#!/usr/bin/env julia

"""
Fix CFD.jl Solver Dependencies

Load solver modules in correct dependency order to fix integration issues.
"""

println("🔧 Fixing CFD.jl Solver Dependencies")
println("=" ^ 40)

# Step 1: Load core dependencies
println("\n1️⃣  Loading Core Dependencies...")
try
    include("src/Core/CFDCore.jl")
    include("src/Numerics/Numerics.jl")
    include("src/Physics/Physics.jl")
    include("src/Physics/BoundaryConditions.jl")
    println("   ✅ Core dependencies loaded")
catch e
    println("   ❌ Core dependencies failed: ", e)
    exit(1)
end

# Step 2: Load Rhie-Chow interpolation first (needed by IncompressibleSolvers)
println("\n2️⃣  Loading Rhie-Chow Interpolation...")
try
    include("src/Solvers/rhie_chow.jl")
    println("   ✅ RhieChowInterpolation loaded")
catch e
    println("   ❌ RhieChowInterpolation failed: ", e)
end

# Step 3: Load LinearSolvers
println("\n3️⃣  Loading LinearSolvers...")
try
    include("src/Solvers/linearSolvers.jl")
    println("   ✅ LinearSolvers loaded")
catch e
    println("   ❌ LinearSolvers failed: ", e)
end

# Step 4: Load SolverRegistry  
println("\n4️⃣  Loading SolverRegistry...")
try
    include("src/Solvers/SolverRegistry.jl")
    println("   ✅ SolverRegistry loaded")
catch e
    println("   ❌ SolverRegistry failed: ", e)
end

# Step 5: Now try to load all solvers as part of the main Solvers module
println("\n5️⃣  Loading Complete Solvers Module...")
try
    include("src/Solvers/Solvers.jl")
    using .Solvers
    println("   ✅ Solvers module loaded successfully")
    
    # Test if NamedSolvers is accessible
    if isdefined(Solvers, :NamedSolvers)
        println("   ✅ NamedSolvers accessible via Solvers module")
        
        # Test named solver exports
        named_solvers = [:FlowSolver, :CavityFlow, :ChannelFlow]
        for solver in named_solvers
            if isdefined(Solvers.NamedSolvers, solver)
                println("   ✅ $solver available")
            else
                println("   ⚠️  $solver not found")
            end
        end
    else
        println("   ⚠️  NamedSolvers not found in Solvers module")
    end
    
catch e
    println("   ❌ Solvers module failed: ", e)
    println("   Error details: ", sprint(showerror, e, catch_backtrace()))
end

println("\n🎉 Solver Dependencies Test Complete")
println("=" ^ 40)