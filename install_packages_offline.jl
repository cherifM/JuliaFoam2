#!/usr/bin/env julia

"""
Install required packages for JuliaFoam2
Attempts multiple methods to work around firewall restrictions
"""

using Pkg

println("JuliaFoam2 Package Installation")
println("=" ^ 50)

# Set offline mode to avoid registry updates
ENV["JULIA_PKG_OFFLINE"] = "true"

# List of required packages
required_packages = [
    ("StaticArrays", "https://github.com/JuliaArrays/StaticArrays.jl"),
    ("OrderedCollections", "https://github.com/JuliaCollections/OrderedCollections.jl"),
    ("HDF5", "https://github.com/JuliaIO/HDF5.jl"),
    ("WriteVTK", "https://github.com/jipolanco/WriteVTK.jl"),
    ("MPI", "https://github.com/JuliaParallel/MPI.jl"),
    ("CUDA", "https://github.com/JuliaGPU/CUDA.jl"),
    ("LoopVectorization", "https://github.com/JuliaSIMD/LoopVectorization.jl"),
    ("Plots", "https://github.com/JuliaPlots/Plots.jl")
]

# Check what's already available
println("Checking installed packages...")
installed = String[]
try
    for (name, url) in required_packages
        try
            eval(Meta.parse("using $name"))
            push!(installed, name)
            println("✅ $name - already available")
        catch
            println("❌ $name - not available")
        end
    end
catch e
    println("Error checking packages: ", e)
end

# Try to install missing packages
println("\nAttempting to install missing packages...")

# Method 1: Try direct add (might work if local registry exists)
for (name, url) in required_packages
    if !(name in installed)
        println("\nTrying to install $name...")
        try
            Pkg.add(name)
            println("✅ $name installed via registry")
        catch e
            println("   Registry method failed: ", typeof(e))
            
            # Method 2: Try from URL
            try
                Pkg.add(url=url)
                println("✅ $name installed from GitHub")
            catch e2
                println("   GitHub method failed: ", typeof(e2))
                
                # Method 3: Try develop mode
                try
                    Pkg.develop(url=url)
                    println("✅ $name installed in dev mode")
                catch e3
                    println("   Dev mode failed: ", typeof(e3))
                end
            end
        end
    end
end

# Check final status
println("\n" * "=" ^ 50)
println("Final Package Status:")
Pkg.status()

# Test imports again
println("\n" * "=" ^ 50)
println("Testing imports after installation attempt:")
for (name, url) in required_packages
    try
        eval(Meta.parse("using $name"))
        println("✅ $name - can be imported")
    catch e
        println("❌ $name - still cannot import")
    end
end