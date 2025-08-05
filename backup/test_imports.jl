#!/usr/bin/env julia

"""
Test script to check which Julia modules can be imported
without triggering package downloads
"""

println("Testing Julia Module Imports for JuliaFoam2")
println("=" ^ 50)
println("Julia version: ", VERSION)
println()

# Core modules that should always work (stdlib)
stdlib_modules = [
    :LinearAlgebra,
    :SparseArrays,
    :Printf,
    :Statistics,
    :Random,
    :Dates,
    :Test,
    :Serialization,
    :TOML
]

# External packages
external_modules = [
    :StaticArrays,
    :OrderedCollections,
    :Metis,
    :HDF5,
    :WriteVTK,
    :Plots,
    :MPI,
    :CUDA,
    :LoopVectorization
]

println("Testing Standard Library Modules:")
println("-" ^ 30)
for mod in stdlib_modules
    try
        eval(:(using $mod))
        println("✅ $mod - loaded successfully")
    catch e
        println("❌ $mod - failed: $(typeof(e))")
    end
end

println("\nTesting External Packages:")
println("-" ^ 30)
for mod in external_modules
    try
        eval(:(using $mod))
        println("✅ $mod - loaded successfully")
    catch e
        println("❌ $mod - failed: $(typeof(e))")
    end
end

# Test if we can load CFD module itself
println("\nTesting CFD Module:")
println("-" ^ 30)
try
    # First try to include the main module
    include("src/CFD.jl")
    println("✅ CFD module included successfully")
    
    # Try to use it
    using .CFD
    println("✅ CFD module loaded successfully")
catch e
    println("❌ CFD module failed: $(typeof(e))")
    println("   Error: ", e)
end

# Check what packages are installed locally
println("\nLocally Available Packages:")
println("-" ^ 30)
julia_packages = readdir(joinpath(homedir(), ".julia", "packages"))
for pkg in sort(julia_packages)
    println("  📦 $pkg")
end

println("\nSummary:")
println("-" ^ 30)
println("Total local packages: ", length(julia_packages))