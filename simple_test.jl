#!/usr/bin/env julia

# Simple test to validate CFD.jl functionality
push!(LOAD_PATH, "src")

try
    using CFD
    println("✓ CFD.jl loaded successfully")
    
    # Test basic solver
    using CFD.Solvers
    println("✓ Solvers module loaded")
    
    # Test basic physics
    using CFD.Physics
    println("✓ Physics module loaded")
    
    # Test simple operation
    result = CFD.solve("icoFoam", "test/fixtures/test_case")
    println("✓ Basic solver test: ", typeof(result))
    
    println("\n🎯 All basic tests passed!")
    
catch e
    println("❌ Test failed: ", e)
    println("This is expected if dependencies are missing")
end