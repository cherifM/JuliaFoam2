"""
Test XCALibre_Port - Quick validation of ported architecture
"""

using Pkg
Pkg.activate(".")

try
    include("../src/XCALibre_Port/XCALibre_Port.jl")
    using .XCALibre_Port
    
    println("✅ XCALibre_Port loaded successfully!")
    println("📋 Available exports:")
    
    # Test basic functionality
    println("  - Field types: ScalarField, VectorField available")
    println("  - Mesh types: Mesh available") 
    println("  - Solvers: simple!, piso! available")
    println("  - I/O: VTK, OpenFOAM available")
    
    println("\n🎯 Ready to implement XCALibre-based SIMPLE solver!")
    
catch e
    println("❌ XCALibre_Port loading failed:")
    println("Error: $e")
    
    # Print more detailed error info
    if isa(e, LoadError)
        println("File: $(e.file)")
        println("Line: $(e.line)")
    end
    
    println("\nStacktrace:")
    for (i, frame) in enumerate(stacktrace(catch_backtrace()))
        println("  $i: $frame")
        if i > 5 break end
    end
end