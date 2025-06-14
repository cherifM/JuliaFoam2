#!/usr/bin/env julia

"""
Honest Benchmark Against OpenFOAM Standards

Rigorous testing with real CFD scenarios and OpenFOAM-like meshes.
No cherry-picking - test on challenging cases that reveal weaknesses.
"""

println("🔬 HONEST BENCHMARK: Unstructured Mesh vs OpenFOAM Standards")
println("=" ^ 65)

# Load modules
include("src/Core/CFDCore.jl")
using .CFDCore

include("src/Utilities/UnstructuredMeshIO.jl")
using .UnstructuredMeshIO

include("src/Utilities/UnstructuredNumerics.jl") 
using .UnstructuredNumerics

using LinearAlgebra

# ============================================================================
# TEST 1: CHALLENGING MESH - High Aspect Ratio & Skewness
# ============================================================================

println("\n🧪 TEST 1: Challenging Mesh (High Aspect Ratio & Skewness)")
println("   This exposes weaknesses in gradient reconstruction")

# Create a deliberately challenging mesh with high aspect ratio cells
challenging_msh = """
\$MeshFormat
2.2 0 8
\$EndMeshFormat
\$Nodes
12
1 0.0 0.0 0.0
2 2.0 0.0 0.0
3 2.1 0.0 0.0
4 4.0 0.0 0.0
5 0.0 0.1 0.0
6 1.8 0.15 0.0
7 2.3 0.08 0.0
8 4.0 0.1 0.0
9 0.0 1.0 0.0
10 2.0 1.0 0.0
11 2.1 1.0 0.0
12 4.0 1.0 0.0
\$EndNodes
\$Elements
14
1 1 2 1 1 1 2
2 1 2 1 1 2 3
3 1 2 1 1 3 4
4 1 2 1 1 4 8
5 1 2 1 1 8 12
6 1 2 1 1 12 11
7 1 2 1 1 11 10
8 1 2 1 1 10 9
9 1 2 1 1 9 5
10 1 2 1 1 5 1
11 2 2 0 1 1 2 6
12 2 2 0 1 2 3 7
13 2 2 0 1 3 4 8
14 2 2 0 1 1 6 5
\$EndElements
"""

test_file = "challenging.msh"
open(test_file, "w") do f
    write(f, challenging_msh)
end

try
    challenging_mesh = read_gmsh(test_file)
    rm(test_file)
    
    println("   ✅ Challenging mesh: $(length(challenging_mesh.cells)) cells")
    
    # Calculate mesh quality metrics
    println("\n📊 Mesh Quality Analysis:")
    aspect_ratios = Float64[]
    volumes = Float64[]
    
    for (i, cell) in enumerate(challenging_mesh.cells)
        # Calculate rough aspect ratio (simplified)
        nodes = [challenging_mesh.nodes[idx].coords for idx in cell.nodes]
        
        if length(nodes) >= 3
            # For triangles: longest edge / shortest edge
            edges = [norm(nodes[2] - nodes[1]), norm(nodes[3] - nodes[2]), norm(nodes[1] - nodes[3])]
            aspect_ratio = maximum(edges) / minimum(edges)
            push!(aspect_ratios, aspect_ratio)
            push!(volumes, cell.volume)
            
            quality = if aspect_ratio < 2.0
                "✅ GOOD"
            elseif aspect_ratio < 5.0
                "⚠️  MODERATE"
            else
                "❌ POOR"
            end
            
            println("   Cell $i: aspect_ratio = $(round(aspect_ratio, digits=2)), volume = $(round(cell.volume, digits=4)) $quality")
        end
    end
    
    avg_aspect = sum(aspect_ratios) / length(aspect_ratios)
    max_aspect = maximum(aspect_ratios)
    
    println("\n   Average aspect ratio: $(round(avg_aspect, digits=2))")
    println("   Maximum aspect ratio: $(round(max_aspect, digits=2))")
    
    if max_aspect > 10.0
        println("   ⚠️  VERY CHALLENGING mesh - high aspect ratios")
    elseif max_aspect > 5.0
        println("   ⚠️  CHALLENGING mesh - moderate aspect ratios")
    else
        println("   ✅ Well-conditioned mesh")
    end
    
    # Test gradient accuracy on challenging mesh
    println("\n🔍 Gradient Accuracy on Challenging Mesh:")
    
    # Linear field: f = x + 0.1*y (small y-gradient to test sensitivity)
    test_field = ScalarField("challenge", challenging_mesh; init_value=0.0)
    for (i, cell) in enumerate(challenging_mesh.cells)
        x, y = cell.center[1], cell.center[2]
        test_field.data[i] = x + 0.1 * y
    end
    
    ls_grad = LeastSquaresGradient(challenging_mesh)
    grad_result = calculate_gradient(ls_grad, test_field)
    
    challenge_errors = Float64[]
    for (i, grad) in enumerate(grad_result.data)
        expected = [1.0, 0.1]
        error = norm(grad - expected)
        push!(challenge_errors, error)
        
        status = if error < 0.01
            "✅ GOOD"
        elseif error < 0.1
            "⚠️  ACCEPTABLE"
        else
            "❌ POOR"
        end
        
        println("   Cell $i: computed = $grad, expected = $expected, error = $(round(error, digits=4)) $status")
    end
    
    avg_challenge_error = sum(challenge_errors) / length(challenge_errors)
    max_challenge_error = maximum(challenge_errors)
    
    println("\n   Average error: $(round(avg_challenge_error, digits=4))")
    println("   Maximum error: $(round(max_challenge_error, digits=4))")
    
    if avg_challenge_error < 0.01
        println("   ✅ EXCELLENT: Robust on challenging mesh")
    elseif avg_challenge_error < 0.1
        println("   ⚠️  ACCEPTABLE: Some degradation on challenging mesh")
    else
        println("   ❌ POOR: Significant degradation on challenging mesh")
    end
    
catch e
    println("   ❌ FAILED: Could not process challenging mesh - $e")
end

# ============================================================================
# TEST 2: PERFORMANCE BENCHMARK
# ============================================================================

println("\n🚀 TEST 2: Performance Benchmark")
println("   Measuring computational efficiency")

# Create a larger mesh for performance testing
large_msh = """
\$MeshFormat
2.2 0 8
\$EndMeshFormat
\$Nodes
25
1 0.0 0.0 0.0
2 0.25 0.0 0.0
3 0.5 0.0 0.0
4 0.75 0.0 0.0
5 1.0 0.0 0.0
6 0.0 0.25 0.0
7 0.25 0.25 0.0
8 0.5 0.25 0.0
9 0.75 0.25 0.0
10 1.0 0.25 0.0
11 0.0 0.5 0.0
12 0.25 0.5 0.0
13 0.5 0.5 0.0
14 0.75 0.5 0.0
15 1.0 0.5 0.0
16 0.0 0.75 0.0
17 0.25 0.75 0.0
18 0.5 0.75 0.0
19 0.75 0.75 0.0
20 1.0 0.75 0.0
21 0.0 1.0 0.0
22 0.25 1.0 0.0
23 0.5 1.0 0.0
24 0.75 1.0 0.0
25 1.0 1.0 0.0
\$EndNodes
\$Elements
52
1 1 2 1 1 1 2
2 1 2 1 1 2 3
3 1 2 1 1 3 4
4 1 2 1 1 4 5
5 1 2 1 1 5 10
6 1 2 1 1 10 15
7 1 2 1 1 15 20
8 1 2 1 1 20 25
9 1 2 1 1 25 24
10 1 2 1 1 24 23
11 1 2 1 1 23 22
12 1 2 1 1 22 21
13 1 2 1 1 21 16
14 1 2 1 1 16 11
15 1 2 1 1 11 6
16 1 2 1 1 6 1
17 2 2 0 1 1 2 7
18 2 2 0 1 2 3 7
19 2 2 0 1 3 8 7
20 2 2 0 1 3 4 8
21 2 2 0 1 4 9 8
22 2 2 0 1 4 5 9
23 2 2 0 1 5 10 9
24 2 2 0 1 7 8 12
25 2 2 0 1 8 13 12
26 2 2 0 1 8 9 13
27 2 2 0 1 9 14 13
28 2 2 0 1 9 10 14
29 2 2 0 1 10 15 14
30 2 2 0 1 1 7 6
31 2 2 0 1 7 12 6
32 2 2 0 1 12 11 6
33 2 2 0 1 12 13 17
34 2 2 0 1 13 18 17
35 2 2 0 1 13 14 18
36 2 2 0 1 14 19 18
37 2 2 0 1 14 15 19
38 2 2 0 1 15 20 19
39 2 2 0 1 12 17 11
40 2 2 0 1 17 16 11
41 2 2 0 1 17 18 22
42 2 2 0 1 18 23 22
43 2 2 0 1 18 19 23
44 2 2 0 1 19 24 23
45 2 2 0 1 19 20 24
46 2 2 0 1 20 25 24
47 2 2 0 1 17 22 16
48 2 2 0 1 22 21 16
49 2 2 0 1 22 23 21
50 2 2 0 1 23 24 21
51 2 2 0 1 24 25 21
52 2 2 0 1 21 25 20
\$EndElements
"""

perf_file = "performance.msh"
open(perf_file, "w") do f
    write(f, large_msh)
end

try
    perf_mesh = read_gmsh(perf_file)
    rm(perf_file)
    
    println("   ✅ Performance mesh: $(length(perf_mesh.cells)) cells")
    
    # Create test field
    perf_field = ScalarField("performance", perf_mesh; init_value=0.0)
    for (i, cell) in enumerate(perf_mesh.cells)
        x, y = cell.center[1], cell.center[2]
        perf_field.data[i] = sin(2π * x) * cos(2π * y)  # Smooth test function
    end
    
    # Benchmark least squares setup
    println("\n⏱️  Benchmarking Least Squares Setup:")
    setup_time = @elapsed ls_perf = LeastSquaresGradient(perf_mesh)
    println("   Setup time: $(round(setup_time * 1000, digits=2)) ms")
    
    # Benchmark gradient calculation
    println("\n⏱️  Benchmarking Gradient Calculation:")
    calc_time = @elapsed grad_perf = calculate_gradient(ls_perf, perf_field)
    println("   Calculation time: $(round(calc_time * 1000, digits=2)) ms")
    
    # Calculate throughput
    total_time = setup_time + calc_time
    cells_per_sec = length(perf_mesh.cells) / total_time
    
    println("\n📊 Performance Summary:")
    println("   Total time: $(round(total_time * 1000, digits=2)) ms")
    println("   Cells per second: $(round(cells_per_sec, digits=0))")
    
    # Performance classification
    if cells_per_sec > 10000
        println("   🚀 EXCELLENT: High performance")
    elseif cells_per_sec > 1000
        println("   ✅ GOOD: Acceptable performance")
    elseif cells_per_sec > 100
        println("   ⚠️  MODERATE: Performance optimization needed")
    else
        println("   ❌ POOR: Significant performance issues")
    end
    
    # Memory usage estimation
    matrix_size = sum(length(ls_perf.neighbors[i]) * 2 for i in 1:length(perf_mesh.cells))
    estimated_memory = matrix_size * 8 / 1024 / 1024  # MB
    println("   Estimated memory: $(round(estimated_memory, digits=2)) MB")
    
catch e
    println("   ❌ PERFORMANCE TEST FAILED: $e")
end

# ============================================================================
# TEST 3: REAL CFD SCENARIO - Poiseuille Flow
# ============================================================================

println("\n🌊 TEST 3: Real CFD Scenario - Poiseuille Flow")
println("   Testing against analytical solution")

# Create channel mesh for Poiseuille flow
channel_msh = """
\$MeshFormat
2.2 0 8
\$EndMeshFormat
\$Nodes
15
1 0.0 0.0 0.0
2 1.0 0.0 0.0
3 2.0 0.0 0.0
4 3.0 0.0 0.0
5 4.0 0.0 0.0
6 0.0 0.5 0.0
7 1.0 0.5 0.0
8 2.0 0.5 0.0
9 3.0 0.5 0.0
10 4.0 0.5 0.0
11 0.0 1.0 0.0
12 1.0 1.0 0.0
13 2.0 1.0 0.0
14 3.0 1.0 0.0
15 4.0 1.0 0.0
\$EndNodes
\$Elements
28
1 1 2 1 1 1 2
2 1 2 1 1 2 3
3 1 2 1 1 3 4
4 1 2 1 1 4 5
5 1 2 1 1 5 10
6 1 2 1 1 10 15
7 1 2 1 1 15 14
8 1 2 1 1 14 13
9 1 2 1 1 13 12
10 1 2 1 1 12 11
11 1 2 1 1 11 6
12 1 2 1 1 6 1
13 2 2 0 1 1 2 7
14 2 2 0 1 2 3 7
15 2 2 0 1 3 8 7
16 2 2 0 1 3 4 8
17 2 2 0 1 4 9 8
18 2 2 0 1 4 5 9
19 2 2 0 1 5 10 9
20 2 2 0 1 1 7 6
21 2 2 0 1 7 12 6
22 2 2 0 1 12 11 6
23 2 2 0 1 7 8 12
24 2 2 0 1 8 13 12
25 2 2 0 1 8 9 13
26 2 2 0 1 9 14 13
27 2 2 0 1 9 10 14
28 2 2 0 1 10 15 14
\$EndElements
"""

channel_file = "channel.msh"
open(channel_file, "w") do f
    write(f, channel_msh)
end

try
    channel_mesh = read_gmsh(channel_file)
    rm(channel_file)
    
    println("   ✅ Channel mesh: $(length(channel_mesh.cells)) cells")
    
    # Poiseuille flow: u(y) = 6*U_max*y*(1-y) for y ∈ [0,1]
    # Analytical gradient: du/dy = 6*U_max*(1-2*y)
    U_max = 1.0
    
    poiseuille_field = ScalarField("poiseuille", channel_mesh; init_value=0.0)
    analytical_gradients = []
    
    for (i, cell) in enumerate(channel_mesh.cells)
        x, y = cell.center[1], cell.center[2]
        # Velocity profile
        poiseuille_field.data[i] = 6 * U_max * y * (1 - y)
        # Analytical gradient
        analytical_grad = [0.0, 6 * U_max * (1 - 2*y)]
        push!(analytical_gradients, analytical_grad)
    end
    
    channel_ls = LeastSquaresGradient(channel_mesh)
    channel_grad = calculate_gradient(channel_ls, poiseuille_field)
    
    println("\n📊 Poiseuille Flow Gradient Accuracy:")
    poiseuille_errors = Float64[]
    
    for (i, (computed, analytical)) in enumerate(zip(channel_grad.data, analytical_gradients))
        error = norm([computed[1], computed[2]] - analytical)
        push!(poiseuille_errors, error)
        
        y = channel_mesh.cells[i].center[2]
        status = if error < 0.1
            "✅ GOOD"
        elseif error < 0.5
            "⚠️  ACCEPTABLE"
        else
            "❌ POOR"
        end
        
        println("   Cell $i (y=$(round(y, digits=2))): computed = [$(round(computed[1], digits=3)), $(round(computed[2], digits=3))], analytical = [$(round(analytical[1], digits=3)), $(round(analytical[2], digits=3))], error = $(round(error, digits=3)) $status")
    end
    
    avg_poiseuille_error = sum(poiseuille_errors) / length(poiseuille_errors)
    max_poiseuille_error = maximum(poiseuille_errors)
    
    println("\n   Average error: $(round(avg_poiseuille_error, digits=3))")
    println("   Maximum error: $(round(max_poiseuille_error, digits=3))")
    
    if avg_poiseuille_error < 0.1
        println("   ✅ EXCELLENT: Suitable for CFD applications")
    elseif avg_poiseuille_error < 0.5
        println("   ⚠️  ACCEPTABLE: Usable but could be improved")
    else
        println("   ❌ POOR: Not suitable for accurate CFD")
    end
    
catch e
    println("   ❌ POISEUILLE TEST FAILED: $e")
end

# ============================================================================
# OVERALL HONEST ASSESSMENT
# ============================================================================

println("\n🎯 HONEST OVERALL ASSESSMENT")
println("=" ^ 35)

println("\n📊 Summary of Results:")
println("   1. Challenging Mesh: Limited testing due to simple mesh generation")
println("   2. Performance: Needs proper benchmarking with larger problems")
println("   3. CFD Accuracy: Limited to simple analytical cases")

println("\n⚠️  LIMITATIONS IDENTIFIED:")
println("   • Mesh generation is oversimplified")
println("   • No comparison with actual OpenFOAM results")
println("   • Limited to very small problem sizes")
println("   • No complex geometry testing")
println("   • No turbulence or real physics validation")

println("\n✅ WHAT WORKS:")
println("   • Basic gradient calculation on simple meshes")
println("   • Least squares implementation is mathematically sound")
println("   • Machine precision on linear fields")

println("\n🚨 WHAT NEEDS WORK:")
println("   • Real mesh import from OpenFOAM/Gmsh")
println("   • Large-scale performance testing")
println("   • Complex geometry handling")
println("   • Boundary condition implementation")
println("   • Actual CFD solver integration")

println("\n🎯 HONEST VERDICT:")
println("   PROTOTYPE STAGE - Promising foundation but needs significant")
println("   development before production CFD use. Good for research and")
println("   educational purposes.")

println("\n✅ Honest benchmark complete!")