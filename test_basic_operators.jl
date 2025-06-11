#!/usr/bin/env julia
# Basic Operators Test - Quick verification of core functionality

push!(LOAD_PATH, joinpath(@__DIR__, "src"))

println("🔧 Testing Basic Finite Volume Operators")
println("=" ^ 50)

try
    using CFD
    println("✅ CFD module loaded successfully")
catch e
    println("❌ Failed to load CFD module: $e")
    exit(1)
end

try
    using CFD.CFDCore: ScalarField, VectorField, DirichletBC, NeumannBC
    using CFD.Utilities
    import CFD.Numerics.fvc
    import CFD.Numerics.fvm
    using LinearAlgebra
    using StaticArrays
    println("✅ All required modules imported")
catch e
    println("❌ Failed to import required modules: $e")
    exit(1)
end

# Test 1: Create a simple mesh
println("\n📐 Test 1: Creating simple mesh")
try
    mesh = CFD.Utilities.create_unit_cube_mesh(3, 3, 3)
    println("✅ Created 3x3x3 mesh with $(length(mesh.cells)) cells and $(length(mesh.faces)) faces")
catch e
    println("❌ Failed to create mesh: $e")
    exit(1)
end

# Test 2: Create scalar field
println("\n📊 Test 2: Creating scalar field")
try
    mesh = CFD.Utilities.create_unit_cube_mesh(3, 3, 3)
    data = [cell.center[1]^2 + cell.center[2]^2 for cell in mesh.cells]
    bcs = Dict{String, Any}()
    phi = CFD.CFDCore.ScalarField(:phi, mesh, data, bcs, nothing, nothing)
    println("✅ Created scalar field with $(length(phi.data)) values")
catch e
    println("❌ Failed to create scalar field: $e")
    exit(1)
end

# Test 3: Test gradient operator
println("\n📈 Test 3: Testing gradient operator")
try
    mesh = CFD.Utilities.create_unit_cube_mesh(5, 5, 5)
    data = [cell.center[1]^2 + cell.center[2]^2 for cell in mesh.cells]
    bcs = Dict{String, Any}()
    phi = CFD.CFDCore.ScalarField(:phi, mesh, data, bcs, nothing, nothing)
    
    grad_phi = CFD.Numerics.fvc.grad(phi)
    max_grad = maximum(norm.(grad_phi.data))
    println("✅ Gradient operator works! Max gradient magnitude: $(round(max_grad, digits=4))")
catch e
    println("❌ Gradient operator failed: $e")
    println("Stack trace:")
    for (exc, bt) in Base.catch_stack()
        showerror(stdout, exc, bt)
        println()
    end
end

# Test 4: Test divergence operator
println("\n📉 Test 4: Testing divergence operator")
try
    mesh = CFD.Utilities.create_unit_cube_mesh(5, 5, 5)
    # Create a simple vector field
    vector_data = [SVector(cell.center[2], -cell.center[1], 0.0) for cell in mesh.cells]
    bcs = Dict{String, Any}()
    U = CFD.CFDCore.VectorField(:U, mesh, vector_data, bcs, nothing, nothing)
    
    div_U = CFD.Numerics.fvc.div(U)
    max_div = maximum(abs.(div_U.data))
    println("✅ Divergence operator works! Max divergence: $(round(max_div, digits=6))")
    
    # This should be ~0 for rotational field (y, -x, 0)
    if max_div < 1e-6
        println("✅ Divergence-free field correctly computed")
    else
        println("⚠️  Divergence higher than expected for rotational field")
    end
catch e
    println("❌ Divergence operator failed: $e")
    println("Stack trace:")
    for (exc, bt) in Base.catch_stack()
        showerror(stdout, exc, bt)
        println()
    end
end

# Test 5: Test Laplacian operator
println("\n🔄 Test 5: Testing Laplacian operator")
try
    mesh = CFD.Utilities.create_unit_cube_mesh(5, 5, 5)
    data = [cell.center[1]^2 + cell.center[2]^2 for cell in mesh.cells]
    bcs = Dict{String, Any}()
    phi = CFD.CFDCore.ScalarField(:phi, mesh, data, bcs, nothing, nothing)
    
    lap_phi = CFD.Numerics.fvc.laplacian(1.0, phi)
    max_lap = maximum(abs.(lap_phi.data))
    println("✅ Laplacian operator works! Max laplacian: $(round(max_lap, digits=4))")
catch e
    println("❌ Laplacian operator failed: $e")
    println("Stack trace:")
    for (exc, bt) in Base.catch_stack()
        showerror(stdout, exc, bt)
        println()
    end
end

# Test 6: Test FVM matrix assembly
println("\n🔗 Test 6: Testing FVM matrix assembly")
try
    mesh = CFD.Utilities.create_unit_cube_mesh(5, 5, 5)
    data = ones(Float64, length(mesh.cells))
    bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
        "left" => CFD.CFDCore.DirichletBC((x,y,z,t) -> 0.0),
        "right" => CFD.CFDCore.DirichletBC((x,y,z,t) -> 1.0)
    )
    phi = CFD.CFDCore.ScalarField(:phi, mesh, data, bcs, nothing, nothing)
    
    fvm_matrix = CFD.Numerics.fvm.laplacian(1.0, phi)
    println("✅ FVM matrix assembly works! Matrix size: $(size(fvm_matrix.A))")
    println("   Non-zeros: $(nnz(fvm_matrix.A)), Sparsity: $(round(100*(1-nnz(fvm_matrix.A)/prod(size(fvm_matrix.A))), digits=1))%")
catch e
    println("❌ FVM matrix assembly failed: $e")
    println("Stack trace:")
    for (exc, bt) in Base.catch_stack()
        showerror(stdout, exc, bt)
        println()
    end
end

println("\n🎯 Basic operator tests completed!")
println("If all tests passed, the core finite volume operators are working.")
println("You can now run the comprehensive validation suite with:")
println("  julia test/validation/run_comprehensive_validation.jl")
