# Simple test to check if the gradient fix works

push!(LOAD_PATH, joinpath(@__DIR__, "..", "..", "src"))

println("Testing gradient fix...")

try
    using CFD
    using LinearAlgebra
    using StaticArrays
    using CFD.CFDCore: ScalarField, Face, Cell, Node, UnstructuredMesh
    import CFD.Numerics.fvc
    
    println("✅ CFD module loaded successfully")
    
    # Create a very simple 2-cell mesh
    nodes = [
        Node(1, SVector(0.0, 0.0, 0.0), true),   # Left
        Node(2, SVector(0.5, 0.0, 0.0), false),  # Center
        Node(3, SVector(1.0, 0.0, 0.0), true),   # Right
    ]
    
    cells = [
        Cell(1, [1,2], [1,2], SVector(0.25, 0.0, 0.0), 0.5),
        Cell(2, [2,3], [2,3], SVector(0.75, 0.0, 0.0), 0.5)
    ]
    
    faces = [
        Face(1, [1], SVector(0.0, 0.0, 0.0), 1.0, SVector(-1.0, 0.0, 0.0), 1, -1, true),   # Left boundary
        Face(2, [2], SVector(0.5, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 1, 2, false),    # Internal
        Face(3, [3], SVector(1.0, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 2, -1, true)     # Right boundary
    ]
    
    boundaries = Dict("left" => [1], "right" => [3])
    cell_to_cell = [[2], [1]]
    face_to_cell = [(1,-1), (1,2), (2,-1)]
    bbox = (SVector(0.0, 0.0, 0.0), SVector(1.0, 0.0, 0.0))
    
    mesh = UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)
    
    println("✅ Simple mesh created")
    
    # Create linear field: φ = 2x (so gradient should be [2, 0, 0])
    phi_data = [0.5, 1.5]  # At x=0.25 and x=0.75
    
    # Use Dirichlet BCs at both ends to pin the solution
    bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
        "left" => CFDCore.DirichletBC((x,y,z,t) -> 0.0),
        "right" => CFDCore.DirichletBC((x,y,z,t) -> 2.0)  # φ(1) = 2.0
    )
    
    phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)
    
    println("✅ Field created: φ = [$(phi_data[1]), $(phi_data[2])]")
    
    # Calculate gradient
    grad_phi = fvc.grad(phi_field, CFD.Numerics.GaussGradient())
    
    println("✅ Gradient calculated")
    println("Gradient results:")
    for i in 1:2
        println("  Cell $i: $(grad_phi.data[i])")
    end
    
    # Expected gradient for φ = 2x is [2, 0, 0]
    expected = SVector(2.0, 0.0, 0.0)
    errors = [norm(grad_phi.data[i] - expected) for i in 1:2]
    max_error = maximum(errors)
    
    println("Expected gradient: $expected")
    println("Gradient results:")
    for i in 1:2
        println("  Cell $i: $(grad_phi.data[i]), error: $(errors[i])")
    end
    
    if max_error < 1e-10  # Much tighter tolerance for machine precision
        println("✅ GRADIENT FIX SUCCESSFUL!")
    else
        println("❌ Gradient still has issues")
    end
    
catch e
    println("❌ Error during test: $e")
    @show stacktrace(catch_backtrace())
end