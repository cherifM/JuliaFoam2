#!/usr/bin/env julia

# Compare simple vs sophisticated FVM implementations
using Pkg
Pkg.activate(".")
using CFD
using StaticArrays
using LinearAlgebra
using SparseArrays

# Include our simple FVM module
include("src/Numerics/simple_fvm.jl")
using .simple_fvm

println("=== Simple vs Sophisticated FVM Comparison ===")

# Test function to create fields
function create_test_fields(mesh, field_type::Symbol)
    n_cells = length(mesh.cells)
    
    if field_type == :quadratic
        # φ = x² for Laplacian test
        data = [c.center[1]^2 for c in mesh.cells]
    elseif field_type == :linear
        # φ = x for gradient test
        data = [c.center[1] for c in mesh.cells]
    elseif field_type == :constant_vector
        # U = [1, 0, 0] for divergence test
        data = [SVector(1.0, 0.0, 0.0) for _ in 1:n_cells]
    else
        error("Unknown field type: $field_type")
    end
    
    return data
end

# Test both mesh sizes
for (nx, ny, nz) in [(2, 2, 2), (3, 3, 3)]
    println("\n" * "="^60)
    println("TESTING $(nx)×$(ny)×$(nz) MESH")
    println("="^60)
    
    # Create meshes
    simple_mesh = simple_fvm.create_simple_mesh(nx, ny, nz)
    sophisticated_mesh = CFD.Utilities.create_unit_cube_mesh(nx, ny, nz)
    
    println("Simple mesh: $(length(simple_mesh.cell_centers)) cells, $(length(simple_mesh.faces)) faces")
    println("Sophisticated mesh: $(length(sophisticated_mesh.cells)) cells, $(length(sophisticated_mesh.faces)) faces")
    
    # === TEST 1: LAPLACIAN MATRIX ===
    println("\n--- Test 1: Laplacian Matrix Assembly ---")
    
    # Simple implementation
    simple_lap = simple_fvm.simple_laplacian(simple_mesh, 1.0, dirichlet_value=0.0)
    simple_props = simple_fvm.analyze_matrix(simple_lap, "Simple Laplacian")
    
    # Sophisticated implementation
    phi_data = create_test_fields(sophisticated_mesh, :quadratic)
    bcs = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}(
        "inlet" => CFD.CFDCore.DirichletBC((x, y, z, t) -> 0.0),
        "outlet" => CFD.CFDCore.DirichletBC((x, y, z, t) -> 0.0),
        "walls" => CFD.CFDCore.DirichletBC((x, y, z, t) -> 0.0),
    )
    phi_field = CFD.CFDCore.Field{Float64, 3, typeof(sophisticated_mesh)}(
        :phi, sophisticated_mesh, phi_data, bcs, nothing, nothing
    )
    
    sophisticated_lap = CFD.Numerics.fvm.laplacian(1.0, phi_field)
    
    println("\nSophisticated Laplacian Matrix:")
    println("  Size: $(size(sophisticated_lap.A))")
    println("  Non-zeros: $(nnz(sophisticated_lap.A))")
    println("  Diagonal sum: $(sum(diag(sophisticated_lap.A)))")
    
    # Compare matrix properties
    soph_diagonal = diag(sophisticated_lap.A)
    soph_all_pos = all(soph_diagonal .> 0)
    soph_symmetric = norm(sophisticated_lap.A - sophisticated_lap.A') < 1e-10
    
    println("\nMatrix comparison:")
    println("  Simple - Symmetric: $(simple_props["symmetric"]), Positive diagonal: $(simple_props["positive_diagonal"])")
    println("  Sophisticated - Symmetric: $soph_symmetric, Positive diagonal: $soph_all_pos")
    
    # Test Laplacian computation
    simple_lap_values = simple_fvm.test_laplacian_solution(simple_mesh, simple_lap)
    
    # Sophisticated Laplacian test
    soph_lap_values = sophisticated_lap.A * phi_data - sophisticated_lap.b
    println("\nSophisticated Laplacian test (φ = x²):")
    println("  Computed: $(soph_lap_values[1:min(5, length(soph_lap_values))])")
    println("  Max error: $(maximum(abs.(soph_lap_values .- 2.0)))")
    
    # === TEST 2: DIVERGENCE MATRIX (CONVECTION) ===
    println("\n--- Test 2: Divergence Matrix Assembly ---")
    
    # Create velocity field
    U_simple = [SVector(1.0, 0.0, 0.0) for _ in 1:length(simple_mesh.cell_centers)]
    U_sophisticated = [SVector(1.0, 0.0, 0.0) for _ in 1:length(sophisticated_mesh.cells)]
    
    # Simple implementation
    simple_div = simple_fvm.simple_div(simple_mesh, U_simple, scheme=:upwind)
    simple_div_props = simple_fvm.analyze_matrix(simple_div, "Simple Divergence")
    
    # Sophisticated implementation - need face fluxes
    # First compute face fluxes
    face_fluxes = zeros(length(sophisticated_mesh.faces))
    for (f_idx, face) in enumerate(sophisticated_mesh.faces)
        if face.neighbor_idx > 0
            U_face = 0.5 * (U_sophisticated[face.owner_idx] + U_sophisticated[face.neighbor_idx])
        else
            U_face = U_sophisticated[face.owner_idx]
        end
        face_fluxes[f_idx] = dot(U_face, face.Sf)
    end
    
    # Create flux field
    flux_field = CFD.CFDCore.Field{Float64, 3, typeof(sophisticated_mesh)}(
        :flux, sophisticated_mesh, face_fluxes, Dict(), nothing, nothing
    )
    
    # Create scalar field for divergence
    phi_div_data = ones(length(sophisticated_mesh.cells))
    phi_div_field = CFD.CFDCore.Field{Float64, 3, typeof(sophisticated_mesh)}(
        :phi, sophisticated_mesh, phi_div_data, bcs, nothing, nothing
    )
    
    sophisticated_div = CFD.Numerics.fvm.div(flux_field, phi_div_field, scheme=:upwind)
    
    println("\nSophisticated Divergence Matrix:")
    println("  Size: $(size(sophisticated_div.A))")
    println("  Non-zeros: $(nnz(sophisticated_div.A))")
    
    # Check conservation
    soph_row_sums = sophisticated_div.A * ones(size(sophisticated_div.A, 1))
    println("  Max row sum: $(maximum(abs.(soph_row_sums))) (should be ~0)")
    
    # === TEST 3: SOLVE A SIMPLE SYSTEM ===
    println("\n--- Test 3: Solving Laplacian System ---")
    
    # Solve -∇²φ = 1 with φ = 0 on boundaries
    n_cells_simple = length(simple_mesh.cell_centers)
    n_cells_soph = length(sophisticated_mesh.cells)
    
    # Add source term
    simple_lap.b .+= 1.0
    sophisticated_lap.b .+= 1.0
    
    # Solve
    phi_simple = simple_lap.A \ simple_lap.b
    phi_sophisticated = sophisticated_lap.A \ sophisticated_lap.b
    
    println("\nSolution statistics:")
    println("  Simple - min: $(minimum(phi_simple)), max: $(maximum(phi_simple))")
    println("  Sophisticated - min: $(minimum(phi_sophisticated)), max: $(maximum(phi_sophisticated))")
    
    # === SUMMARY ===
    println("\n--- SUMMARY for $(nx)×$(ny)×$(nz) mesh ---")
    
    lap_error_simple = maximum(abs.(simple_lap_values .- 2.0))
    lap_error_soph = maximum(abs.(soph_lap_values .- 2.0))
    
    println("Laplacian:")
    println("  Simple - Error: $(lap_error_simple < 0.1 ? "✅" : "❌") ($lap_error_simple)")
    println("  Sophisticated - Error: $(lap_error_soph < 0.1 ? "✅" : "❌") ($lap_error_soph)")
    
    println("Matrix properties:")
    println("  Simple - Symmetric: $(simple_props["symmetric"] ? "✅" : "❌"), Conservative: $(simple_props["conservative"] ? "✅" : "❌")")
    println("  Sophisticated - Symmetric: $(soph_symmetric ? "✅" : "❌"), Conservative: $(maximum(abs.(soph_row_sums)) < 1e-10 ? "✅" : "❌")")
end

println("\n" * "="^60)
println("ANALYSIS COMPLETE")
println("="^60)

# Additional diagnostic: Check specific matrix entries
println("\n=== DETAILED MATRIX INSPECTION ===")

# Create a small 2×2×2 mesh for detailed analysis
simple_mesh_2x2x2 = simple_fvm.create_simple_mesh(2, 2, 2)
sophisticated_mesh_2x2x2 = CFD.Utilities.create_unit_cube_mesh(2, 2, 2)

# Build Laplacian matrices
simple_lap_2x2x2 = simple_fvm.simple_laplacian(simple_mesh_2x2x2, 1.0)
phi_data_2x2x2 = [c.center[1]^2 for c in sophisticated_mesh_2x2x2.cells]
bcs_2x2x2 = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}()
phi_field_2x2x2 = CFD.CFDCore.Field{Float64, 3, typeof(sophisticated_mesh_2x2x2)}(
    :phi, sophisticated_mesh_2x2x2, phi_data_2x2x2, bcs_2x2x2, nothing, nothing
)
sophisticated_lap_2x2x2 = CFD.Numerics.fvm.laplacian(1.0, phi_field_2x2x2)

println("\nSimple Laplacian matrix (2×2×2):")
display(Matrix(simple_lap_2x2x2.A))

println("\n\nSophisticated Laplacian matrix (2×2×2):")
display(Matrix(sophisticated_lap_2x2x2.A))

# Check face connectivity
println("\n\n=== FACE CONNECTIVITY CHECK ===")
println("Checking first few faces in 3×3×3 mesh...")

sophisticated_mesh_3x3x3 = CFD.Utilities.create_unit_cube_mesh(3, 3, 3)
for (i, face) in enumerate(sophisticated_mesh_3x3x3.faces[1:10])
    if face.neighbor_idx > 0
        owner_center = sophisticated_mesh_3x3x3.cells[face.owner_idx].center
        neighbor_center = sophisticated_mesh_3x3x3.cells[face.neighbor_idx].center
        d_cells = neighbor_center - owner_center
        
        alignment = dot(normalize(face.Sf), normalize(d_cells))
        
        println("Face $i: Owner $(face.owner_idx) → Neighbor $(face.neighbor_idx)")
        println("  Alignment: $alignment $(alignment > 0.9 ? "✅" : "⚠️")")
    end
end



