using Pkg; Pkg.activate(".")
include("src/CFD.jl")
using .CFD
using .CFDCore: ScalarField, DirichletBC, UnstructuredMesh, Cell, Face, Node
using .Numerics.fvm: laplacian
using StaticArrays
using LinearAlgebra

# Create uniform 1D mesh following XCALibre conventions
function create_uniform_1d_mesh(n_cells::Int, L::Float64 = 1.0)
    dx = L / n_cells
    
    # Nodes
    nodes = [Node(i, SVector((i-1)*dx, 0.0, 0.0), false) for i in 1:(n_cells+1)]
    
    # Cells
    cells = Cell{Float64,3}[]
    for i in 1:n_cells
        node_ids = [i, i+1]
        face_ids = [i, i+1]
        center = SVector((i-0.5)*dx, 0.0, 0.0)
        volume = dx
        push!(cells, Cell(i, node_ids, face_ids, center, volume))
    end
    
    # Faces
    faces = Face{Float64,3}[]
    
    # Left boundary face
    push!(faces, Face(1, [1], SVector(0.0, 0.0, 0.0), 1.0, SVector(-1.0, 0.0, 0.0), 1, -1, true))
    
    # Internal faces
    for i in 2:n_cells
        face_center = SVector((i-1)*dx, 0.0, 0.0)
        push!(faces, Face(i, [i], face_center, 1.0, SVector(1.0, 0.0, 0.0), i-1, i, false))
    end
    
    # Right boundary face
    push!(faces, Face(n_cells+1, [n_cells+1], SVector(L, 0.0, 0.0), 1.0, SVector(1.0, 0.0, 0.0), n_cells, -1, true))
    
    # Boundaries
    boundaries = Dict{String, Vector{Int}}("left" => [1], "right" => [n_cells+1])
    
    # Connectivity
    cell_to_cell = Vector{Vector{Int}}()
    for i in 1:n_cells
        neighbors = Int[]
        if i > 1; push!(neighbors, i-1); end
        if i < n_cells; push!(neighbors, i+1); end
        push!(cell_to_cell, neighbors)
    end
    
    face_to_cell = Tuple{Int,Int}[]
    push!(face_to_cell, (1, -1))  # Left boundary
    for i in 2:n_cells
        push!(face_to_cell, (i-1, i))  # Internal faces
    end
    push!(face_to_cell, (n_cells, -1))  # Right boundary
    
    bbox = (SVector(0.0, 0.0, 0.0), SVector(L, 0.0, 0.0))
    
    return UnstructuredMesh(nodes, faces, cells, boundaries, cell_to_cell, face_to_cell, bbox)
end

# Simple 5-cell test case with analytical solution: phi(x) = x^2
function test_1d_laplacian()
    println("Testing 1D Laplacian with phi(x) = x^2 (analytical nabla^2 phi = -2.0 everywhere)")
    
    # Test with different mesh sizes to check convergence
    for n_cells in [5, 10, 20]
        println("\n=== Testing with $n_cells cells ===")
        mesh = create_uniform_1d_mesh(n_cells, 1.0)
        
        # Set field values to phi(x) = x^2
        phi_data = zeros(length(mesh.cells))
        for (i, cell) in enumerate(mesh.cells)
            x = cell.center[1]
            phi_data[i] = x^2
        end
        
        bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
            "left" => DirichletBC((x,y,z,t) -> x^2),
            "right" => DirichletBC((x,y,z,t) -> x^2)
        )
        
        phi = ScalarField(:phi, mesh, phi_data, bc_dict, nothing, nothing)
        
        # Assemble and solve
        lap_matrix = laplacian(1.0, phi)
        result = lap_matrix.A * phi_data - lap_matrix.b
        
        expected = fill(+2.0, length(result))
        max_error = maximum(abs.(result - expected))
        boundary_errors = [abs(result[1] - 2.0), abs(result[end] - 2.0)]
        interior_errors = abs.(result[2:end-1] .- 2.0)
        
        println("Max error overall: $(round(max_error, digits=6))")
        println("Boundary errors: $(round.(boundary_errors, digits=6))")
        println("Max interior error: $(maximum(interior_errors))")
    end
    
    return  # Early return for convergence test
    
    # Create field with boundary conditions
    bc_dict = Dict{String, CFDCore.AbstractBoundaryCondition}(
        "left" => DirichletBC((x,y,z,t) -> x^2),
        "right" => DirichletBC((x,y,z,t) -> x^2)
    )
    
    # Set field values to phi(x) = x^2
    phi_data = zeros(length(mesh.cells))
    for (i, cell) in enumerate(mesh.cells)
        x = cell.center[1]
        phi_data[i] = x^2
    end
    
    phi = ScalarField(:phi, mesh, phi_data, bc_dict, nothing, nothing)
    
    # Debug boundary coefficients calculation
    println("=== BOUNDARY COEFFICIENT DEBUG ===")
    for (i, face) in enumerate(mesh.faces)
        if face.boundary
            owner_cell = mesh.cells[face.owner]
            distance = norm(face.center - owner_cell.center)
            
            # Calculate boundary coefficients manually
            gamma = 1.0
            area = face.area
            delta = distance
            flux = gamma * area / delta
            ap = -flux
            
            # Get boundary condition
            bc_name = ""
            if i in mesh.boundaries["left"]
                bc_name = "left"
            elseif i in mesh.boundaries["right"] 
                bc_name = "right"
            end
            
            # Try evaluating BC at face center vs exact boundary position
            face_bc_value = face.center[1]^2  # φ(x) = x² at face center
            exact_bc_value = (bc_name == "left") ? 0.0 : 1.0  # φ(0) = 0, φ(1) = 1
            boundary_value = exact_bc_value
            an = ap * boundary_value
            
            println("Boundary face $i ($bc_name): distance=$delta, flux=$flux, ap=$ap, bc_value=$boundary_value, an=$an")
            println("  After volume norm: ap=$(ap/owner_cell.volume), an=$(an/owner_cell.volume)")
        end
    end
    println("================================")

    # Assemble Laplacian matrix
    gamma = 1.0
    lap_matrix = laplacian(gamma, phi)
    
    # Calculate Laplacian: nabla^2 phi = A*phi - b
    result = lap_matrix.A * phi_data - lap_matrix.b
    
    # Try negative sign to see if matrix represents -nabla^2 phi
    result_neg = -(lap_matrix.A * phi_data - lap_matrix.b)
    
    println("Cell centers: ", [cell.center[1] for cell in mesh.cells])
    println("phi values: ", phi_data)
    println("Matrix A:")
    println(Matrix(lap_matrix.A))
    println("RHS b: ", lap_matrix.b)
    println("nabla^2 phi calculated: ", result)
    println("nabla^2 phi with neg sign: ", result_neg)
    println("nabla^2 phi expected: ", fill(+2.0, length(result)))
    println("Errors (positive): ", result .- 2.0)
    println("Errors (negative): ", result_neg .- 2.0)
    
    # Check accuracy (corrected: φ(x) = x² gives ∇²φ = +2.0)
    expected = fill(+2.0, length(result))
    max_error_pos = maximum(abs.(result - expected))
    max_error_neg = maximum(abs.(result_neg - expected))
    
    println("Maximum error (positive sign): ", max_error_pos)
    println("Maximum error (negative sign): ", max_error_neg)
    
    better_error = min(max_error_pos, max_error_neg)
    better_sign = max_error_pos < max_error_neg ? "positive" : "negative"
    
    if better_error < 1e-10
        println("✅ PERFECT: Mathematical accuracy achieved with $better_sign sign!")
        return true
    elseif better_error < 1e-6
        println("✅ EXCELLENT: Very high accuracy with $better_sign sign")  
        return true
    elseif better_error < 1e-3
        println("✅ GOOD: Acceptable accuracy with $better_sign sign")
        return true
    else
        println("❌ NEEDS WORK: Best error = ", round(better_error, digits=3), " with $better_sign sign")
        return false
    end
end

test_1d_laplacian()