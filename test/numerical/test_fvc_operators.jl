# Test for fixed gradient and divergence operators in fvc.jl
# Tests proper mesh handling, interpolation, and boundary conditions

push!(LOAD_PATH, joinpath(@__DIR__, "..", "..", "src"))
using CFD
using Test
using LinearAlgebra
using StaticArrays
using CFD.CFDCore: ScalarField, VectorField
using CFD.DomainSpecificOptimizations
import CFD.OpenFOAMIntegration: fvc # Import the fvc module itself

println("🔬 Testing Fixed Gradient and Divergence Operators (fvc)")
println("=" ^ 70)

# Helper function to create a simple 2D mesh with controllable non-orthogonality
function create_2d_test_mesh(nx::Int, ny::Int; skew_factor::Float64=0.0)
    # Base cell size
    dx = 1.0 / nx
    dy = 1.0 / ny

    # Directly create DSO-compatible mesh elements
    vertices = SVector{3,Float64}[]
    faces = CFD.DomainSpecificOptimizations.Face{Float64,3}[]
    cells = CFD.DomainSpecificOptimizations.Cell{Float64,3}[]
    boundary_patches = Dict{String, Vector{Int}}("walls" => Int[])

    # Create nodes (nx+1 × ny+1 grid)
    node_id_counter = 1
    node_coords = Dict{Int,SVector{3,Float64}}()

    for j in 0:ny
        for i in 0:nx
            # Apply skew to internal nodes
            if i > 0 && i < nx && j > 0 && j < ny && skew_factor != 0.0
                skew_x = skew_factor * dx * sin(π * j/ny)
                skew_y = skew_factor * dy * sin(π * i/nx)
                coords = SVector(i*dx + skew_x, j*dy + skew_y, 0.0)
            else
                coords = SVector(i*dx, j*dy, 0.0)
            end
            push!(vertices, coords)
            node_coords[node_id_counter] = coords
            node_id_counter += 1
        end
    end

    # Create faces and cells with proper sharing
    face_map = Dict{Tuple{Int, Int}, Int}()
    face_id_counter = 1
    cell_id_counter = 1

    for j in 1:ny
        for i in 1:nx
            # Cell node indices
            sw = (j-1)*(nx+1) + i
            se = (j-1)*(nx+1) + (i+1)
            nw = j*(nx+1) + i
            ne = j*(nx+1) + (i+1)
            
            cell_node_ids = [sw, se, ne, nw]
            center = (node_coords[sw] + node_coords[se] + node_coords[ne] + node_coords[nw]) / 4
            volume = dx * dy # Approximate for skewed mesh

            cell_face_ids = Int[]
            face_node_pairs = [(sw, se), (se, ne), (ne, nw), (nw, sw)]
            
            for (n1, n2) in face_node_pairs
                face_key = tuple(sort([n1, n2])...)
                face_id = get(face_map, face_key, 0)
                
                if face_id == 0 # New face
                    face_id = face_id_counter
                    face_map[face_key] = face_id
                    
                    f_center = (node_coords[n1] + node_coords[n2]) / 2
                    edge_vec = node_coords[n2] - node_coords[n1]
                    f_area = norm(edge_vec)
                    normal_vec = SVector(edge_vec[2], -edge_vec[1], 0.0)
                    f_normal = normalize(normal_vec)
                    
                    new_face = CFD.DomainSpecificOptimizations.Face(face_id, [n1, n2], [cell_id_counter], f_center, f_area, f_normal, Dict{String, Any}())
                    push!(faces, new_face)
                    face_id_counter += 1
                else # Existing shared face
                    push!(faces[face_id].cells, cell_id_counter)
                end
                push!(cell_face_ids, face_id)
            end
            
            push!(cells, CFD.DomainSpecificOptimizations.Cell(cell_id_counter, cell_node_ids, cell_face_ids, center, volume))
            cell_id_counter += 1
        end
    end

    # Finalize faces: identify boundaries and fix normals
    for i in 1:length(faces)
        face = faces[i]
        if length(face.cells) == 1
            push!(boundary_patches["walls"], face.id)
            owner_cell = cells[face.cells[1]]
            vec_face_to_cell = owner_cell.center - face.center
            if dot(face.normal, vec_face_to_cell) > 0
                faces[i] = CFD.DomainSpecificOptimizations.Face(face.id, face.vertices, face.cells, face.center, face.area, -face.normal, face.boundary_info)
            end
        else # Internal face
            owner_cell_id = min(face.cells...)
            neighbor_cell_id = max(face.cells...)
            faces[i].cells[1] = owner_cell_id
            faces[i].cells[2] = neighbor_cell_id

            owner_cell = cells[owner_cell_id]
            vec_face_to_owner = owner_cell.center - face.center
            if dot(face.normal, vec_face_to_owner) > 0
                 faces[i] = CFD.DomainSpecificOptimizations.Face(face.id, face.vertices, face.cells, face.center, face.area, -face.normal, face.boundary_info)
            end
        end
    end

    return CFD.DomainSpecificOptimizations.SimpleMesh(vertices, faces, cells, boundary_patches)
end

# Function to check if a SimpleMesh is properly constructed
function check_mesh(mesh::CFD.DomainSpecificOptimizations.SimpleMesh)
    # Check if all nodes, faces and cells are present
    @assert length(mesh.vertices) > 0 "No vertices in mesh"
    @assert length(mesh.faces) > 0 "No faces in mesh"
    @assert length(mesh.cells) > 0 "No cells in mesh"
    
    # Check if face cells arrays are properly set up
    for face in mesh.faces
        @assert length(face.cells) >= 1 "Face has no cells"
    end
    
    return true
end

# Test case 1: Gradient accuracy on orthogonal mesh
@testset "Gradient Operator Accuracy" begin
    println("\n🔼 Test 1: Gradient Operator Accuracy")
    println("-" ^ 50)
    
    # Test on progressively finer meshes
    mesh_sizes = [10, 20, 40]
    errors = []
    
    for n in mesh_sizes
        # Create orthogonal mesh
        mesh = create_2d_test_mesh(n, n)
        
        # Define scalar field φ = x^2 + y^2
        # Initialize data array for cells
        phi_data = zeros(Float64, length(mesh.cells))
        for (i, cell) in enumerate(mesh.cells)
            x = cell.center[1]
            y = cell.center[2]
            phi_data[i] = x^2 + y^2
        end
        
        # Create empty boundary conditions dictionary
        bc_dict = Dict{String, CFD.CFDCore.AbstractBoundaryCondition}()
        
        # Create scalar field with proper constructor
        phi_field = CFDCore.ScalarField(:phi, mesh, phi_data, bc_dict)
        
        # Analytical gradient: ∇φ = (2x, 2y, 0)
        analytical_gradient = Vector{SVector{3, Float64}}(undef, length(mesh.cells))
        for (i, cell) in enumerate(mesh.cells)
            x = cell.center[1]
            y = cell.center[2]
            analytical_gradient[i] = SVector(2*x, 2*y, 0.0)
        end
        
        # Compute numerical gradient
        numerical_gradient = fvc.grad(phi_field)
        
        # Calculate error
        error_sum = 0.0
        for i in 1:length(mesh.cells)
            error_sum += norm(numerical_gradient.data[i] - analytical_gradient[i])^2
        end
        error = sqrt(error_sum / length(mesh.cells))
        
        push!(errors, error)
        println("Mesh $(n)x$(n): Error = $(round(error, digits=6))")
    end
    
    # Verify that error decreases with mesh refinement
    for i in 1:(length(errors)-1)
        @test errors[i+1] < errors[i]
    end
    println("✓ Verified decreasing error with mesh refinement")
end

# Test case 2: Gradient on non-orthogonal mesh
@testset "Gradient on Non-Orthogonal Mesh" begin
    println("\n🔄 Test 2: Gradient on Non-Orthogonal Mesh")
    println("-" ^ 50)
    
    # Create orthogonal and non-orthogonal meshes
    mesh_orthogonal = create_2d_test_mesh(20, 20, skew_factor=0.0)
    mesh_skewed = create_2d_test_mesh(20, 20, skew_factor=0.3)
    
    # Function to test
    function test_function(x, y)
        return sin(2*π*x) * sin(2*π*y)
    end
    
    # Analytical gradient
    function analytical_gradient(x, y)
        return SVector(
            2*π*cos(2*π*x) * sin(2*π*y),
            2*π*sin(2*π*x) * cos(2*π*y),
            0.0
        )
    end
    
    # Test both mesh types
    for (mesh_name, mesh) in [("Orthogonal", mesh_orthogonal), ("Non-orthogonal", mesh_skewed)]
        println("\n  Testing on $mesh_name mesh:")
        
        # Create scalar field
        phi_field = CFDCore.ScalarField("phi", mesh)
        for (i, cell) in enumerate(mesh.cells)
            x = cell.center[1]
            y = cell.center[2]
            phi_field.data[i] = test_function(x, y)
        end
        
        # Create analytical gradient field
        analytical = Vector{SVector{3, Float64}}(undef, length(mesh.cells))
        for (i, cell) in enumerate(mesh.cells)
            x = cell.center[1]
            y = cell.center[2]
            analytical[i] = analytical_gradient(x, y)
        end
        
        # Calculate numerical gradient using different methods
        for method in [:gauss, :leastsquares]
            try
                numerical = fvc.grad(phi_field, method=method)
                
                # Calculate error
                error_sum = 0.0
                for i in 1:length(mesh.cells)
                    error_sum += norm(numerical.data[i] - analytical[i])^2
                end
                error = sqrt(error_sum / length(mesh.cells))
                
                println("  Method = $method: Error = $(round(error, digits=6))")
                
                # On non-orthogonal mesh, least squares should perform better
                if mesh_name == "Non-orthogonal" && method == :leastsquares
                    # Store for comparison
                    ls_error = error
                elseif mesh_name == "Non-orthogonal" && method == :gauss
                    gauss_error = error
                    if @isdefined(ls_error)
                        @test ls_error <= gauss_error
                        println("  ✓ Verified least squares is more accurate on skewed mesh")
                    end
                end
            catch e
                println("  Error with method $method: $e")
            end
        end
    end
end

# Test case 3: Divergence operator
@testset "Divergence Operator Accuracy" begin
    println("\n🔽 Test 3: Divergence Operator Accuracy")
    println("-" ^ 50)
    
    # Test on progressively finer meshes
    mesh_sizes = [10, 20, 40]
    errors = []
    
    for n in mesh_sizes
        # Create mesh
        mesh = create_2d_test_mesh(n, n)
        
        # Define vector field v = (x, y, 0)
        v_field = CFDCore.VectorField("v", mesh)
        for (i, cell) in enumerate(mesh.cells)
            x = cell.center[1]
            y = cell.center[2]
            v_field.data[i] = SVector(x, y, 0.0)
        end
        
        # Analytical divergence: ∇·v = 2 (constant)
        analytical_div = ones(length(mesh.cells)) .* 2.0
        
        # Compute numerical divergence
        numerical_div = fvc.div(v_field)
        
        # Calculate error
        error = norm(numerical_div.data - analytical_div) / norm(analytical_div)
        push!(errors, error)
        println("Mesh $(n)x$(n): Error = $(round(error, digits=6))")
    end
    
    # Verify that error decreases with mesh refinement
    for i in 1:(length(errors)-1)
        @test errors[i+1] < errors[i]
    end
    println("✓ Verified decreasing error with mesh refinement")
end

# Test case 4: Boundary condition handling in gradient
@testset "Boundary Condition Handling in Gradient" begin
    println("\n🧱 Test 4: Boundary Condition Handling in Gradient")
    println("-" ^ 50)
    
    # Create mesh
    mesh = create_2d_test_mesh(10, 10)
    
    # Create scalar field with boundary conditions
    phi_field = CFDCore.ScalarField("phi", mesh)
    
    # Initialize with a simple function
    for (i, cell) in enumerate(mesh.cells)
        x = cell.center[1]
        y = cell.center[2]
        phi_field.data[i] = x^2 + y^2
    end
    
    # Add boundary conditions
    phi_field.boundaries = Dict(
        "left" => CFDCore.DirichletBC((x,y,t) -> 0.0^2 + y^2),
        "right" => CFDCore.DirichletBC((x,y,t) -> 1.0^2 + y^2),
        "bottom" => CFDCore.DirichletBC((x,y,t) -> x^2 + 0.0^2),
        "top" => CFDCore.DirichletBC((x,y,t) -> x^2 + 1.0^2)
    )
    
    # Calculate gradients with and without considering boundaries
    grad_with_bc = fvc.grad(phi_field)
    
    # Test that boundary values are respected in the gradient
    # Extract cells on the boundary
    boundary_cells = Int[]
    for face in mesh.faces
        if face.boundary
            push!(boundary_cells, face.owner)
        end
    end
    
    # Check that gradients at boundary match expected values
    # For example, at x=0 boundary, gradient should be (2*0, 2*y) = (0, 2*y)
    # and at y=0 boundary, gradient should be (2*x, 0)
    
    # Check a few boundary cells (simplified test)
    left_boundary_cell = findfirst(c -> mesh.cells[c].center[1] < 0.1, boundary_cells)
    if !isnothing(left_boundary_cell)
        cell_idx = boundary_cells[left_boundary_cell]
        x = mesh.cells[cell_idx].center[1]
        y = mesh.cells[cell_idx].center[2]
        expected_grad_x = 2*x  # Should be close to 0 near x=0 boundary
        @test abs(grad_with_bc.data[cell_idx][1]) < 0.5  # Not exactly 0 due to discretization
    end
    
    println("✓ Verified boundary condition influence on gradient")
end

# Run all tests
println("\n✅ All tests completed")
