using Test
using CFD         # To bring CFD into scope
using .CFD.Core   # For AbstractMesh, ScalarField, VectorField etc.
using .CFD.Numerics # For scheme types like GaussGradient
using .CFD.Numerics.fvc # To access functions like grad, div
using .CFD.Utilities   # For MeshReader

# It's often helpful to have using LinearAlgebra for norm, dot, etc. in tests
using LinearAlgebra
# And StaticArrays if your fields use them
using StaticArrays

@testset "fvc functions with OpenFOAM mesh" begin
    println("Attempting to load OpenFOAM mesh...")
    mesh_reader = MeshReader(:openfoam)
    mesh_path = "/home/cherif/dev/jewJulia/test/of/tut/airFoil2D"
    local mesh :: UnstructuredMesh{Float64,3} # Ensure mesh is in local scope of testset
    try
        mesh = read_mesh(mesh_reader, mesh_path)
        println("Mesh loaded successfully: $(length(mesh.cells)) cells, $(length(mesh.faces)) faces."); flush(stdout)
    catch e
        println("Error loading mesh: $e"); flush(stdout)
        # If mesh loading fails, we can't run the dependent tests.
        # We could either rethrow(e) or just mark tests as broken/skipped.
        # For now, let's allow tests to fail if mesh is not loaded.
        # A better approach might be to @test_skip them if mesh loading fails.
        @test false # Explicitly fail if mesh loading is critical and fails
        return # Exit this testset if mesh loading fails
    end

    @testset "Mesh Properties" begin
        @test length(mesh.nodes) > 0
        @test length(mesh.faces) > 0
        @test length(mesh.cells) > 0
        @test !isempty(mesh.boundaries)
        println("Basic mesh property tests passed."); flush(stdout)
    end

    # Create some sample fields on the loaded mesh
    # Scalar field: x-coordinate of cell centers
    scalar_data = [cell.center[1] for cell in mesh.cells]
    s_field = ScalarField(scalar_data, mesh, "phi_x_coord")
    println("ScalarField created."); flush(stdout)

    # Vector field: (x,y,0) of cell centers
    vector_data = [SVector{3,Float64}(cell.center[1], cell.center[2], 0.0) for cell in mesh.cells]
    v_field = VectorField(vector_data, mesh, "U_xy_coord")
    println("VectorField created."); flush(stdout)

    # Surface scalar field (e.g. for div_face_flux) - let's use face areas for now
    surface_scalar_data = [face.area for face in mesh.faces]
    sf_field = ScalarField(surface_scalar_data, mesh, "face_areas", "surface") # Assuming location "surface"
    println("Surface ScalarField created."); flush(stdout)


    @testset "fvc.grad Tests" begin
        grad_scheme = GaussGradient() # Assuming this is a valid scheme type
        grad_s_field = CFD.Numerics.fvc.grad(s_field, grad_scheme)
        @test grad_s_field isa VectorField
        @test length(grad_s_field.data) == length(mesh.cells)
        # Basic check: gradient of x-coordinates should be roughly (1,0,0)
        # This is a very rough check and depends on the scheme and mesh quality
        # For a more robust test, a simpler mesh and analytical solution would be better.
        # For now, just check type and size.
        println("fvc.grad test: output type and size OK."); flush(stdout)
    end

    @testset "fvc.div Tests" begin
        # Test divergence of a face flux field (scalar field on faces)
        # For this, we need a surfaceVectorField or a way to compute flux first.
        # Let's assume div takes a surfaceScalarField representing normal fluxes for now.
        # Or, if div operates on a cell-centered VectorField:
        div_scheme = GaussDivergence() # Assuming this is a valid scheme type
        div_v_field = CFD.Numerics.fvc.div(v_field, div_scheme)
        @test div_v_field isa ScalarField
        @test length(div_v_field.data) == length(mesh.cells)
        println("fvc.div test: output type and size OK."); flush(stdout)

        # Test divergence of a surface scalar field (representing face fluxes)
        div_sf_field = CFD.Numerics.fvc.div_face_flux(sf_field, GaussDivergence()) # Example
        @test div_sf_field isa ScalarField
        @test length(div_sf_field.data) == length(mesh.cells)
        println("fvc.div_face_flux test: output type and size OK."); flush(stdout)
    end

    @testset "fvc.laplacian Tests" begin
        laplacian_scheme = GaussLaplacian() # Assuming this is a valid scheme type
        laplacian_s_field = CFD.Numerics.fvc.laplacian(s_field, laplacian_scheme)
        @test laplacian_s_field isa ScalarField
        @test length(laplacian_s_field.data) == length(mesh.cells)
        println("fvc.laplacian test: output type and size OK."); flush(stdout)
    end

    # Add more @testset blocks for other fvc functions:
    # - fvc.convection_term
    # - fvc.interpolate
    # - fvc.interpolate_vector_to_faces

end # End of main testset

println("Numerics.fvc test file updated with OpenFOAM mesh loading."); flush(stdout)

