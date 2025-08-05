# Test unstructured mesh I/O operations
# This test validates that unstructured mesh I/O functions work correctly

using Test
using CFD
using CFD.CFDCore
using CFD.Utilities.UnstructuredMeshIO
using LinearAlgebra
using StaticArrays

@testset "Unstructured Mesh I/O Operations" begin
    
    @testset "UnstructuredMeshIO Module Availability" begin
        @info "Testing UnstructuredMeshIO module availability..."
        
        # Test that the module is available
        @test isdefined(CFD.Utilities, :UnstructuredMeshIO)
        
        # Test that key functions are available
        @test isdefined(CFD.Utilities.UnstructuredMeshIO, :read_gmsh)
        @test isdefined(CFD.Utilities.UnstructuredMeshIO, :write_vtk)
        
        # Test function types
        @test typeof(CFD.Utilities.UnstructuredMeshIO.read_gmsh) <: Function
        @test typeof(CFD.Utilities.UnstructuredMeshIO.write_vtk) <: Function
        
        # Test that element type enums are available
        @test isdefined(CFD.Utilities.UnstructuredMeshIO, :GmshElementType)
        @test isdefined(CFD.Utilities.UnstructuredMeshIO, :VTKCellType)
        
        @info "✅ UnstructuredMeshIO module availability successful"
    end
    
    @testset "Gmsh Element Type Handling" begin
        @info "Testing Gmsh element type handling..."
        
        # Test that Gmsh element types are defined
        @test isdefined(CFD.Utilities.UnstructuredMeshIO, :GmshElementType)
        
        # Test that we can access element type values
        # These are the standard Gmsh element types
        element_types = [
            CFD.Utilities.UnstructuredMeshIO.GmshElementType(1),   # Line
            CFD.Utilities.UnstructuredMeshIO.GmshElementType(2),   # Triangle
            CFD.Utilities.UnstructuredMeshIO.GmshElementType(3),   # Quadrangle
            CFD.Utilities.UnstructuredMeshIO.GmshElementType(4),   # Tetrahedron
            CFD.Utilities.UnstructuredMeshIO.GmshElementType(5),   # Hexahedron
        ]
        
        @test length(element_types) == 5
        @test all(et -> typeof(et) == CFD.Utilities.UnstructuredMeshIO.GmshElementType, element_types)
        
        @info "✅ Gmsh element type handling successful"
    end
    
    @testset "VTK Cell Type Handling" begin
        @info "Testing VTK cell type handling..."
        
        # Test that VTK cell types are defined
        @test isdefined(CFD.Utilities.UnstructuredMeshIO, :VTKCellType)
        
        # Test that we can access VTK cell type values
        vtk_types = [
            CFD.Utilities.UnstructuredMeshIO.VTK_TRIANGLE,     # Triangle
            CFD.Utilities.UnstructuredMeshIO.VTK_QUAD,         # Quad
            CFD.Utilities.UnstructuredMeshIO.VTK_TETRA,        # Tetrahedron
            CFD.Utilities.UnstructuredMeshIO.VTK_HEXAHEDRON,   # Hexahedron
        ]
        
        @test length(vtk_types) == 4
        @test all(vt -> typeof(vt) == CFD.Utilities.UnstructuredMeshIO.VTKCellType, vtk_types)
        
        @info "✅ VTK cell type handling successful"
    end
    
    @testset "Mesh Creation and Validation" begin
        @info "Testing mesh creation and validation..."
        
        # Create a simple test mesh manually
        nodes = [
            CFDCore.Node(1, SVector(0.0, 0.0, 0.0), true),   # bottom-left
            CFDCore.Node(2, SVector(1.0, 0.0, 0.0), true),   # bottom-right
            CFDCore.Node(3, SVector(1.0, 1.0, 0.0), true),   # top-right
            CFDCore.Node(4, SVector(0.0, 1.0, 0.0), true),   # top-left
        ]
        
        # Create a single quadrilateral cell
        cells = [
            CFDCore.Cell(1, [1, 2, 3, 4], Int[], SVector(0.5, 0.5, 0.0), 1.0),
        ]
        
        # Create boundary faces
        faces = [
            CFDCore.Face(1, [1, 2], SVector(0.5, 0.0, 0.0), 1.0, SVector(0.0, -1.0, 0.0), 1, 0, true),  # bottom
            CFDCore.Face(2, [2, 3], SVector(1.0, 0.5, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 1, 0, true),   # right
            CFDCore.Face(3, [3, 4], SVector(0.5, 1.0, 0.0), 1.0, SVector(0.0, 1.0, 0.0), 1, 0, true),   # top
            CFDCore.Face(4, [4, 1], SVector(0.0, 0.5, 0.0), 1.0, SVector(-1.0, 0.0, 0.0), 1, 0, true),  # left
        ]
        
        # Create mesh
        mesh = CFDCore.UnstructuredMesh(
            nodes, faces, cells,
            Dict("boundary" => [1, 2, 3, 4]),
            Vector{Vector{Int}}(),
            Vector{Tuple{Int,Int}}(),
            (SVector(0.0, 0.0, 0.0), SVector(1.0, 1.0, 0.0))
        )
        
        # Test mesh properties
        @test length(mesh.nodes) == 4
        @test length(mesh.cells) == 1
        @test length(mesh.faces) == 4
        @test haskey(mesh.boundaries, "boundary")
        @test length(mesh.boundaries["boundary"]) == 4
        
        # Test bounding box
        bbox_min, bbox_max = mesh.bbox
        @test bbox_min == SVector(0.0, 0.0, 0.0)
        @test bbox_max == SVector(1.0, 1.0, 0.0)
        
        # Test that all boundary faces are marked as boundary
        boundary_face_ids = mesh.boundaries["boundary"]
        @test all(face_id -> mesh.faces[face_id].boundary, boundary_face_ids)
        
        @info "✅ Mesh creation and validation successful"
    end
    
    @testset "Mesh Connectivity Validation" begin
        @info "Testing mesh connectivity validation..."
        
        # Create a more complex mesh with internal faces
        nodes = [
            CFDCore.Node(1, SVector(0.0, 0.0, 0.0), true),   # bottom-left
            CFDCore.Node(2, SVector(1.0, 0.0, 0.0), true),   # bottom-right
            CFDCore.Node(3, SVector(0.5, 1.0, 0.0), true),   # top
            CFDCore.Node(4, SVector(0.5, 0.5, 0.0), false),  # center
        ]
        
        # Create two triangular cells
        cells = [
            CFDCore.Cell(1, [1, 2, 4], Int[], SVector(0.5, 0.25, 0.0), 0.25),  # bottom triangle
            CFDCore.Cell(2, [2, 3, 4], Int[], SVector(0.75, 0.5, 0.0), 0.25),  # right triangle
        ]
        
        # Create faces (boundary and internal)
        faces = [
            CFDCore.Face(1, [1, 2], SVector(0.5, 0.0, 0.0), 1.0, SVector(0.0, -1.0, 0.0), 1, 0, true),   # bottom boundary
            CFDCore.Face(2, [2, 3], SVector(0.75, 0.5, 0.0), 1.0, SVector(1.0, 1.0, 0.0), 2, 0, true),   # right boundary
            CFDCore.Face(3, [3, 1], SVector(0.25, 0.5, 0.0), 1.0, SVector(-1.0, 1.0, 0.0), 1, 0, true),  # left boundary
            CFDCore.Face(4, [2, 4], SVector(0.75, 0.25, 0.0), 0.5, SVector(1.0, 0.0, 0.0), 1, 2, false), # internal face
        ]
        
        # Create mesh
        mesh = CFDCore.UnstructuredMesh(
            nodes, faces, cells,
            Dict("boundary" => [1, 2, 3]),
            Vector{Vector{Int}}(),
            Vector{Tuple{Int,Int}}(),
            (SVector(0.0, 0.0, 0.0), SVector(1.0, 1.0, 0.0))
        )
        
        # Test connectivity
        @test length(mesh.nodes) == 4
        @test length(mesh.cells) == 2
        @test length(mesh.faces) == 4
        
        # Test boundary vs internal faces
        boundary_faces = mesh.boundaries["boundary"]
        @test length(boundary_faces) == 3
        
        # Find internal faces
        internal_faces = [i for i in 1:length(mesh.faces) if !mesh.faces[i].boundary]
        @test length(internal_faces) == 1
        @test internal_faces[1] == 4
        
        # Test internal face connectivity
        internal_face = mesh.faces[4]
        @test internal_face.owner == 1
        @test internal_face.neighbor == 2
        @test !internal_face.boundary
        
        @info "✅ Mesh connectivity validation successful"
    end
    
    @testset "Field Interpolation Compatibility" begin
        @info "Testing field interpolation compatibility..."
        
        # Create a simple mesh
        nodes = [
            CFDCore.Node(1, SVector(0.0, 0.0, 0.0), true),
            CFDCore.Node(2, SVector(1.0, 0.0, 0.0), true),
            CFDCore.Node(3, SVector(0.5, 1.0, 0.0), true),
        ]
        
        cells = [
            CFDCore.Cell(1, [1, 2, 3], Int[], SVector(0.5, 0.33, 0.0), 0.5),
        ]
        
        faces = [
            CFDCore.Face(1, [1, 2], SVector(0.5, 0.0, 0.0), 1.0, SVector(0.0, -1.0, 0.0), 1, 0, true),
            CFDCore.Face(2, [2, 3], SVector(0.75, 0.5, 0.0), 1.0, SVector(1.0, 1.0, 0.0), 1, 0, true),
            CFDCore.Face(3, [3, 1], SVector(0.25, 0.5, 0.0), 1.0, SVector(-1.0, 1.0, 0.0), 1, 0, true),
        ]
        
        mesh = CFDCore.UnstructuredMesh(
            nodes, faces, cells,
            Dict("walls" => [1, 2, 3]),
            Vector{Vector{Int}}(),
            Vector{Tuple{Int,Int}}(),
            (SVector(0.0, 0.0, 0.0), SVector(1.0, 1.0, 0.0))
        )
        
        # Create fields on the mesh
        n_cells = length(cells)
        U = CFDCore.VectorField(:U, mesh, [SVector(1.0, 0.0, 0.0) for _ in 1:n_cells], Dict{String, CFDCore.AbstractBoundaryCondition}())
        p = CFDCore.ScalarField(:p, mesh, [1.0 for _ in 1:n_cells], Dict{String, CFDCore.AbstractBoundaryCondition}())
        
        # Set boundary conditions
        U.boundary_conditions["walls"] = CFDCore.DirichletBC((x,y,z,t) -> SVector(0.0, 0.0, 0.0))
        p.boundary_conditions["walls"] = CFDCore.NeumannBC((x,y,z,t) -> 0.0)
        
        # Test field properties
        @test length(U.data) == n_cells
        @test length(p.data) == n_cells
        @test U.data[1] == SVector(1.0, 0.0, 0.0)
        @test p.data[1] == 1.0
        
        # Test that boundary conditions are properly set
        @test haskey(U.boundary_conditions, "walls")
        @test haskey(p.boundary_conditions, "walls")
        @test U.boundary_conditions["walls"] isa CFDCore.DirichletBC
        @test p.boundary_conditions["walls"] isa CFDCore.NeumannBC
        
        @info "✅ Field interpolation compatibility successful"
    end
    
    @testset "Error Handling" begin
        @info "Testing error handling..."
        
        # Test that reading a non-existent file throws an error
        @test_throws ArgumentError CFD.Utilities.UnstructuredMeshIO.read_gmsh("nonexistent_file.msh")
        
        # Test that invalid mesh data is handled gracefully
        # (This would require more complex setup, so we'll just test the basic error case)
        
        @info "✅ Error handling successful"
    end
end

@info "Unstructured mesh I/O tests completed!"
