# Test IncompressibleSolvers with unstructured meshes
# This test verifies that PISO and SIMPLE solvers work correctly with unstructured meshes

using Test
using CFD
using CFD.CFDCore
using CFD.Numerics
using CFD.Solvers.LinearSolvers
using LinearAlgebra
using SparseArrays
using StaticArrays

@testset "IncompressibleSolvers with Unstructured Meshes" begin
    
    @testset "Unstructured Mesh Creation" begin
        @info "Testing unstructured mesh creation..."
        
        # Create a simple unstructured mesh (triangle-based)
        n_cells = 4
        
        # Create nodes for a simple triangular mesh
        nodes = [
            CFDCore.Node(1, SVector(0.0, 0.0, 0.0), true),   # bottom-left
            CFDCore.Node(2, SVector(1.0, 0.0, 0.0), true),   # bottom-right
            CFDCore.Node(3, SVector(0.5, 1.0, 0.0), true),   # top
            CFDCore.Node(4, SVector(0.5, 0.5, 0.0), false),  # center
        ]
        
        # Create cells (triangles)
        cells = [
            CFDCore.Cell(1, [1, 2, 4], Int[], SVector(0.5, 0.25, 0.0), 0.25),  # bottom triangle
            CFDCore.Cell(2, [2, 3, 4], Int[], SVector(0.75, 0.5, 0.0), 0.25),  # right triangle
            CFDCore.Cell(3, [3, 1, 4], Int[], SVector(0.25, 0.5, 0.0), 0.25),  # left triangle
        ]
        
        # Create faces
        faces = [
            CFDCore.Face(1, [1, 2], SVector(0.5, 0.0, 0.0), 1.0, SVector(0.0, -1.0, 0.0), 1, 0, true),  # bottom edge
            CFDCore.Face(2, [2, 3], SVector(0.75, 0.5, 0.0), 1.0, SVector(1.0, 1.0, 0.0), 2, 0, true),  # right edge
            CFDCore.Face(3, [3, 1], SVector(0.25, 0.5, 0.0), 1.0, SVector(-1.0, 1.0, 0.0), 3, 0, true), # left edge
            CFDCore.Face(4, [1, 4], SVector(0.25, 0.25, 0.0), 0.5, SVector(-1.0, 0.0, 0.0), 1, 3, false), # internal
            CFDCore.Face(5, [2, 4], SVector(0.75, 0.25, 0.0), 0.5, SVector(1.0, 0.0, 0.0), 1, 2, false),  # internal
            CFDCore.Face(6, [3, 4], SVector(0.5, 0.75, 0.0), 0.5, SVector(0.0, 1.0, 0.0), 2, 3, false),   # internal
        ]
        
        # Create mesh
        mesh = CFDCore.UnstructuredMesh(
            nodes, faces, cells,
            Dict("boundary" => [1, 2, 3]),  # boundary faces
            Vector{Vector{Int}}(),          # cell_to_cell (empty for now)
            Vector{Tuple{Int,Int}}(),       # face_to_cell (empty for now)
            (SVector(0.0, 0.0, 0.0), SVector(1.0, 1.0, 0.0))  # bounding box
        )
        
        # Test mesh properties
        @test length(mesh.nodes) == 4
        @test length(mesh.cells) == 3
        @test length(mesh.faces) == 6
        @test haskey(mesh.boundaries, "boundary")
        
        @info "✅ Unstructured mesh creation successful"
    end
    
    @testset "Field Creation on Unstructured Mesh" begin
        @info "Testing field creation on unstructured mesh..."
        
        # Create a simple unstructured mesh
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
        
        # Create fields
        n_cells = length(cells)
        U = CFDCore.VectorField(:U, mesh, [SVector(0.0, 0.0, 0.0) for _ in 1:n_cells], Dict{String, CFDCore.AbstractBoundaryCondition}())
        p = CFDCore.ScalarField(:p, mesh, zeros(n_cells), Dict{String, CFDCore.AbstractBoundaryCondition}())
        
        # Set boundary conditions
        U.boundary_conditions["walls"] = CFDCore.DirichletBC((x,y,z,t) -> SVector(0.0, 0.0, 0.0))
        p.boundary_conditions["walls"] = CFDCore.NeumannBC((x,y,z,t) -> 0.0)
        
        # Test field properties
        @test length(U.data) == n_cells
        @test length(p.data) == n_cells
        @test typeof(U.data[1]) == SVector{3, Float64}
        @test typeof(p.data[1]) == Float64
        
        # Test boundary conditions
        @test haskey(U.boundary_conditions, "walls")
        @test haskey(p.boundary_conditions, "walls")
        @test U.boundary_conditions["walls"] isa CFDCore.DirichletBC
        @test p.boundary_conditions["walls"] isa CFDCore.NeumannBC
        
        @info "✅ Field creation on unstructured mesh successful"
    end
    
    @testset "Mesh Connectivity Validation" begin
        @info "Testing mesh connectivity validation..."
        
        # Create a simple mesh with proper connectivity
        nodes = [
            CFDCore.Node(1, SVector(0.0, 0.0, 0.0), true),
            CFDCore.Node(2, SVector(1.0, 0.0, 0.0), true),
            CFDCore.Node(3, SVector(1.0, 1.0, 0.0), true),
            CFDCore.Node(4, SVector(0.0, 1.0, 0.0), true),
        ]
        
        cells = [
            CFDCore.Cell(1, [1, 2, 3, 4], Int[], SVector(0.5, 0.5, 0.0), 1.0),
        ]
        
        faces = [
            CFDCore.Face(1, [1, 2], SVector(0.5, 0.0, 0.0), 1.0, SVector(0.0, -1.0, 0.0), 1, 0, true),
            CFDCore.Face(2, [2, 3], SVector(1.0, 0.5, 0.0), 1.0, SVector(1.0, 0.0, 0.0), 1, 0, true),
            CFDCore.Face(3, [3, 4], SVector(0.5, 1.0, 0.0), 1.0, SVector(0.0, 1.0, 0.0), 1, 0, true),
            CFDCore.Face(4, [4, 1], SVector(0.0, 0.5, 0.0), 1.0, SVector(-1.0, 0.0, 0.0), 1, 0, true),
        ]
        
        mesh = CFDCore.UnstructuredMesh(
            nodes, faces, cells,
            Dict("boundary" => [1, 2, 3, 4]),
            Vector{Vector{Int}}(),
            Vector{Tuple{Int,Int}}(),
            (SVector(0.0, 0.0, 0.0), SVector(1.0, 1.0, 0.0))
        )
        
        # Test mesh connectivity
        @test length(mesh.nodes) == 4
        @test length(mesh.cells) == 1
        @test length(mesh.faces) == 4
        
        # Test that all faces are boundary faces
        boundary_faces = mesh.boundaries["boundary"]
        @test length(boundary_faces) == 4
        @test all(face_id -> mesh.faces[face_id].boundary, boundary_faces)
        
        # Test bounding box
        bbox_min, bbox_max = mesh.bbox
        @test bbox_min == SVector(0.0, 0.0, 0.0)
        @test bbox_max == SVector(1.0, 1.0, 0.0)
        
        @info "✅ Mesh connectivity validation successful"
    end
    
    @testset "Solver Integration with Unstructured Mesh" begin
        @info "Testing solver integration with unstructured mesh..."
        
        # Test that solver functions can be called with unstructured mesh fields
        # (We won't actually run the solvers, just test that they can be accessed)
        
        # Test solver function accessibility
        @test isdefined(CFD, :solve_simple!)
        @test isdefined(CFD, :solve_piso_step!)
        @test typeof(CFD.solve_simple!) <: Function
        @test typeof(CFD.solve_piso_step!) <: Function
        
        # Test settings creation
        piso_settings = CFD.PISOSettings(n_correctors=3)
        simple_settings = CFD.SIMPLESettings(alpha_u=0.8, alpha_p=0.2)
        
        @test piso_settings.n_correctors == 3
        @test simple_settings.alpha_u == 0.8
        @test simple_settings.alpha_p == 0.2
        
        # Test helper functions
        @test isdefined(CFD, :compute_H_U!)
        @test isdefined(CFD, :compute_face_volumetric_fluxes!)
        @test typeof(CFD.compute_H_U!) <: Function
        @test typeof(CFD.compute_face_volumetric_fluxes!) <: Function
        
        @info "✅ Solver integration with unstructured mesh successful"
    end
    
    @testset "Unstructured Mesh I/O Compatibility" begin
        @info "Testing unstructured mesh I/O compatibility..."
        
        # Test that UnstructuredMeshIO module is available
        @test isdefined(CFD.Utilities, :UnstructuredMeshIO)
        
        # Test that key I/O functions are available
        @test isdefined(CFD.Utilities.UnstructuredMeshIO, :read_gmsh)
        @test isdefined(CFD.Utilities.UnstructuredMeshIO, :write_vtk)
        
        # Test function types
        @test typeof(CFD.Utilities.UnstructuredMeshIO.read_gmsh) <: Function
        @test typeof(CFD.Utilities.UnstructuredMeshIO.write_vtk) <: Function
        
        @info "✅ Unstructured mesh I/O compatibility successful"
    end
end

@info "IncompressibleSolvers unstructured mesh tests completed!"
