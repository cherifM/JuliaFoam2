"""
Comprehensive Integration Tests for SolverRegistry

Tests the solver registration, discovery, execution, and integration
with other CFD.jl components.
"""

using Test
using CFD
using CFD.CFDCore
using CFD.Solvers
using CFD.Solvers.SolverRegistry
using CFD.Solvers.DSL

# Test utilities
include("../framework/TestFramework.jl")
include("../framework/TestUtilities.jl")
include("../framework/MockObjects.jl")

@testset "Comprehensive SolverRegistry Integration Tests" begin
    
    @testset "SolverRegistry Module Loading and Structure" begin
        @test isdefined(CFD.Solvers, :SolverRegistry)
        @test SolverRegistry isa Module
        
        # Core types
        @test isdefined(SolverRegistry, :SolverMetadata)
        @test isdefined(SolverRegistry, :SolverDefinition)
        @test isdefined(SolverRegistry, :GeneratedCase)
        
        # Core functions
        @test isdefined(SolverRegistry, :register_builtin_solvers)
        @test isdefined(SolverRegistry, :discover_solvers)
        @test isdefined(SolverRegistry, :solve)
        @test isdefined(SolverRegistry, :list_solvers)
        @test isdefined(SolverRegistry, :solver_info)
        @test isdefined(SolverRegistry, :suggest_solver)
    end
    
    @testset "Built-in Solver Registration" begin
        # Clear registry and re-register
        empty!(SolverRegistry.REGISTERED_SOLVERS)
        SolverRegistry.register_builtin_solvers()
        
        # Check all 13 built-in solvers are registered
        expected_solvers = [
            "PISO", "SIMPLE", "PIMPLE", 
            "icoFoam", "simpleFoam", "pisoFoam", "pimpleFoam",
            "interFoam", "interPhaseChangeFoam",
            "rhoPimpleFoam", "sonicFoam",
            "heatTransferFoam", "buoyantBoussinesqPimpleFoam"
        ]
        
        for solver in expected_solvers
            @test haskey(SolverRegistry.REGISTERED_SOLVERS, solver)
            @test SolverRegistry.REGISTERED_SOLVERS[solver] isa SolverRegistry.SolverDefinition
        end
        
        @test length(SolverRegistry.REGISTERED_SOLVERS) >= 13
    end
    
    @testset "SolverDefinition Structure Validation" begin
        # Test a specific solver definition
        piso_def = SolverRegistry.REGISTERED_SOLVERS["PISO"]
        
        @test piso_def.metadata isa SolverRegistry.SolverMetadata
        @test piso_def.metadata.name == "PISO"
        @test piso_def.metadata.type == "Pressure-based"
        @test piso_def.metadata.physics == "Incompressible"
        
        @test piso_def.physics isa NamedTuple
        @test haskey(piso_def.physics, :type)
        @test haskey(piso_def.physics, :turbulence)
        
        @test piso_def.equations isa NamedTuple
        @test haskey(piso_def.equations, :momentum)
        @test haskey(piso_def.equations, :pressure_correction)
        
        @test piso_def.fields isa Vector
        @test length(piso_def.fields) > 0
        
        @test piso_def.algorithm isa Function
    end
    
    @testset "Solver Discovery Mechanism" begin
        # Test solver discovery from standard paths
        original_count = length(SolverRegistry.REGISTERED_SOLVERS)
        
        # Create a temporary solver file
        temp_dir = mktempdir()
        solver_file = joinpath(temp_dir, "test_solver.jl")
        
        open(solver_file, "w") do f
            write(f, """
            @register_solver "TestDiscoverySolver" begin
                type = "Test"
                physics = "Test"
                stability = "Test"
                description = "Test solver for discovery"
                
                physics = (type = :test,)
                equations = (test = "∂u/∂t = 0",)
                fields = [:u]
                
                algorithm = function(case, config)
                    println("Test solver running")
                end
            end
            """)
        end
        
        # Add temp dir to discovery paths
        push!(SolverRegistry.SOLVER_PATHS, temp_dir)
        
        # Discover solvers
        SolverRegistry.discover_solvers()
        
        # Check if test solver was discovered
        @test haskey(SolverRegistry.REGISTERED_SOLVERS, "TestDiscoverySolver")
        @test SolverRegistry.REGISTERED_SOLVERS["TestDiscoverySolver"].metadata.description == "Test solver for discovery"
        
        # Cleanup
        rm(temp_dir, recursive=true)
        pop!(SolverRegistry.SOLVER_PATHS)
        delete!(SolverRegistry.REGISTERED_SOLVERS, "TestDiscoverySolver")
    end
    
    @testset "Solver Registration Macro" begin
        # Test the @register_solver macro
        initial_count = length(SolverRegistry.REGISTERED_SOLVERS)
        
        @register_solver "TestMacroSolver" begin
            type = "Pressure-based"
            physics = "Incompressible"
            stability = "Stable"
            description = "Test solver via macro"
            
            physics = (
                type = :incompressible,
                turbulence = false,
                heat_transfer = false
            )
            
            equations = (
                momentum = "∂u/∂t + ∇⋅(uu) = -∇p + ν∇²u",
                continuity = "∇⋅u = 0"
            )
            
            fields = [:U, :p]
            
            algorithm = function(case, config)
                return Dict(:converged => true, :iterations => 1)
            end
        end
        
        @test haskey(SolverRegistry.REGISTERED_SOLVERS, "TestMacroSolver")
        @test length(SolverRegistry.REGISTERED_SOLVERS) == initial_count + 1
        
        solver = SolverRegistry.REGISTERED_SOLVERS["TestMacroSolver"]
        @test solver.metadata.description == "Test solver via macro"
        @test solver.fields == [:U, :p]
        
        # Cleanup
        delete!(SolverRegistry.REGISTERED_SOLVERS, "TestMacroSolver")
    end
    
    @testset "Field Generation Functions" begin
        # Test field generation for different physics types
        mesh = create_test_mesh_2d()
        
        # Test incompressible fields
        @testset "Incompressible Field Generation" begin
            physics = (type = :incompressible, turbulence = false)
            fields = [:U, :p]
            generated = SolverRegistry.generate_fields(mesh, physics, fields)
            
            @test haskey(generated, :U)
            @test haskey(generated, :p)
            @test generated[:U] isa VectorField
            @test generated[:p] isa ScalarField
            @test size(generated[:U].values) == (3, length(mesh.cells))
            @test size(generated[:p].values) == (length(mesh.cells),)
        end
        
        # Test compressible fields
        @testset "Compressible Field Generation" begin
            physics = (type = :compressible, turbulence = false)
            fields = [:U, :p, :T, :rho]
            generated = SolverRegistry.generate_fields(mesh, physics, fields)
            
            @test haskey(generated, :U)
            @test haskey(generated, :p)
            @test haskey(generated, :T)
            @test haskey(generated, :rho)
            @test all(f -> f isa Field, values(generated))
        end
        
        # Test multiphase fields
        @testset "Multiphase Field Generation" begin
            physics = (type = :multiphase, phases = 2)
            fields = [:U, :p, :alpha1]
            generated = SolverRegistry.generate_fields(mesh, physics, fields)
            
            @test haskey(generated, :alpha1)
            @test generated[:alpha1] isa ScalarField
            @test all(0 .<= generated[:alpha1].values .<= 1)
        end
    end
    
    @testset "Case Generation and Validation" begin
        mesh = create_test_mesh_2d()
        
        # Test case generation
        case = SolverRegistry.GeneratedCase(
            mesh = mesh,
            fields = Dict(
                :U => VectorField("U", mesh, 3),
                :p => ScalarField("p", mesh)
            ),
            properties = Dict(
                :nu => 1e-5,
                :rho => 1000.0
            ),
            schemes = Dict(),
            boundary_conditions = Dict()
        )
        
        @test case.mesh === mesh
        @test haskey(case.fields, :U)
        @test haskey(case.fields, :p)
        @test case.properties[:nu] == 1e-5
        @test case.properties[:rho] == 1000.0
    end
    
    @testset "Solver Listing and Information" begin
        # Test list_solvers function
        solvers = SolverRegistry.list_solvers()
        @test solvers isa Vector
        @test length(solvers) >= 13
        @test all(s -> s isa NamedTuple, solvers)
        @test all(s -> haskey(s, :name), solvers)
        @test all(s -> haskey(s, :physics), solvers)
        
        # Test solver_info function
        info = SolverRegistry.solver_info("PISO")
        @test info isa Dict
        @test haskey(info, :metadata)
        @test haskey(info, :physics)
        @test haskey(info, :equations)
        @test haskey(info, :fields)
        
        # Test invalid solver
        @test_throws KeyError SolverRegistry.solver_info("NonExistentSolver")
    end
    
    @testset "Solver Suggestion System" begin
        # Test physics-based suggestions
        suggestions = SolverRegistry.suggest_solver(
            physics = "incompressible",
            accuracy = "high"
        )
        @test suggestions isa Vector
        @test length(suggestions) > 0
        @test all(s -> s.physics == "Incompressible", suggestions)
        
        # Test problem-based suggestions
        suggestions = SolverRegistry.suggest_solver(
            problem = "steady flow",
            physics = "incompressible"
        )
        @test any(s -> s.name == "simpleFoam", suggestions)
        
        # Test with no matches
        suggestions = SolverRegistry.suggest_solver(
            physics = "quantum"
        )
        @test length(suggestions) == 0
    end
    
    @testset "Solver Execution Integration" begin
        # Create a simple test solver
        @register_solver "TestExecutionSolver" begin
            type = "Test"
            physics = "Test"
            stability = "Stable"
            description = "Test execution"
            
            physics = (type = :test,)
            equations = (test = "∂u/∂t = 0",)
            fields = [:u]
            
            algorithm = function(case, config)
                # Simple test algorithm
                iterations = get(config, :max_iter, 10)
                return Dict(
                    :converged => true,
                    :iterations => iterations,
                    :residuals => [1e-6]
                )
            end
        end
        
        # Test solver execution with minimal case
        mesh = create_test_mesh_1d()
        result = SolverRegistry.solve(
            "TestExecutionSolver",
            mesh = mesh,
            config = Dict(:max_iter => 5)
        )
        
        @test result isa Dict
        @test result[:converged] == true
        @test result[:iterations] == 5
        @test result[:residuals] == [1e-6]
        
        # Cleanup
        delete!(SolverRegistry.REGISTERED_SOLVERS, "TestExecutionSolver")
    end
    
    @testset "Error Handling and Edge Cases" begin
        # Test solving with non-existent solver
        @test_throws KeyError SolverRegistry.solve("NonExistentSolver")
        
        # Test invalid solver registration
        @test_throws Exception @register_solver "InvalidSolver" begin
            # Missing required fields
        end
        
        # Test empty fields generation
        mesh = create_test_mesh_1d()
        physics = (type = :incompressible,)
        fields = Symbol[]
        generated = SolverRegistry.generate_fields(mesh, physics, fields)
        @test isempty(generated)
    end
    
    @testset "Performance and Memory" begin
        # Test solver registration performance
        @timed_test "Solver registration" 0.01 begin
            @register_solver "PerfTestSolver" begin
                type = "Test"
                physics = "Test"
                stability = "Test"
                description = "Performance test"
                physics = (type = :test,)
                equations = (test = "test",)
                fields = [:u]
                algorithm = (case, config) -> Dict()
            end
        end
        
        # Test listing performance with many solvers
        @timed_test "Listing 13+ solvers" 0.001 begin
            SolverRegistry.list_solvers()
        end
        
        # Cleanup
        delete!(SolverRegistry.REGISTERED_SOLVERS, "PerfTestSolver")
    end
end