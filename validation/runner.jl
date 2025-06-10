"""
Validation Runner for CFD.jl

This script runs the different validation phases for the CFD.jl framework.
"""

using CFD
using CFD.CFDCore
using CFD.Numerics
using CFD.Physics
using CFD.Utilities
using StaticArrays
using LinearAlgebra

include("phase2_operators.jl")
include("phase3_laplacian.jl")
include("phase4_time_dependent.jl")
include("phase5_convection_diffusion.jl")
include("phase6_navier_stokes.jl")
include("phase7_parallel_solvers.jl")
include("phase8_turbulence_models.jl")
include("phase9_moving_mesh.jl")
include("phase10_advanced_numerics.jl")

# Phase 1: Basic Mesh and Field Operations
function test_mesh_construction()
    try
        # Test basic mesh creation
        mesh = CFD.Utilities.create_unit_cube_mesh(5, 5, 5)
        println("✓ Unit cube mesh created successfully")
        return Dict("status" => "PASS", "details" => "Basic mesh construction working")
    catch e
        println("✗ Mesh construction failed: $e")
        return Dict("status" => "FAIL", "details" => string(e))
    end
end

function test_field_operations()
    try
        # Test basic field operations
        mesh = CFD.Utilities.create_unit_cube_mesh(3, 3, 3)
        data = ones(Float64, length(mesh.cells))
        field = CFD.CFDCore.ScalarField(:test, mesh, data, Dict{String, CFD.CFDCore.AbstractBoundaryCondition}())
        println("✓ Field operations working")
        return Dict("status" => "PASS", "details" => "Basic field operations working")
    catch e
        println("✗ Field operations failed: $e")
        return Dict("status" => "FAIL", "details" => string(e))
    end
end

# Helper function missing in validation
function create_scalar_field(name::Symbol, mesh, data, bcs=Dict{String, AbstractBoundaryCondition}())
    return ScalarField(name, mesh, data, bcs)
end

"""
Run validation tests by phase number
"""
function run_validation_phase(phase_number::Int)
    if phase_number == 1
        println("\nRunning Phase 1: Basic Mesh and Field Operations")
        mesh_results = test_mesh_construction()
        field_results = test_field_operations()
        return Dict("mesh" => mesh_results, "fields" => field_results)
        
    elseif phase_number == 2
        println("\nRunning Phase 2: Gradient and Divergence Operators")
        gradient_results, gradient_errors = test_gradient_operator()
        divergence_results = test_divergence_operator()
        return Dict("gradient" => gradient_results, "divergence" => divergence_results)
        
    elseif phase_number == 3
        println("\nRunning Phase 3: Laplacian and Diffusion")
        laplacian_results = test_laplacian_operator()
        diffusion_results = test_steady_diffusion()
        return Dict("laplacian" => laplacian_results, "diffusion" => diffusion_results)
        
    elseif phase_number == 4
        println("\nRunning Phase 4: Time-Dependent Problems")
        unsteady_results, times, errors = test_unsteady_diffusion()
        return Dict("unsteady" => unsteady_results)
        
    elseif phase_number == 5
        println("\nRunning Phase 5: Convection-Diffusion")
        convdiff_results = test_convection_diffusion_1d()
        return Dict("convection_diffusion" => convdiff_results)
        
    elseif phase_number == 6
        println("\nRunning Phase 6: Navier-Stokes")
        
        # Run all three Navier-Stokes validation tests
        tg_results, times, u_errors, p_errors = test_taylor_green_vortex()
        cavity_results = test_cavity_flow()
        channel_results = test_channel_flow()
        
        # Combine all results
        combined_results = merge(tg_results, cavity_results, channel_results)
        return Dict("navier_stokes" => combined_results)
        
    elseif phase_number == 7
        println("\nRunning Phase 7: Parallel Solvers")
        parallel_results = test_parallel_solvers()
        gpu_results = test_gpu_solvers()
        return Dict("parallel" => parallel_results, "gpu" => gpu_results)
        
    elseif phase_number == 8
        println("\nRunning Phase 8: Turbulence Models")
        k_eps_results = test_k_epsilon_model()
        k_omega_results = test_k_omega_sst_model()
        wall_results = test_wall_functions()
        les_results = test_les_models()
        return Dict("k_epsilon" => k_eps_results, "k_omega_sst" => k_omega_results,
                   "wall_functions" => wall_results, "les" => les_results)
        
    elseif phase_number == 9
        println("\nRunning Phase 9: Moving Mesh and AMI")
        rigid_body_results = test_rigid_body_motion()
        ami_results = test_ami_interface()
        rotor_results = test_rotor_dynamics()
        deformation_results = test_mesh_deformation()
        return Dict("rigid_body" => rigid_body_results, "ami" => ami_results,
                   "rotor" => rotor_results, "deformation" => deformation_results)
        
    elseif phase_number == 10
        println("\nRunning Phase 10: Advanced Numerics")
        high_order_results = test_high_order_schemes()
        limiter_results = test_flux_limiters()
        weno_results = test_weno_schemes()
        spectral_results = test_spectral_methods()
        return Dict("high_order" => high_order_results, "limiters" => limiter_results,
                   "weno" => weno_results, "spectral" => spectral_results)
        
    else
        error("Invalid phase number. Must be between 1 and 10.")
    end
end

"""
Run all validation tests and report results
"""
function run_all_phases()
    results = Dict{Int, Dict}()
    
    # Run all phases
    for phase in 1:10
        try
            println("\n" * "="^80)
            println("RUNNING VALIDATION PHASE $phase")
            println("="^80)
            
            phase_results = run_validation_phase(phase)
            results[phase] = phase_results
            
        catch e
            println("\nERROR in Phase $phase: $e")
            results[phase] = Dict("error" => string(e))
        end
    end
    
    # Print summary
    println("\n" * "="^80)
    println("VALIDATION SUMMARY")
    println("="^80)
    
    total_tests = 0
    total_passed = 0
    
    for (phase, phase_results) in results
        if haskey(phase_results, "error")
            println("Phase $phase: ERROR - $(phase_results["error"])")
            continue
        end
        
        phase_tests = 0
        phase_passed = 0
        
        for (test_group, test_results) in phase_results
            group_tests = length(test_results)
            group_passed = count(x -> x == "PASS", values(test_results))
            
            phase_tests += group_tests
            phase_passed += group_passed
        end
        
        total_tests += phase_tests
        total_passed += phase_passed
        
        println("Phase $phase: $phase_passed/$phase_tests tests passed")
    end
    
    println("\nOverall: $total_passed/$total_tests tests passed ($(round(100*total_passed/total_tests, digits=1))%)")
    
    return results
end

# If run directly, execute all tests
if abspath(PROGRAM_FILE) == @__FILE__
    run_all_phases()
end
