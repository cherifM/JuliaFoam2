using Test
using CFD # Your main project module

@testset "CFD.jl All Tests" begin
    @testset "Numerics.fvc Tests" begin
        println("Running Numerics.fvc tests..."); flush(stdout)
        include("numerics_fvc_tests.jl")
    end
    # You can add more @testset blocks here for other modules/submodules
    # e.g., @testset "Core Tests" begin include("core_tests.jl") end
end

println("All tests in runtests.jl finished."); flush(stdout)
