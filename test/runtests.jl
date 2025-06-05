using Test
using CFD # Your main project module

@testset "CFD.jl All Tests" begin
    @testset "Numerics.fvc Tests" begin
        println("RUNTESTS: Running Numerics.fvc tests..."); flush(stdout)
        println("RUNTESTS: About to include numerics_fvc_tests.jl..."); flush(stdout)
        try
            include("numerics_fvc_tests.jl")
            println("RUNTESTS: Successfully included numerics_fvc_tests.jl."); flush(stdout)
        catch e
            println("RUNTESTS: ERROR during include of numerics_fvc_tests.jl: ", sprint(showerror, e)); flush(stdout)
            println("RUNTESTS: Stacktrace: "); flush(stdout)
            for (exc, bt) in Base.catch_stack()
                showerror(stdout, exc, bt)
                println(stdout) # Add a newline after each stack frame
            end
            flush(stdout)
            rethrow() # Important to still fail the testset if include fails
        end
    end
    # You can add more @testset blocks here for other modules/submodules
    # e.g., @testset "Core Tests" begin include("core_tests.jl") end
end

println("RUNTESTS: All tests in runtests.jl finished."); flush(stdout)
