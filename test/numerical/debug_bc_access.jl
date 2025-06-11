# Debug boundary condition access

push!(LOAD_PATH, joinpath(@__DIR__, "..", "..", "src"))
using CFD
using CFD.CFDCore: ScalarField, DirichletBC, NeumannBC
import CFD.Numerics.fvm

println("🔍 Debug Boundary Condition Access")
println("=" ^ 50)

# Test how BC values are accessed
bc_dirichlet = DirichletBC((x,y,z,t) -> 2.5)
bc_neumann = NeumannBC((x,y,z,t) -> 1.0)

println("Dirichlet BC created: ", typeof(bc_dirichlet))
println("Neumann BC created: ", typeof(bc_neumann))

# Try accessing values
test_coords = (0.5, 0.0, 0.0, 0.0)

try 
    val_d = bc_dirichlet.value(test_coords...)
    println("Dirichlet value access: SUCCESS, value = $val_d")
catch e
    println("Dirichlet value access: ERROR - $e")
    
    # Try alternative access
    if bc_dirichlet.value isa Function
        try
            val_d = bc_dirichlet.value(test_coords[1], test_coords[2], test_coords[3], test_coords[4])
            println("Dirichlet alternative access: SUCCESS, value = $val_d")
        catch e2
            println("Dirichlet alternative access: ERROR - $e2")
        end
    else
        println("Dirichlet value is not a function: ", bc_dirichlet.value)
    end
end

try
    grad_n = bc_neumann.gradient(test_coords...)
    println("Neumann gradient access: SUCCESS, gradient = $grad_n")
catch e
    println("Neumann gradient access: ERROR - $e")
    
    # Try alternative access
    if bc_neumann.gradient isa Function
        try
            grad_n = bc_neumann.gradient(test_coords[1], test_coords[2], test_coords[3], test_coords[4])
            println("Neumann alternative access: SUCCESS, gradient = $grad_n")
        catch e2
            println("Neumann alternative access: ERROR - $e2")
        end
    else
        println("Neumann gradient is not a function: ", bc_neumann.gradient)
    end
end