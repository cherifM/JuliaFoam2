# src/CFD.jl - Main module file
module CFD

# Re-export all submodules
export CFDCore, Numerics, Physics, Solvers, Utilities

# Include all submodules
include("Core/CFDCore.jl")
include("Numerics/Numerics.jl")
include("Physics/Physics.jl")
include("Utilities/Utilities.jl")
include("Solvers/Solvers.jl")

using .CFDCore
using .Numerics
using .Physics
using .Solvers
using .Utilities

end # module CFD
