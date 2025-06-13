# src/Utilities/Diagnostics/Diagnostics.jl
module Diagnostics

# Import parent modules
using ....CFDCore
using ....Numerics

# Include all diagnostic submodules
include("MeshDoctor.jl")
include("FVCDoctor.jl") 
include("FVMDoctor.jl")
include("CFDDoctor.jl")

# Import submodules
using .MeshDoctor
using .FVCDoctor
using .FVMDoctor
using .CFDDoctor

# Export main diagnostic functions
export cfd_doctor, full_cfd_diagnosis, quick_health_check
export doctor_report, save_doctor_report, compare_meshes
export benchmark_cfd_system, validate_cfd_setup

# Export mesh diagnostic functions
export mesh_doctor

# Export FVC diagnostic functions  
export fvc_doctor

# Export FVM diagnostic functions
export fvm_doctor

end # module Diagnostics