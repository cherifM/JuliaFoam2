# Case configuration for drone rotor simulation
# Equivalent to OpenFOAM's system/controlDict

case_config = Dict(
    # Time control
    "startTime" => 0.0,
    "endTime" => 0.01,
    "deltaT" => 1e-5,
    "writeControl" => "timeStep",
    "writeInterval" => 100,
    
    # Solver settings
    "application" => "pimpleFoam",
    "solver" => "CFD.RotorDynamics.pimpleFoam",
    
    # Mesh settings
    "baseResolution" => 20,
    
    # Physics
    "rotorRPM" => 6000,
    "cruiseSpeed" => 15.0,
    "nu" => 1.5e-5,     # Kinematic viscosity
    "rho" => 1.225,     # Air density
    
    # PIMPLE controls
    "nOuterCorrectors" => 3,
    "nCorrectors" => 2,
    "nNonOrthogonalCorrectors" => 1,
    
    # Convergence
    "residualControl" => Dict(
        "U" => 1e-6,
        "p" => 1e-6
    )
)
