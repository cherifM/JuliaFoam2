# Boundary conditions for drone rotor case
# Equivalent to OpenFOAM's 0/U, 0/p files

boundary_conditions = Dict(
    "U" => Dict(
        "inlet" => Dict("type" => "fixedValue", "value" => [15.0, 0, 0]),
        "outlet" => Dict("type" => "zeroGradient"),
        "droneBody" => Dict("type" => "noSlip"),
        "rotor1_blades" => Dict("type" => "movingWallVelocity"),
        "rotor2_blades" => Dict("type" => "movingWallVelocity"),
        "rotor3_blades" => Dict("type" => "movingWallVelocity"),
        "rotor4_blades" => Dict("type" => "movingWallVelocity"),
        "rotor1_master" => Dict("type" => "cyclicAMI"),
        "rotor1_slave" => Dict("type" => "cyclicAMI"),
        "rotor2_master" => Dict("type" => "cyclicAMI"),
        "rotor2_slave" => Dict("type" => "cyclicAMI"),
        "rotor3_master" => Dict("type" => "cyclicAMI"),
        "rotor3_slave" => Dict("type" => "cyclicAMI"),
        "rotor4_master" => Dict("type" => "cyclicAMI"),
        "rotor4_slave" => Dict("type" => "cyclicAMI")
    ),
    
    "p" => Dict(
        "inlet" => Dict("type" => "zeroGradient"),
        "outlet" => Dict("type" => "fixedValue", "value" => 0),
        "droneBody" => Dict("type" => "zeroGradient"),
        "rotor1_blades" => Dict("type" => "zeroGradient"),
        "rotor2_blades" => Dict("type" => "zeroGradient"),
        "rotor3_blades" => Dict("type" => "zeroGradient"),
        "rotor4_blades" => Dict("type" => "zeroGradient"),
        "rotor1_master" => Dict("type" => "cyclicAMI"),
        "rotor1_slave" => Dict("type" => "cyclicAMI"),
        "rotor2_master" => Dict("type" => "cyclicAMI"),
        "rotor2_slave" => Dict("type" => "cyclicAMI"),
        "rotor3_master" => Dict("type" => "cyclicAMI"),
        "rotor3_slave" => Dict("type" => "cyclicAMI"),
        "rotor4_master" => Dict("type" => "cyclicAMI"),
        "rotor4_slave" => Dict("type" => "cyclicAMI")
    )
)
