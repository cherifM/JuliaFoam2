#!/usr/bin/env julia

using Pkg
Pkg.activate(".")

include("validation/ValidationWorkflow.jl")
using .ValidationWorkflow

println("Testing Validation Phase 2: Gradient and Divergence Operators")
results = run_phase(2)
println("Results: ", results)