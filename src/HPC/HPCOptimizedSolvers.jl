"""
HPC Optimized Solvers
"""
module HPCOptimizedSolvers

export HPCOptimizedPISO, HPCOptimizedSIMPLE

# HPC optimized PISO solver
struct HPCOptimizedPISO
    settings::Any
end

# HPC optimized SIMPLE solver  
struct HPCOptimizedSIMPLE
    settings::Any
end

end # module