# Smart Error Handling & Validation System
# Provides helpful error messages and automatic validation

module SmartValidation

using ..CFDCore

# Define types first
struct FieldInfo
    name::Symbol
    type::Symbol
    physics::Symbol
end

# Track all defined BCs and fields during macro expansion
const BC_REGISTRY = Dict{Symbol, Set{String}}()  # field → patches
const MESH_PATCHES = Set{String}()
const FIELD_REGISTRY = Dict{Symbol, FieldInfo}()

# Custom error types with helpful messages
struct SetupError <: Exception
    errors::Vector{String}
    mesh_file::String
end

struct SolverError <: Exception
    message::String
    available_solvers::Vector{Symbol}
end

struct BCError <: Exception
    field::Symbol
    missing_patches::Vector{String}
    suggestions::Vector{String}
end

struct CFDError <: Exception
    message::String
    cause::Any
end

# Enhanced error display
function Base.showerror(io::IO, e::SetupError)
    println(io, "\n", "="^60)
    println(io, "🚨 CFD SETUP ERROR")
    println(io, "="^60)
    
    println(io, "\nMesh file: ", e.mesh_file)
    println(io, "\nFound $(length(e.errors)) issue(s):\n")
    
    for (i, error) in enumerate(e.errors)
        println(io, "$i. ", error)
    end
    
    println(io, "\n💡 Quick fix guide:")
    println(io, "1. Check your mesh file has the expected boundary patches")
    println(io, "2. Run `show_patches(\"$(e.mesh_file)\")` to list all patches")
    println(io, "3. Define BCs for all patches or use @bc_default")
    println(io, "="^60)
end

function Base.showerror(io::IO, e::SolverError)
    println(io, "\n❌ SOLVER ERROR: ", e.message)
    println(io, "\nAvailable solvers:")
    for solver in e.available_solvers
        println(io, "  • ", solver)
    end
    println(io, "\nDefine a solver with: @solver YourSolver begin ... end")
end

function Base.showerror(io::IO, e::BCError)
    println(io, "\n❌ Missing boundary conditions for field '$(e.field)'")
    println(io, "\nMissing patches: $(join(e.missing_patches, ", "))")
    
    if !isempty(e.suggestions)
        println(io, "\nSuggested fixes:")
        for suggestion in e.suggestions
            println(io, "  ", suggestion)
        end
    end
end

# Enhanced solve function with validation
function validated_solve(mesh_file::String, solver_type, args...; kwargs...)
    try
        # Pre-flight checks
        validate_mesh_exists(mesh_file)
        validate_solver_exists(solver_type)
        
        # Load mesh and extract patch names
        mesh = load_mesh(mesh_file)
        patches = get_boundary_patches(mesh)
        global MESH_PATCHES = Set(patches)
        
        # Validate setup
        validation_errors = validate_setup(patches)
        
        if !isempty(validation_errors)
            throw(SetupError(validation_errors, mesh_file))
        end
        
        # Proceed with solving...
        return solve_internal(mesh, solver_type, args...; kwargs...)
        
    catch e
        if e isa SetupError || e isa SolverError || e isa BCError
            rethrow(e)
        else
            # Wrap unknown errors in user-friendly message
            throw(CFDError("Simulation failed: $(e.message)", e))
        end
    end
end

# Intelligent validation
function validate_setup(mesh_patches)
    errors = String[]
    
    # Check BC coverage for all registered fields
    for field in keys(FIELD_REGISTRY)
        missing_patches = check_bc_coverage(field, mesh_patches)
        if !isempty(missing_patches)
            push!(errors, generate_bc_error(field, missing_patches, mesh_patches))
        end
    end
    
    # Check for undefined patches in BCs
    for (field, bc_patches) in BC_REGISTRY
        extra_patches = setdiff(bc_patches, mesh_patches)
        if !isempty(extra_patches)
            push!(errors, generate_patch_error(field, extra_patches, mesh_patches))
        end
    end
    
    # Check physics compatibility
    physics_errors = validate_physics_compatibility()
    append!(errors, physics_errors)
    
    return errors
end

function check_bc_coverage(field::Symbol, mesh_patches)
    if !haskey(BC_REGISTRY, field)
        return collect(mesh_patches)  # All patches missing
    end
    
    defined_patches = BC_REGISTRY[field]
    return collect(setdiff(Set(mesh_patches), defined_patches))
end

# Generate helpful error messages with smart suggestions
function generate_bc_error(field::Symbol, missing_patches, mesh_patches)
    suggestions = generate_bc_suggestions(field, missing_patches)
    
    existing_bcs = get(BC_REGISTRY, field, Set{String}())
    
    msg = """
    
    ❌ Missing boundary conditions for field '$field'
    
    Missing patches: $(join(missing_patches, ", "))
    
    You have defined BCs for: $(join(existing_bcs, ", "))
    
    $(join(suggestions, "\n"))
    
    Example fix:
    ```julia
    @bc $(first(missing_patches)) = $field → $(suggest_bc_value(field, first(missing_patches)))
    ```
    """
    
    return msg
end

function generate_patch_error(field::Symbol, extra_patches, mesh_patches)
    # Find similar patch names using string distance
    suggestions = String[]
    for patch in extra_patches
        similar = find_similar_patch_names(patch, mesh_patches)
        if !isempty(similar)
            push!(suggestions, "Did you mean '$(first(similar))' instead of '$patch'?")
        end
    end
    
    msg = """
    
    ❌ Undefined patches in boundary conditions for field '$field'
    
    Unknown patches: $(join(extra_patches, ", "))
    Available patches: $(join(mesh_patches, ", "))
    
    $(join(suggestions, "\n"))
    """
    
    return msg
end

# Smart BC value suggestions based on patch and field names
function suggest_bc_value(field::Symbol, patch::String)
    patch_lower = lowercase(patch)
    
    if field == :U || field == :𝐮
        if occursin("inlet", patch_lower)
            return "(1, 0, 0)  # Modify inlet velocity"
        elseif occursin("outlet", patch_lower)
            return "zeroGradient"
        elseif occursin("wall", patch_lower)
            return "(0, 0, 0)  # No-slip wall"
        elseif occursin("symmetry", patch_lower)
            return "symmetry"
        else
            return "zeroGradient"
        end
    elseif field == :p
        if occursin("outlet", patch_lower)
            return "0  # Reference pressure"
        else
            return "zeroGradient"
        end
    elseif field == :T
        if occursin("inlet", patch_lower)
            return "300  # Inlet temperature"
        elseif occursin("wall", patch_lower)
            if occursin("hot", patch_lower)
                return "400  # Hot wall"
            elseif occursin("cold", patch_lower)
                return "300  # Cold wall"
            else
                return "adiabaticWall"
            end
        else
            return "zeroGradient"
        end
    elseif field == :k
        if occursin("wall", patch_lower)
            return "wallFunction"
        elseif occursin("inlet", patch_lower)
            return "0.1  # Turbulent kinetic energy"
        else
            return "zeroGradient"
        end
    elseif field == :ε || field == :epsilon
        if occursin("wall", patch_lower)
            return "wallFunction"
        elseif occursin("inlet", patch_lower)
            return "0.01  # Dissipation rate"
        else
            return "zeroGradient"
        end
    else
        return "0  # Default value"
    end
end

function generate_bc_suggestions(field::Symbol, missing_patches)
    suggestions = String[]
    
    for patch in missing_patches
        value = suggest_bc_value(field, patch)
        push!(suggestions, "@bc $patch = $field → $value")
    end
    
    return suggestions
end

# Find similar patch names using Levenshtein distance
function find_similar_patch_names(target::String, available::Vector{String})
    similarities = [(patch, levenshtein_distance(target, patch)) for patch in available]
    sort!(similarities, by=x->x[2])
    
    # Return patches within reasonable distance
    threshold = min(3, length(target) ÷ 2)
    return [patch for (patch, dist) in similarities if dist <= threshold]
end

function levenshtein_distance(s1::String, s2::String)
    m, n = length(s1), length(s2)
    dp = zeros(Int, m+1, n+1)
    
    for i in 1:m+1
        dp[i, 1] = i-1
    end
    for j in 1:n+1
        dp[1, j] = j-1
    end
    
    for i in 2:m+1
        for j in 2:n+1
            if s1[i-1] == s2[j-1]
                dp[i, j] = dp[i-1, j-1]
            else
                dp[i, j] = 1 + min(dp[i-1, j], dp[i, j-1], dp[i-1, j-1])
            end
        end
    end
    
    return dp[m+1, n+1]
end

# Physics compatibility validation
function validate_physics_compatibility()
    errors = String[]
    
    # Check if incompressible solver is used with temperature BC
    if haskey(FIELD_REGISTRY, :T) && any(s -> occursin("incompressible", lowercase(string(s))), keys(SOLVER_REGISTRY))
        if get(FIELD_REGISTRY[:T], :physics, :none) != :heat_transfer
            push!(errors, "⚠️  Temperature field defined but not using heat transfer physics")
        end
    end
    
    # Check for turbulence model consistency
    has_k = haskey(FIELD_REGISTRY, :k)
    has_ε = haskey(FIELD_REGISTRY, :ε)
    
    if has_k && !has_ε
        push!(errors, "❌ k-ε turbulence model requires both k and ε fields")
    elseif !has_k && has_ε
        push!(errors, "❌ k-ε turbulence model requires both k and ε fields")
    end
    
    return errors
end

# Validation helper functions
function validate_mesh_exists(mesh_file::String)
    if !isfile(mesh_file)
        error("Mesh file not found: $mesh_file")
    end
end

function validate_solver_exists(solver_type)
    if !haskey(SOLVER_REGISTRY, Symbol(solver_type))
        available = collect(keys(SOLVER_REGISTRY))
        throw(SolverError("Unknown solver: $solver_type", available))
    end
end

# Register field information
function register_field!(name::Symbol, type::Symbol, physics::Symbol=:general)
    FIELD_REGISTRY[name] = FieldInfo(name, type, physics)
end

# Register boundary condition
function register_bc!(patch::Symbol, field::Symbol, value)
    if !haskey(BC_REGISTRY, field)
        BC_REGISTRY[field] = Set{String}()
    end
    push!(BC_REGISTRY[field], String(patch))
end

# Default BC application
function apply_default_bcs!(field::Symbol, default_value, mesh_patches)
    if !haskey(BC_REGISTRY, field)
        BC_REGISTRY[field] = Set{String}()
    end
    
    for patch in mesh_patches
        if !(patch in BC_REGISTRY[field])
            push!(BC_REGISTRY[field], patch)
            @warn "Applied default BC for $field on patch '$patch': $default_value"
        end
    end
end

# Physical bounds checking
function validate_physical_bounds(field::Symbol, value)
    if field == :T && value < 0
        @warn "⚠️  Negative absolute temperature: $value K"
    elseif field == :k && value < 0
        @warn "⚠️  Negative turbulent kinetic energy: $value"
    elseif field == :ε && value < 0
        @warn "⚠️  Negative dissipation rate: $value"
    elseif field == :ρ && value <= 0
        error("❌ Non-positive density: $value")
    elseif field == :ν && value <= 0
        error("❌ Non-positive viscosity: $value")
    end
end

export validated_solve, register_field!, register_bc!, apply_default_bcs!
export validate_physical_bounds, SetupError, SolverError, BCError, CFDError

end # module SmartValidation