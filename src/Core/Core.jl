# src/Core/Core.jl
module Core

export AbstractMesh, AbstractField, AbstractBoundaryCondition, extract_scalar_component
export StructuredMesh, UnstructuredMesh, Field, ScalarField, VectorField, TensorField
export Cell, Face, Node, BoundaryCondition, DirichletBC, NeumannBC, RobinBC

using LinearAlgebra
using SparseArrays
using StaticArrays
using MPI
using CUDA

# Abstract types for extensibility
abstract type AbstractMesh{T,N} end
abstract type AbstractField{T,N} end
abstract type AbstractBoundaryCondition end
abstract type AbstractCell{T,N} end
abstract type AbstractFace{T,N} end

# Mesh components
struct Node{T,N}
    id::Int
    coords::SVector{N,T}
    boundary::Bool
end

struct Face{T,N}
    id::Int
    nodes::Vector{Int}
    center::SVector{N,T}
    area::T
    normal::SVector{N,T}
    owner::Int
    neighbor::Int  # -1 for boundary faces
    boundary::Bool
end

struct Cell{T,N}
    id::Int
    nodes::Vector{Int}
    faces::Vector{Int}
    center::SVector{N,T}
    volume::T
end

# Mesh types
struct UnstructuredMesh{T,N} <: AbstractMesh{T,N}
    nodes::Vector{Node{T,N}}
    faces::Vector{Face{T,N}}
    cells::Vector{Cell{T,N}}
    boundaries::Dict{String, Vector{Int}}  # boundary name => face indices
    
    # Connectivity information
    cell_to_cell::Vector{Vector{Int}}
    face_to_cell::Vector{Tuple{Int,Int}}
    
    # Geometric properties
    bbox::Tuple{SVector{N,T}, SVector{N,T}}  # bounding box
end

struct StructuredMesh{T,N} <: AbstractMesh{T,N}
    dims::NTuple{N,Int}
    origin::SVector{N,T}
    spacing::SVector{N,T}
    nodes::Array{Node{T,N},N}
    cells::Array{Cell{T,N},N}
end

# Field types with lazy evaluation support
struct Field{T,N,M<:AbstractMesh} <: AbstractField{T,N}
    name::Symbol
    mesh::M
    data::AbstractArray{T}
    boundary_conditions::Dict{String, AbstractBoundaryCondition}
    
    # Time levels for temporal schemes
    old::Union{Nothing, AbstractArray{T}}
    old_old::Union{Nothing, AbstractArray{T}}
end

const ScalarField{T,N,M} = Field{T,N,M}
const VectorField{T,N,M} = Field{SVector{N,T},N,M}
const TensorField{T,N,M} = Field{SMatrix{N,N,T},N,M}

# Helper function to extract a scalar component field from a vector field
"""
    extract_scalar_component(vf::VectorField, component_idx::Int; component_name_suffix::String="")

Extracts a scalar component field from a given VectorField.

`vf`: The source VectorField.
`component_idx`: The index of the component to extract (e.g., 1 for x, 2 for y).
`component_name_suffix`: Optional suffix to append to the new scalar field's name.

Returns a `ScalarField` representing the specified component.
Boundary conditions are transformed: DirichletBCs on the VectorField become DirichletBCs
on the ScalarField by extracting the corresponding component of the vector value.
NeumannBCs are assumed to have a scalar gradient applicable to the component.
"""
function extract_scalar_component(vf::VectorField{SVector{N, TF}, N, M}, component_idx::Int; component_name_suffix::String="") where {N, TF, M<:AbstractMesh}
    if !(1 <= component_idx <= N)
        error("Invalid component_idx $component_idx for VectorField with $N components.")
    end

    mesh = vf.mesh
    s_data = [v[component_idx] for v in vf.data]
    
    scalar_bcs = Dict{String, AbstractBoundaryCondition}()
    for (patch_name, vector_bc) in vf.boundary_conditions
        if vector_bc isa DirichletBC
            # Create a new value function for the scalar BC that extracts the component
            scalar_value_func = (args...) -> begin
                vector_val = vector_bc.value(args...)
                return vector_val[component_idx]
            end
            scalar_bcs[patch_name] = DirichletBC(scalar_value_func)
        elseif vector_bc isa NeumannBC
            # Assuming NeumannBC.gradient returns a scalar dPhi_n/dn applicable to the component.
            # If the gradient function for VectorField returns a vector, this would need adjustment.
            scalar_bcs[patch_name] = NeumannBC(vector_bc.gradient) 
        elseif vector_bc isa RobinBC
            # For RobinBC, if α, β are scalars and γ is a vector function, this needs care.
            # Assuming for now that γ might also be component-wise or this BC type needs special handling for vector fields.
            @warn "RobinBC handling in extract_scalar_component for patch $patch_name might be simplified. Review if γ is vector-valued."
            # Simplistic: pass through if α, β are suitable, and γ is adaptable or scalar.
            # This might require γ to be a function that itself handles component extraction or is scalar.
            scalar_bcs[patch_name] = RobinBC(vector_bc.α, vector_bc.β, vector_bc.γ) # Potentially problematic if γ is vector func
        else
            @warn "Cannot derive scalar BC from vector BC type $(typeof(vector_bc)) for patch $patch_name for field $(vf.name), component $component_idx. Omitting BC for this patch."
        end
    end
    
    field_name = Symbol(string(vf.name) * "_comp$(component_idx)" * component_name_suffix)
    return ScalarField(field_name, mesh, s_data, scalar_bcs)
end


# Boundary conditions
struct DirichletBC <: AbstractBoundaryCondition
    value::Function  # (x,y,z,t) -> value
end

struct NeumannBC <: AbstractBoundaryCondition
    gradient::Function  # (x,y,z,t) -> gradient
end

struct RobinBC <: AbstractBoundaryCondition
    α::Float64
    β::Float64
    γ::Function  # (x,y,z,t) -> γ
end

# Field operations with broadcasting support
Base.:(+)(f1::Field, f2::Field) = Field(Symbol(f1.name, :_plus_, f2.name), f1.mesh, 
                                        f1.data .+ f2.data, f1.boundary_conditions)
Base.:(-)(f1::Field, f2::Field) = Field(Symbol(f1.name, :_minus_, f2.name), f1.mesh,
                                        f1.data .- f2.data, f1.boundary_conditions)
Base.:(*)(α::Number, f::Field) = Field(Symbol(α, :_times_, f.name), f.mesh,
                                       α .* f.data, f.boundary_conditions)

# Lazy field operations for memory efficiency
struct LazyFieldOp{Op,Args}
    op::Op
    args::Args
end

# GPU-aware field allocation
function allocate_field(::Type{T}, mesh::AbstractMesh, location::Symbol=:cpu) where T
    n = location == :cell ? length(mesh.cells) : length(mesh.nodes)
    if location == :gpu && CUDA.functional()
        return CuArray{T}(undef, n)
    else
        return Array{T}(undef, n)
    end
end

end # module Core
