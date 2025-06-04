# src/Core/Core.jl
module Core

export AbstractMesh, AbstractField, AbstractBoundaryCondition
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
