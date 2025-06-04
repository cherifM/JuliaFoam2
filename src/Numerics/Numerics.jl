# src/Numerics/Numerics.jl
module Numerics

export AbstractScheme, AbstractGradientScheme, AbstractDivergenceScheme
export AbstractInterpolationScheme, AbstractLaplacianScheme
export GaussGradient, LeastSquaresGradient, GreenGaussGradient
export LinearInterpolation, UpwindInterpolation, CentralDifferencing
export fvc, fvm  # Explicit and implicit operators

using ..Core # To access CFD.Core types like Field, ScalarField, AbstractMesh etc.
using LinearAlgebra
using SparseArrays
using StaticArrays # For SVector

# Abstract scheme types
abstract type AbstractScheme end
abstract type AbstractGradientScheme <: AbstractScheme end
abstract type AbstractDivergenceScheme <: AbstractScheme end
abstract type AbstractInterpolationScheme <: AbstractScheme end
abstract type AbstractLaplacianScheme <: AbstractScheme end

# Gradient schemes
struct GaussGradient <: AbstractGradientScheme end
struct LeastSquaresGradient <: AbstractGradientScheme end
struct GreenGaussGradient <: AbstractGradientScheme end

# Interpolation schemes
struct LinearInterpolation <: AbstractInterpolationScheme end
struct UpwindInterpolation <: AbstractInterpolationScheme end
struct CentralDifferencing <: AbstractInterpolationScheme end

# Finite Volume Calculus (fvc) - Explicit operations
module fvc

using ...Core     # Access to CFD.Core (e.g., ScalarField, VectorField, mesh types)
using ..Numerics  # Access to types in the outer Numerics module (e.g., GaussGradient)
using LinearAlgebra
using SparseArrays
using StaticArrays

function grad(field::ScalarField{TF, NF, M}, scheme::GaussGradient) where {TF, NF, M<:AbstractMesh{TM, NM}} # Get mesh type params TM, NM
    mesh = field.mesh
    n_cells = length(mesh.cells)
    # Gradient is a vector field, data elements are SVector{NM, TF}
    gradient_data = [zero(SVector{NM, TF}) for _ in 1:n_cells]

    for face in mesh.faces
        φ_f = if face.neighbor > 0 # Internal face
            0.5 * (field.data[face.owner] + field.data[face.neighbor])
        else # Boundary face - simple treatment from plane.md
            field.data[face.owner]
        end
        
        term = φ_f * face.area * face.normal
        gradient_data[face.owner] += term
        if face.neighbor > 0
            gradient_data[face.neighbor] -= term
        end
    end

    for i in 1:n_cells
        gradient_data[i] /= mesh.cells[i].volume
    end

    return VectorField(Symbol(string(field.name)*"_grad"), mesh, gradient_data, field.boundary_conditions)
end

function div(field::VectorField{SVecTF, NF, M}, scheme::AbstractDivergenceScheme) where {SVecTF, NF, M<:AbstractMesh{TM,NM}} # SVecTF is SVector{NM,TF}
    mesh = field.mesh
    n_cells = length(mesh.cells)
    # Divergence is a scalar field, data elements are TF (eltype of SVector components)
    TF = eltype(SVecTF)
    divergence_data = zeros(TF, n_cells)

    for face in mesh.faces
        U_f = if face.neighbor > 0 # Internal face interpolation
            0.5 * (field.data[face.owner] + field.data[face.neighbor])
        else # Boundary face
            field.data[face.owner]
        end
        
        flux = dot(U_f, face.normal) * face.area
        divergence_data[face.owner] += flux
        if face.neighbor > 0
            divergence_data[face.neighbor] -= flux
        end
    end

    for i in 1:n_cells
        divergence_data[i] /= mesh.cells[i].volume
    end

    return ScalarField(Symbol(string(field.name)*"_div"), mesh, divergence_data, field.boundary_conditions)
end

function laplacian(γ::Number, field::ScalarField{TF, NF, M}, scheme::AbstractLaplacianScheme) where {TF, NF, M<:AbstractMesh{TM,NM}}
    mesh = field.mesh
    n_cells = length(mesh.cells)
    laplacian_data = zeros(TF, n_cells)

    for face in mesh.faces
        if face.neighbor > 0
            d = norm(mesh.cells[face.neighbor].center - mesh.cells[face.owner].center)
            grad_f = (field.data[face.neighbor] - field.data[face.owner]) / d
            flux = γ * grad_f * face.area
            laplacian_data[face.owner] += flux
            laplacian_data[face.neighbor] -= flux
        else
            # Boundary treatment (simplified in plane.md)
        end
    end

    for i in 1:n_cells
        laplacian_data[i] /= mesh.cells[i].volume
    end

    return ScalarField(Symbol(string(field.name)*"_laplacian"), mesh, laplacian_data, field.boundary_conditions)
end

end # module fvc

# Finite Volume Method (fvm) - Implicit operations returning matrix coefficients
module fvm

using ...Core
using ..Numerics # To access AbstractScheme types etc.
using LinearAlgebra
using SparseArrays
using StaticArrays

struct FvMatrix{MatT, VecT, F<:Field}
    A::SparseMatrixCSC{MatT,Int} # Coefficient matrix type
    b::Vector{VecT}              # Source vector type
    field::F                     # Associated field
end

function ddt(field::Field{TData, NF, M}, Δt::Float64) where {TData, NF, M<:AbstractMesh{TM,NM}}
    mesh = field.mesh
    n_cells = length(mesh.cells)

    # Determine element type for matrix and vector
    # diag_val = mesh.cells[1].volume / Δt. Type is promote_type(TM, Float64)
    # A and b elements should be compatible with field.data and field.old data types (TData)
    MatElType = promote_type(TM, Float64, TData)

    diag_vals = [mesh.cells[i].volume / Δt for i in 1:n_cells]
    A = spdiagm(0 => convert(Vector{MatElType}, diag_vals))

    b_vals = if field.old !== nothing
        (diag_vals .* field.old)::Vector{promote_type(eltype(diag_vals), eltype(field.old))}
    else
        zeros(MatElType, n_cells)
    end

    return FvMatrix(A, convert(Vector{MatElType},b_vals), field)
end

# div(flux_field::VectorField, field_to_solve_for::ScalarField, scheme::AbstractDivergenceScheme)
function div(flux_field::VectorField{FluxDataT, NFlux, MFlux}, 
             field_to_solve_for::ScalarField{SolveDataT, NSolve, MSolve},
             scheme::AbstractDivergenceScheme) where {FluxDataT, NFlux, MFlux, SolveDataT, NSolve, MSolve}
    mesh = field_to_solve_for.mesh
    n_cells = length(mesh.cells)

    # Element type for matrix V entries and vector b entries
    # F_val involves dot(FluxDataT, SVector{NM,TM}) * TM. So it's TM or promote_type(eltype(FluxDataT), TM)
    # V entries are F_val. b entries are F_val * SolveDataT (placeholder 1.0)
    # Let's assume TM is a float type. Then F_val is TM.
    # V_eltype = TM. b_eltype = promote_type(TM, SolveDataT)
    TMesh = eltype(mesh.cells[1].volume) # Type of mesh geometry, e.g. Float64
    MatElType = TMesh 
    VecElType = promote_type(TMesh, SolveDataT)

    I, J = Int[], Int[]
    V = MatElType[]
    b = zeros(VecElType, n_cells)

    for face in mesh.faces
        owner_idx = face.owner
        neighbor_idx = face.neighbor
        
        # As per plane.md, flux_field.data[owner_idx] is used for face flux calculation
        # This implies flux_field is cell-centered, and its value at owner cell is used for the face.
        F_val = dot(flux_field.data[owner_idx], face.normal) * face.area

        if neighbor_idx > 0 # Internal face
            if F_val > 0  # Upwind: flux out of owner
                push!(I, owner_idx); push!(J, owner_idx); push!(V, F_val)      # A[own,own] += F
                push!(I, neighbor_idx); push!(J, owner_idx); push!(V, -F_val) # A[nei,own] -= F
            else # F_val <= 0: flux into owner (from neighbor)
                push!(I, owner_idx); push!(J, neighbor_idx); push!(V, F_val)   # A[own,nei] += F
                push!(I, neighbor_idx); push!(J, neighbor_idx); push!(V, -F_val)# A[nei,nei] -= F
            end
        else # Boundary face
            if F_val > 0 # Outflow from owner
                push!(I, owner_idx); push!(J, owner_idx); push!(V, F_val)
            else # Inflow into owner
                bc_value_placeholder = convert(SolveDataT, 1.0) # As per plane.md placeholder
                b[owner_idx] -= F_val * bc_value_placeholder
            end
        end
    end

    A = sparse(I, J, V, n_cells, n_cells)
    return FvMatrix(A, b, field_to_solve_for)
end

function laplacian(γ::Number, field::ScalarField{SolveDataT, NSolve, MSolve}, 
                   scheme::AbstractLaplacianScheme) where {SolveDataT, NSolve, MSolve <: AbstractMesh{TMeshGeom, NMeshGeom}}
    mesh = field.mesh
    n_cells = length(mesh.cells)

    # D_coeff = γ * face.area / d. Type is promote_type(typeof(γ), TMeshGeom)
    # V entries are D_coeff. b entries are not modified here by plane.md for boundaries.
    MatElType = promote_type(typeof(γ), TMeshGeom, SolveDataT)
    VecElType = SolveDataT # Or MatElType if b can have terms from D_coeff

    I, J = Int[], Int[]
    V = MatElType[]
    b = zeros(VecElType, n_cells)

    for face in mesh.faces
        owner_idx = face.owner
        neighbor_idx = face.neighbor

        if neighbor_idx > 0 # Internal face
            d = norm(mesh.cells[neighbor_idx].center - mesh.cells[owner_idx].center)
            D_coeff = γ * face.area / d

            push!(I, owner_idx); push!(J, owner_idx); push!(V, D_coeff)
            push!(I, owner_idx); push!(J, neighbor_idx); push!(V, -D_coeff)
            push!(I, neighbor_idx); push!(J, neighbor_idx); push!(V, D_coeff)
            push!(I, neighbor_idx); push!(J, owner_idx); push!(V, -D_coeff)
        else
            # Boundary face - plane.md leaves this empty for laplacian fvm
            # Proper BCs (Dirichlet/Neumann) would modify A and/or b here.
        end
    end

    A = sparse(I, J, V, n_cells, n_cells)
    return FvMatrix(A, b, field)
end

# Operator overloading for FvMatrix equation assembly
Base.:(+)(m1::FvMatrix{T1,V1,F1}, m2::FvMatrix{T2,V2,F2}) where {T1,V1,F1,T2,V2,F2} = 
    FvMatrix(m1.A + m2.A, m1.b + m2.b, m1.field) # field from m1 is kept

Base.:(-)(m1::FvMatrix{T1,V1,F1}, m2::FvMatrix{T2,V2,F2}) where {T1,V1,F1,T2,V2,F2} = 
    FvMatrix(m1.A - m2.A, m1.b - m2.b, m1.field) # field from m1 is kept

# m == s_field (source term as a Field)
Base.:(==)(m::FvMatrix{MT,VT,MF}, s_field::Field{ST,SN,SM}) where {MT,VT,MF,ST,SN,SM} =
    FvMatrix(m.A, m.b + s_field.data, m.field) # Add source field data to b vector

end # module fvm

end # module Numerics
