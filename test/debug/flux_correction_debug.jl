"""
Debug the face flux correction step (Step 5 in SIMPLE) where extreme values develop.
"""

using Pkg
Pkg.activate(".")

include("../../src/CFD.jl")
using .CFD

using LinearAlgebra
using SparseArrays
using Printf
using StaticArrays

println("🔍 FLUX CORRECTION DEBUG")
println("="^50)

# Create test case
nx, ny, nz = 3, 3, 1
mesh = CFD.Utilities.create_unit_cube_mesh(nx, ny, nz)
num_cells = length(mesh.cells)
num_faces = length(mesh.faces)

# Physical properties
rho = 1000.0
nu = 1e-3
mu = rho * nu

# Create test fields with known values
U_data = [SVector{3,Float64}(0.001, 0.0, 0.0) for _ in 1:num_cells]
p_data = zeros(num_cells)

# After one iteration, we have:
# - Rhie-Chow corrected fluxes (reasonable)
# - Pressure correction field p'
# - Momentum diagonal coefficients A_U_diag

# Simulate values from previous steps
A_U_diag = fill(5.0, num_cells)  # Typical momentum diagonal
p_prime_data = [0.5 * sin(i) for i in 1:num_cells]  # Small pressure corrections

# Initial RC fluxes (reasonable values)
phi_star_rc = zeros(num_faces)
for face_idx in 1:num_faces
    face = mesh.faces[face_idx]
    if face.boundary
        # Boundary flux based on BC
        if face.center[1] ≈ 0.0  # inlet
            phi_star_rc[face_idx] = rho * 0.001 * face.area  # ρ * U * A
        else
            phi_star_rc[face_idx] = 0.0
        end
    else
        # Internal face - small flux
        phi_star_rc[face_idx] = 0.1 * rho * 0.001 * face.area
    end
end

println("Initial conditions:")
println("  A_U_diag: $(A_U_diag[1])")
println("  p' range: [$(minimum(p_prime_data)), $(maximum(p_prime_data))]")
println("  Initial flux range: [$(minimum(phi_star_rc)), $(maximum(phi_star_rc))]")

println("\n🔧 ANALYZING FLUX CORRECTION")
println("-"^50)

# The problematic flux correction formula from SIMPLE Step 5:
face_mass_fluxes_corrected = copy(phi_star_rc)

println("\nFace-by-face analysis (first 10 faces):")
println("Face | Type     | Owner | Neighbor | γ_f    | Δp'/Δn | Correction | Final flux")
println("-"^80)

for face_idx in 1:min(10, num_faces)
    face = mesh.faces[face_idx]
    
    if !face.boundary && face.neighbor > 0
        # Internal face correction
        owner_idx = face.owner
        neighbor_idx = face.neighbor
        
        # Interpolate 1/a_p (gamma)
        weight = 0.5
        gamma_f = weight * (1.0/A_U_diag[owner_idx]) + (1.0-weight) * (1.0/A_U_diag[neighbor_idx])
        
        # Pressure correction gradient
        d_vec = mesh.cells[neighbor_idx].center - mesh.cells[owner_idx].center
        dist = norm(d_vec)
        dp_prime_dn = (p_prime_data[neighbor_idx] - p_prime_data[owner_idx]) / dist
        
        # THE PROBLEMATIC CORRECTION:
        flux_correction = -rho * gamma_f * dp_prime_dn * face.area
        
        # Apply correction
        face_mass_fluxes_corrected[face_idx] = phi_star_rc[face_idx] + flux_correction
        
        @printf("%4d | Internal | %5d | %8d | %.4f | %7.4f | %10.2e | %10.2e\n",
                face_idx, owner_idx, neighbor_idx, gamma_f, dp_prime_dn, 
                flux_correction, face_mass_fluxes_corrected[face_idx])
        
        # Check for extreme correction
        if abs(flux_correction) > abs(phi_star_rc[face_idx]) * 10
            println("     ⚠️  EXTREME CORRECTION! Correction is $(abs(flux_correction)/abs(phi_star_rc[face_idx])) times original flux")
            println("     γ_f = $(gamma_f), rho = $(rho), area = $(face.area)")
            println("     Effective diffusivity: rho*gamma*area = $(rho * gamma_f * face.area)")
        end
    else
        # Boundary face - no correction
        face_type = face.boundary ? "Boundary" : "Unknown"
        @printf("%4d | %8s | %5d | %8s | %6s | %7s | %10s | %10.2e\n",
                face_idx, face_type, face.owner, "-", "-", "-", "-", 
                face_mass_fluxes_corrected[face_idx])
    end
end

println("\n📊 SUMMARY STATISTICS")
println("-"^50)

internal_faces = findall(f -> !mesh.faces[f].boundary && mesh.faces[f].neighbor > 0, 1:num_faces)
boundary_faces = findall(f -> mesh.faces[f].boundary, 1:num_faces)

println("Internal faces ($(length(internal_faces)) total):")
internal_fluxes_original = phi_star_rc[internal_faces]
internal_fluxes_corrected = face_mass_fluxes_corrected[internal_faces]
println("  Original flux range: [$(minimum(internal_fluxes_original)), $(maximum(internal_fluxes_original))]")
println("  Corrected flux range: [$(minimum(internal_fluxes_corrected)), $(maximum(internal_fluxes_corrected))]")
println("  Max amplification: $(maximum(abs.(internal_fluxes_corrected) ./ (abs.(internal_fluxes_original) .+ 1e-10)))")

println("\n🔍 ROOT CAUSE ANALYSIS")
println("-"^50)

# Check the scale of correction terms
println("Key parameters:")
println("  ρ (density): $(rho)")
println("  1/A_U (gamma): $(1.0/A_U_diag[1])")
println("  Typical face area: $(mesh.faces[1].area)")
println("  Cell spacing: $(norm(mesh.cells[2].center - mesh.cells[1].center))")

# The correction factor
typical_gamma = 1.0 / A_U_diag[1]
typical_area = mesh.faces[internal_faces[1]].area
typical_spacing = norm(mesh.cells[2].center - mesh.cells[1].center)
correction_factor = rho * typical_gamma * typical_area / typical_spacing

println("\nCorrected flux = Original flux - ρ * γ * A * (Δp'/Δn)")
println("Correction factor scale: ρ * γ * A / Δx = $(correction_factor)")
println("For Δp' = 1.0, correction magnitude = $(correction_factor)")

println("\n💡 INSIGHTS:")
println("1. The correction factor is $(correction_factor/abs(internal_fluxes_original[1])) times larger than typical flux!")
println("2. This suggests:")
println("   - The 1/A_U term might be too large (under-relaxation issue?)")
println("   - The face area might need different treatment")
println("   - The distance calculation might be incorrect")

println("\n🔧 PROPOSED FIX:")
println("The flux correction formula should preserve the scale of the original flux.")
println("Check if the correction should use volumetric flux or mass flux basis.")