#!/usr/bin/env julia

"""
2D Channel Flow Test
Real implementation using CFD.jl's finite volume operators
Tests laminar flow between parallel plates
"""

using Pkg
Pkg.activate(".")

using CFD
using StaticArrays
using LinearAlgebra
using SparseArrays
using Printf
using Statistics: mean

function create_2d_channel_mesh(nx=40, ny=20)
    """Create 2D channel mesh: 1m long, 0.1m high"""
    L = 1.0
    H = 0.1
    dx = L / nx
    dy = H / ny
    
    # Create nodes
    nodes = CFD.Node{Float64,2}[]
    node_id = 0
    for j in 0:ny
        for i in 0:nx
            node_id += 1
            x = i * dx
            y = j * dy
            push!(nodes, CFD.Node(node_id, SVector(x, y), false))
        end
    end
    
    # Create cells and faces
    cells = CFD.Cell{Float64,2}[]
    faces = CFD.Face{Float64,2}[]
    boundaries = Dict{String,Vector{Int}}()
    
    boundaries["inlet"] = Int[]
    boundaries["outlet"] = Int[]
    boundaries["walls"] = Int[]
    
    cell_id = 0
    face_id = 0
    
    # Create cells
    for j in 1:ny
        for i in 1:nx
            cell_id += 1
            
            # Cell nodes (counter-clockwise)
            n1 = (j-1)*(nx+1) + i
            n2 = n1 + 1
            n3 = j*(nx+1) + i + 1
            n4 = j*(nx+1) + i
            
            cell_nodes = [n1, n2, n3, n4]
            cell_center = SVector(
                (i-0.5)*dx,
                (j-0.5)*dy
            )
            cell_volume = dx * dy
            
            push!(cells, CFD.Cell(
                cell_id,
                cell_nodes,
                Int[],  # faces to be filled
                cell_center,
                cell_volume
            ))
        end
    end
    
    # Create internal faces (vertical)
    for j in 1:ny
        for i in 1:nx-1
            face_id += 1
            
            # Face nodes
            n1 = j*(nx+1) + i + 1
            n2 = (j-1)*(nx+1) + i + 1
            
            face_nodes = [n1, n2]
            face_center = SVector(
                i*dx,
                (j-0.5)*dy
            )
            face_area = dy
            face_normal = SVector(1.0, 0.0)
            
            owner = (j-1)*nx + i
            neighbor = owner + 1
            
            push!(faces, CFD.Face(
                face_id,
                face_nodes,
                face_center,
                face_area,
                face_normal,
                owner,
                neighbor,
                false
            ))
            
            # Add face to cells
            push!(cells[owner].faces, face_id)
            push!(cells[neighbor].faces, face_id)
        end
    end
    
    # Create internal faces (horizontal)
    for j in 1:ny-1
        for i in 1:nx
            face_id += 1
            
            # Face nodes
            n1 = j*(nx+1) + i
            n2 = j*(nx+1) + i + 1
            
            face_nodes = [n1, n2]
            face_center = SVector(
                (i-0.5)*dx,
                j*dy
            )
            face_area = dx
            face_normal = SVector(0.0, 1.0)
            
            owner = (j-1)*nx + i
            neighbor = j*nx + i
            
            push!(faces, CFD.Face(
                face_id,
                face_nodes,
                face_center,
                face_area,
                face_normal,
                owner,
                neighbor,
                false
            ))
            
            # Add face to cells
            push!(cells[owner].faces, face_id)
            push!(cells[neighbor].faces, face_id)
        end
    end
    
    # Create boundary faces
    
    # Inlet (left boundary)
    for j in 1:ny
        face_id += 1
        
        n1 = (j-1)*(nx+1) + 1
        n2 = j*(nx+1) + 1
        
        face_nodes = [n1, n2]
        face_center = SVector(0.0, (j-0.5)*dy)
        face_area = dy
        face_normal = SVector(-1.0, 0.0)  # Outward normal
        
        owner = (j-1)*nx + 1
        
        push!(faces, CFD.Face(
            face_id,
            face_nodes,
            face_center,
            face_area,
            face_normal,
            owner,
            -1,  # no neighbor
            true  # boundary face
        ))
        
        push!(cells[owner].faces, face_id)
        push!(boundaries["inlet"], face_id)
    end
    
    # Outlet (right boundary)
    for j in 1:ny
        face_id += 1
        
        n1 = j*(nx+1)
        n2 = (j-1)*(nx+1) + nx + 1
        
        face_nodes = [n1, n2]
        face_center = SVector(L, (j-0.5)*dy)
        face_area = dy
        face_normal = SVector(1.0, 0.0)
        
        owner = j*nx
        
        push!(faces, CFD.Face(
            face_id,
            face_nodes,
            face_center,
            face_area,
            face_normal,
            owner,
            -1,
            true
        ))
        
        push!(cells[owner].faces, face_id)
        push!(boundaries["outlet"], face_id)
    end
    
    # Bottom wall
    for i in 1:nx
        face_id += 1
        
        n1 = i
        n2 = i + 1
        
        face_nodes = [n1, n2]
        face_center = SVector((i-0.5)*dx, 0.0)
        face_area = dx
        face_normal = SVector(0.0, -1.0)
        
        owner = i
        
        push!(faces, CFD.Face(
            face_id,
            face_nodes,
            face_center,
            face_area,
            face_normal,
            owner,
            -1,
            true
        ))
        
        push!(cells[owner].faces, face_id)
        push!(boundaries["walls"], face_id)
    end
    
    # Top wall
    for i in 1:nx
        face_id += 1
        
        n1 = ny*(nx+1) + i + 1
        n2 = ny*(nx+1) + i
        
        face_nodes = [n1, n2]
        face_center = SVector((i-0.5)*dx, H)
        face_area = dx
        face_normal = SVector(0.0, 1.0)
        
        owner = (ny-1)*nx + i
        
        push!(faces, CFD.Face(
            face_id,
            face_nodes,
            face_center,
            face_area,
            face_normal,
            owner,
            -1,
            true
        ))
        
        push!(cells[owner].faces, face_id)
        push!(boundaries["walls"], face_id)
    end
    
    # Create mesh
    bbox = (SVector(0.0, 0.0), SVector(L, H))
    
    # Create connectivity
    cell_to_cell = [Int[] for _ in cells]
    face_to_cell = Vector{Tuple{Int,Int}}()
    
    for face in faces
        if face.boundary
            push!(face_to_cell, (face.owner, -1))
        else
            push!(face_to_cell, (face.owner, face.neighbor))
            # Add cell connectivity
            if !(face.neighbor in cell_to_cell[face.owner])
                push!(cell_to_cell[face.owner], face.neighbor)
            end
            if !(face.owner in cell_to_cell[face.neighbor])
                push!(cell_to_cell[face.neighbor], face.owner)
            end
        end
    end
    
    mesh = CFD.UnstructuredMesh(
        nodes,
        faces,
        cells,
        boundaries,
        cell_to_cell,
        face_to_cell,
        bbox
    )
    
    return mesh
end

function setup_channel_flow_fields(mesh)
    """Initialize fields for channel flow"""
    
    # Velocity field
    U_init = [SVector(0.0, 0.0) for _ in mesh.cells]
    U_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    # DirichletBC expects a function, handle variable args for 2D/3D cases
    U_bc["inlet"] = CFD.CFDCore.DirichletBC((args...) -> SVector(1.0, 0.0))
    U_bc["outlet"] = CFD.CFDCore.NeumannBC((args...) -> SVector(0.0, 0.0))
    U_bc["walls"] = CFD.CFDCore.DirichletBC((args...) -> SVector(0.0, 0.0))
    
    U = CFD.CFDCore.VectorField(:U, mesh, U_init, U_bc, nothing, nothing)
    
    # Pressure field
    p_init = zeros(length(mesh.cells))
    p_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
    p_bc["inlet"] = CFD.CFDCore.NeumannBC((args...) -> 0.0)
    p_bc["outlet"] = CFD.CFDCore.DirichletBC((args...) -> 0.0)
    p_bc["walls"] = CFD.CFDCore.NeumannBC((args...) -> 0.0)
    
    p = CFD.CFDCore.ScalarField(:p, mesh, p_init, p_bc, nothing, nothing)
    
    return U, p
end

function solve_channel_flow_simple(mesh, U, p, nu, niter=100, alpha_U=0.7, alpha_p=0.3)
    """Solve channel flow using SIMPLE algorithm with real FVM operators"""
    
    println("🚀 Running SIMPLE algorithm for channel flow")
    println("   Mesh: $(length(mesh.cells)) cells, $(length(mesh.faces)) faces")
    println("   Viscosity: $nu m²/s")
    
    # Time step (pseudo-time for steady state)
    dt = 0.1
    
    # Residuals
    residuals = Dict(:U => Float64[], :p => Float64[], :continuity => Float64[])
    
    for iter in 1:niter
        # Store old values
        U_old = deepcopy(U.data)
        p_old = deepcopy(p.data)
        
        # 1. Momentum predictor
        # Solve: ∂U/∂t + ∇·(UU) = -∇p + ν∇²U
        
        # Calculate gradient of pressure
        p_grad = CFD.Numerics.fvc.grad(p, CFD.Numerics.GaussGradient())
        
        # Calculate laplacian of U (diffusion term)
        # For vector field, solve component by component
        # Create scalar boundary conditions from vector BCs
        U_x_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
        U_y_bc = Dict{String,CFD.CFDCore.AbstractBoundaryCondition}()
        
        for (patch, bc) in U.boundary_conditions
            if bc isa CFD.CFDCore.DirichletBC
                U_x_bc[patch] = CFD.CFDCore.DirichletBC((args...) -> bc.value(args...)[1])
                U_y_bc[patch] = CFD.CFDCore.DirichletBC((args...) -> bc.value(args...)[2])
            else  # NeumannBC
                U_x_bc[patch] = CFD.CFDCore.NeumannBC((args...) -> bc.gradient(args...)[1])
                U_y_bc[patch] = CFD.CFDCore.NeumannBC((args...) -> bc.gradient(args...)[2])
            end
        end
        
        U_x = CFD.CFDCore.ScalarField(:Ux, mesh, [u[1] for u in U.data], U_x_bc, nothing, nothing)
        U_y = CFD.CFDCore.ScalarField(:Uy, mesh, [u[2] for u in U.data], U_y_bc, nothing, nothing)
        
        # Build momentum equations
        fvm_Ux = CFD.Numerics.fvm.laplacian(nu, U_x)
        fvm_Uy = CFD.Numerics.fvm.laplacian(nu, U_y)
        
        # Add pressure gradient source
        fvm_Ux.b .-= [p_grad.data[i][1] for i in 1:length(mesh.cells)]
        fvm_Uy.b .-= [p_grad.data[i][2] for i in 1:length(mesh.cells)]
        
        # Solve momentum equations
        U_x_new = fvm_Ux.A \ fvm_Ux.b
        U_y_new = fvm_Uy.A \ fvm_Uy.b
        
        # Update velocity with under-relaxation
        for i in 1:length(mesh.cells)
            U_new = SVector(U_x_new[i], U_y_new[i])
            U.data[i] = alpha_U * U_new + (1 - alpha_U) * U.data[i]
        end
        
        # 2. Face flux calculation
        # Calculate face fluxes
        phi = calculate_face_fluxes(mesh, U)
        
        # 3. Pressure correction
        # Solve: ∇²p' = ∇·U
        
        # Calculate divergence of U
        div_U = CFD.Numerics.fvc.div(U, CFD.Numerics.CentralDifferencing())
        
        # Build pressure Laplacian
        fvm_p = CFD.Numerics.fvm.laplacian(1.0, p)
        
        # Set RHS to divergence
        fvm_p.b = -div_U.data / dt  # Include pseudo-time step
        
        # Solve for pressure correction
        p_corr = fvm_p.A \ fvm_p.b
        
        # Update pressure with under-relaxation
        p.data .+= alpha_p * p_corr
        
        # 4. Velocity correction
        # U = U* - dt*∇p'
        p_corr_field = CFD.CFDCore.ScalarField(:p_corr, mesh, p_corr, p.boundary_conditions, nothing, nothing)
        grad_p_corr = CFD.Numerics.fvc.grad(p_corr_field, CFD.Numerics.GaussGradient())
        
        for i in 1:length(mesh.cells)
            U.data[i] -= dt * alpha_U * grad_p_corr.data[i]
        end
        
        # Calculate residuals
        res_U = norm(U.data .- U_old) / (norm(U.data) + 1e-10)
        res_p = norm(p.data .- p_old) / (norm(p.data) + 1e-10)
        res_cont = maximum(abs.(div_U.data))
        
        push!(residuals[:U], res_U)
        push!(residuals[:p], res_p)
        push!(residuals[:continuity], res_cont)
        
        # Print progress
        if iter % 10 == 0 || iter == 1
            println(@sprintf("  Iter %3d: U_res=%.2e, p_res=%.2e, div=%.2e", 
                           iter, res_U, res_p, res_cont))
        end
        
        # Check convergence
        if res_U < 1e-6 && res_p < 1e-6 && res_cont < 1e-6
            println("✅ Converged at iteration $iter")
            break
        end
    end
    
    return residuals
end

function calculate_face_fluxes(mesh, U)
    """Calculate volumetric flux through faces"""
    phi = zeros(length(mesh.faces))
    
    for (f_idx, face) in enumerate(mesh.faces)
        if face.boundary
            # Use boundary value
            U_f = U.data[face.owner]
        else
            # Linear interpolation
            U_f = 0.5 * (U.data[face.owner] + U.data[face.neighbor])
        end
        
        phi[f_idx] = dot(U_f, face.normal) * face.area
    end
    
    return phi
end

function analyze_results(mesh, U, p)
    """Analyze channel flow results"""
    println("\n📊 Analyzing results...")
    
    # Extract centerline velocity
    centerline_y = 0.05  # Middle of channel
    centerline_cells = Int[]
    centerline_u = Float64[]
    centerline_x = Float64[]
    
    for (i, cell) in enumerate(mesh.cells)
        if abs(cell.center[2] - centerline_y) < 0.01
            push!(centerline_cells, i)
            push!(centerline_u, U.data[i][1])
            push!(centerline_x, cell.center[1])
        end
    end
    
    # Sort by x
    perm = sortperm(centerline_x)
    centerline_x = centerline_x[perm]
    centerline_u = centerline_u[perm]
    
    # Calculate average velocity at outlet
    u_avg = mean(centerline_u[end-5:end])
    
    # Extract velocity profile at outlet
    outlet_cells = Int[]
    outlet_y = Float64[]
    outlet_u = Float64[]
    
    for (i, cell) in enumerate(mesh.cells)
        if cell.center[1] > 0.9  # Near outlet
            push!(outlet_cells, i)
            push!(outlet_y, cell.center[2])
            push!(outlet_u, U.data[i][1])
        end
    end
    
    # Sort by y
    perm = sortperm(outlet_y)
    outlet_y = outlet_y[perm]
    outlet_u = outlet_u[perm]
    
    # Calculate theoretical parabolic profile
    H = 0.1
    y_theory = range(0, H, length=50)
    
    # For channel flow: u(y) = (dp/dx)/(2μ) * y(H-y)
    # Maximum velocity = -dp/dx * H²/(8μ)
    # Average velocity = -dp/dx * H²/(12μ)
    # So u_max = 1.5 * u_avg
    u_max_theory = 1.5 * u_avg
    u_theory = [u_max_theory * 4 * y * (H - y) / H^2 for y in y_theory]
    
    println("\nResults:")
    println("  Average outlet velocity: $(round(u_avg, digits=3)) m/s")
    println("  Maximum outlet velocity: $(round(maximum(outlet_u), digits=3)) m/s")
    println("  Theoretical maximum: $(round(u_max_theory, digits=3)) m/s")
    println("  Error: $(round(100*abs(maximum(outlet_u) - u_max_theory)/u_max_theory, digits=1))%")
    
    # Check mass conservation
    inlet_flux = 0.0
    outlet_flux = 0.0
    
    for (f_idx, face) in enumerate(mesh.faces)
        if face.boundary
            patch_name = ""
            for (name, face_ids) in mesh.boundaries
                if f_idx in face_ids
                    patch_name = name
                    break
                end
            end
            
            U_f = U.data[face.owner]
            flux = dot(U_f, face.normal) * face.area
            
            if patch_name == "inlet"
                inlet_flux += flux
            elseif patch_name == "outlet"
                outlet_flux += flux
            end
        end
    end
    
    println("\nMass conservation:")
    println("  Inlet flux:  $(round(-inlet_flux, digits=6)) m³/s")  # Negative due to normal
    println("  Outlet flux: $(round(outlet_flux, digits=6)) m³/s")
    println("  Error: $(round(abs(outlet_flux + inlet_flux), digits=8)) m³/s")
    
    return (centerline_x, centerline_u, outlet_y, outlet_u, u_theory)
end

# Main execution
function run_channel_flow_test()
    println("🌊 2D Channel Flow Test")
    println("=" ^ 50)
    
    # Create mesh
    mesh = create_2d_channel_mesh(40, 20)
    println("✅ Created mesh: $(length(mesh.cells)) cells")
    
    # Initialize fields
    U, p = setup_channel_flow_fields(mesh)
    println("✅ Initialized fields")
    
    # Solve
    nu = 0.01  # Kinematic viscosity
    residuals = solve_channel_flow_simple(mesh, U, p, nu, 200)
    
    # Analyze results
    results = analyze_results(mesh, U, p)
    
    println("\n✅ Channel flow test complete!")
    
    return mesh, U, p, residuals, results
end

if abspath(PROGRAM_FILE) == @__FILE__
    mesh, U, p, residuals, results = run_channel_flow_test()
end