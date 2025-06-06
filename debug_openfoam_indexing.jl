using CFD
using CFD.Utilities

println("=== Debug OpenFOAM Mesh Indexing ===")

# Load the OpenFOAM mesh
mesh_reader = CFD.Utilities.MeshReader(:openfoam)
mesh_path = "test/of/tut/airFoil2D"
mesh = CFD.Utilities.read_mesh(mesh_reader, mesh_path)

println("Mesh loaded:")
println("- Cells: $(length(mesh.cells))")
println("- Faces: $(length(mesh.faces))")
println("- Nodes: $(length(mesh.nodes))")

# Check face indexing for the first few faces
println("\nFirst 10 faces:")
for i in 1:min(10, length(mesh.faces))
    face = mesh.faces[i]
    println("Face $i: owner=$(face.owner), neighbor=$(face.neighbor), boundary=$(face.boundary)")
end

# Check last few faces
println("\nLast 10 faces:")
start_idx = max(1, length(mesh.faces) - 9)
for i in start_idx:length(mesh.faces)
    face = mesh.faces[i]
    println("Face $i: owner=$(face.owner), neighbor=$(face.neighbor), boundary=$(face.boundary)")
end

# Check owner/neighbor index ranges
owners = [face.owner for face in mesh.faces]
neighbors = [face.neighbor for face in mesh.faces if face.neighbor >= 0]

println("\nIndex ranges:")
println("- Owner indices: min=$(minimum(owners)), max=$(maximum(owners))")
if !isempty(neighbors)
    println("- Neighbor indices: min=$(minimum(neighbors)), max=$(maximum(neighbors))")
else
    println("- No valid neighbor indices found")
end
println("- Cell indices should be 0 to $(length(mesh.cells)-1) (0-based)")

# Check if max indices exceed cell count
max_owner = maximum(owners)
max_neighbor = isempty(neighbors) ? -1 : maximum(neighbors)
max_index = max(max_owner, max_neighbor)

if max_index >= length(mesh.cells)
    println("❌ ERROR: Max index ($max_index) >= number of cells ($(length(mesh.cells)))")
    println("   This will cause BoundsError when converting to 1-based indexing")
else
    println("✅ OK: Max index ($max_index) < number of cells ($(length(mesh.cells)))")
end