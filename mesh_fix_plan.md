# Comprehensive Mesh Fix Plan

## Overview
The root cause of issues in both FVM and FVC is **incorrect face normal orientations** in the mesh generation. This affects:
- FVC: Gradient/Laplacian accuracy 
- FVM: Matrix symmetry and conservation properties

## Step-by-Step Implementation Plan

### Phase 1: Create Consistent Mesh Module ✅
1. **New module**: `src/Utilities/ConsistentMesh.jl`
   - Ensures face normals ALWAYS point from owner → neighbor
   - Guarantees owner < neighbor for all internal faces
   - Validates conservation properties
   - Single source of truth for mesh generation

### Phase 2: Mesh Validation Tools ✅
2. **Validation module**: `src/Utilities/MeshValidation.jl`
   - Check face orientation consistency
   - Verify conservation (∑Sf = 0 for internal faces)
   - Validate owner < neighbor ordering
   - Check boundary patch assignments
   - Matrix assembly checks for FVM

### Phase 3: Update Core Modules ✅
3. **Update BlockMesh.jl**
   - Use ConsistentMesh for all mesh generation
   - Remove old mesh generation code
   
4. **Update FVC operators**
   - Ensure they use validated mesh
   - Remove workarounds for mesh issues
   
5. **Update FVM operators**
   - Fix matrix assembly with correct face orientations
   - Ensure symmetry and conservation

### Phase 4: Testing Framework ✅
6. **Create test suite**: `test/mesh/test_consistent_mesh.jl`
   - Test conservation properties
   - Test face orientations
   - Test FVC operators (gradient, divergence, laplacian)
   - Test FVM matrix properties
   
7. **Integration tests**
   - Verify FVC accuracy on standard test functions
   - Verify FVM convergence and accuracy
   - Test on multiple mesh sizes (2×2×2, 3×3×3, 4×4×4)

### Phase 5: Cleanup ✅
8. **Delete outdated files**
   - Remove temporary test scripts
   - Remove debugging files
   - Clean up duplicate implementations

## Implementation Order
1. First: ConsistentMesh module (foundation)
2. Second: MeshValidation module (verification)
3. Third: Update BlockMesh to use ConsistentMesh
4. Fourth: Fix FVC operators
5. Fifth: Fix FVM operators
6. Finally: Comprehensive testing

## Success Criteria
- ✅ Face normals consistently point from owner → neighbor
- ✅ Conservation satisfied: ∑(Sf) = 0 for internal faces
- ✅ FVC gradient: exact for linear functions
- ✅ FVC laplacian: exact value of 2.0 for φ=x²
- ✅ FVM matrix: symmetric, diagonally dominant
- ✅ All tests pass on 2×2×2, 3×3×3, and larger meshes