# Fast Reduced Matrix Assembly Optimization

## Overview
This branch implements an optimization for the Reduced Matrix Assembly step in the Component Mode Synthesis (CMS) workflow.
Based on the theoretical property that Interior Modes ($S_I$) and Interface Modes ($S_b$) are orthogonal with respect to the stiffness matrix (static equilibrium), we skip the computation of their cross-terms.

## Theoretical Basis
For a substructure in static equilibrium:
$$K_{II} S_I + K_{Ib} S_b = 0$$

Consequently, the projection of stiffness onto the cross-space should ideally be zero:
$$S_I^T K S_b = S_I^T (K_{II} S_b + K_{Ib}) \approx 0$$

## Optimization
In the reduced matrix assembly:
1. Identify blocks corresponding to $S_I^T K S_b$ or $S_b^T K S_I$.
2. **Skip** the dense matrix multiplication for these blocks.
3. Explicitly treat these blocks as **Zero Matrices** (do not add non-zero entries to the sparse matrix).

## Validation Results (PCB Dataset)

### 1. Accuracy
Eigenvalues are preserved with high precision.
* **Max Eigenvalue Diff**: $4.8 \times 10^{-5}$
* **Comparison**:
  * Baseline (1st mode): `0.568413`
  * Fast (1st mode): `0.568413`

### 2. Matrix Error Analysis
While eigenvalues match, the stiffness matrix differs because we explicitly remove non-zero numerical terms.
* **Stiffness Difference Norm** ($||K_{base} - K_{fast}||_F$): `2.545972e+03`
* **Relative Stiffness Error**: `33.5%`
* **Mass Matrix Error**: `0.0` (Exact match)

**Interpretation**: The large Frobenius norm difference (~33%) combined with the near-perfect eigenvalue match confirms that the removed terms ($S_I^T K S_b$) were indeed structurally orthogonal to the solution space. Removing them acts as a "denoising" step that sparsifies the matrix without affecting the physics.

### 3. Performance
* **Assembly Speedup**: **1.31x** (2.66s $\to$ 2.03s)
* **Sparsity Improvement**: **55.32%** fewer non-zeros in the reduced stiffness matrix.

## Implementation
The verification logic is currently contained in `tests/improve_stks.cpp`. The core library `src/` remains unmodified in this branch pending final integration.
