# MeDuSA 2.0.0

## Major Improvements

### Core Engine & Performance
- Replaced the legacy global-state C++ AI-REML solver (`src/REML.cpp`, `src/MLM.h`, `src/INV.hpp`) with a thread-safe, zero-global-state **Error-Contrast Spectral 1D Profiled REML** engine (`src/spectral_reml.cpp`). Uses column-equilibrated rank-revealing pivoted QR for fixed effects `X`, scale-free eigenvalue normalization, dynamic upper-bracket expansion beyond η = 40 on the logit variance-fraction scale, explicit boundary checks (h² = 0 and finite h² = 1), exact-fit `y ∈ col(X)` handling, and `singular_unbounded` safeguards.
- Precomputes the `G × G` random-effect covariance `A` and its eigendecomposition once across all bulk samples instead of rebuilding dense `c × c` matrices per bulk sample.
- Implemented adaptive low-rank **Chebyshev-Nyström + Woodbury** CAR covariance evaluation with exact zero-diagonal degree handling (`h_i = rowSums(Q^2)`) and automatic exact dense fallback for narrow `car_bw` (diagonal error > 1e-3 with ≤ 1,500 cells in 1D; > 1e-2 with ≤ 4,000 cells in multi-D).
- Vectorized Frisch-Waugh-Lovell GLS in error-contrast space with explicit state identifiability checks (`NA` for `e_m ∈ col(X)`) and conditional plug-in standard errors (`raw_se`, `cell_state_se`).
- Added `-DEIGEN_DONT_PARALLELIZE` in `src/Makevars` / `src/Makevars.win` to prevent Eigen thread oversubscription under multicore workers.

### Statistical Modeling & Multi-Dimensional Extension
- Added linearity-preserving working **gene heteroscedasticity weighting** (`geneWeight = c("sqrt", "none", "mean", "sd")`, default `"sqrt"`).
- Set **REML-Calibrated Non-Negative Henderson GP-MAP+ (`model = "gp_map"`)** as the default v2.0 deconvolution model (with linear `model = "gp_blup"` and `model = "lmm_gls"` retained as options), with Exponential (`"exp"`), Matérn-3/2 (`"matern32"`), RBF (`"rbf"`), and guaranteed-PSD graph **Diffusion** (`"diffusion"`) kernels, sharing one exact PSD effective prior `K_eff` across REML, BLUP, and MAP, exact zero-signal boundary coherence (`w = 0`, `se = 0` at `c_w = 0`), noiseless boundary handling, positive-gain `deshrink`, and explicit `raw_se` vs post-processed `cell_state_se` provenance.
- Generalized `MeDuSA()` from 1D trajectories to **branching single-cell manifolds and `stateCol`-only discrete/graph inputs** via `coords`, `stateCol`, `distMatrix`, and `distMetric = c("euclidean", "geodesic")`.

### Marker Selection, Calibrated Inference & Seurat v5 / v6 Compatibility
- Fixed `MK_wilcox()` inverted `if/else` filter logic, `drop = FALSE` crash, full-library log-normalization before feature subsetting, Seurat v4 `mean.fxn`, depth-invariant peak-bin assignment, and small-bin merge naming.
- Separated penalized `mgcv::gam` (`method = "gam"`) and fast chunked natural cubic spline F-test (`method = "spline"`), fixed bare `offset(off)` full-library log exposure for Poisson/NB GAMs and count `tradeSeq` (with Gaussian log-norm zero-offset dispatch), BH FDR, and multi-D `coords`/`stateCol` support.
- Fixed `fractional = TRUE` normalization (`normMethod = c("truncate", "shift_neg", "orig")`, `zeroPolicy = c("na", "uniform", "zero")`), `smooth_abundance()` per-row NA propagation, and single-sample bulk handling.
- Rebuilt `MANOVA_Pro()` with centered kernel eigenbases (`H K H`) retaining complete tied eigenspaces for state-order invariance, label-independent scale-invariant SVD rank reduction, direct orthonormal Pillai-trace F evaluation (exact under perfect separation), strict unique-name alignment for `condition`/`blocks`, independent local Fisher-Yates RNG isolating caller RNG and Box-Muller state, sample-label permutation (`perm_method = "sample"`, default, with optional `blocks`), and exact-operator gene-matching permutation (`perm_method = "gene"`).
- Upgraded `MeDuSA_VarExplain()` with unit-invariant column scaling, rank-1 single-cell support, collinearity detection against fixed effects `X`, **finite-sample Crainiceanu-Ruppert (2004) spectral RLRT simulation** (`Pval_RLRT`), and scale-invariant 2x2 REML Fisher-information Wald statistics.
- Added full **Seurat v3-v6 (`Assay`, `Assay5`, `Assay5T`)** compatibility including cell-first split-layer name alignment without `JoinLayers()`, `BPCells` `IterableMatrix` and `DelayedArray` support, removed tracked compiled binaries from `src/`, cleaned `DESCRIPTION`/`NAMESPACE`/`.Rbuildignore`, and added comprehensive `testthat` suites (`273` assertions).
- Replaced v1.0 wildcard `exportPattern` with explicit public API exports (`MeDuSA`, `MeDuSA_marker`, `Partition_cell_trajectory`, `MANOVA_Pro`, `MeDuSA_VarExplain`, `MeDuSA_Object`, plus compatibility wrappers `Decov` and `reml`); internal helpers such as `MK_gam` are invoked through `MeDuSA_marker()`.
