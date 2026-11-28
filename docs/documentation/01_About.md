---
layout: page
title: About
---

MeDuSA v2.0
-------------------
**MeDuSA v2.0** builds on the same single-cell linear mixed model (LMM) concept as v1.0 by modeling individual reference cells as random effects to account for cell-to-cell heterogeneity. Instead of bin-by-bin fitting with manual LOESS smoothing, v2.0 estimates all cell states jointly with a non-negative Gaussian Process mixed model (`model = "gp_map"`, default) that learns trajectory smoothness automatically from the data. Backed by a 15–60× faster thread-safe `RcppEigen` C++ engine, v2.0 also adds branching multi-dimensional trajectory support (`coords`, `stateCol`, `distMatrix`), full Seurat v3-v6 compatibility, permutation-calibrated `MANOVA_Pro()`, and finite-sample RLRT p-values in `MeDuSA_VarExplain()`.


Cite `MeDuSA`
-------------------
Song, L., Sun, X., Qi, T. et al. Mixed model-based deconvolution of cell-state abundances (MeDuSA) along a one-dimensional trajectory. *Nat Comput Sci* **3**, 630–643 (2023). https://doi.org/10.1038/s43588-023-00487-2


Contact
-------------------
If you have any questions about MeDuSA, please open a GitHub [issue](https://github.com/JianYang-Lab/MeDuSA/issues) or contact Liyang Song (`songliyang@westlake.edu.cn`).

Our group
-------------------
[YangLab](https://yanglab.westlake.edu.cn/)
![YangLab](YangLab.png)


Parameters of `MeDuSA`
-------------------

#### Core Inputs
- `bulk`: A numeric matrix (or `data.frame`) of bulk RNA-seq expression (genes × samples). Supports both single-sample and multi-sample cohorts.
- `sce`: A `Seurat` object (v3, v4, v5, or v6) of the reference scRNA-seq data. `sce@meta.data` must include `cell_type`, and `cell_trajectory` for 1D pseudotime mode (unless `coords` or `stateCol` is provided).
- `select.ct`: Character scalar specifying the focal cell type in `sce$cell_type`.
- `resolution`: Integer number of cell-state bins / metacells along the trajectory or manifold (default `50`).
- `fixCov`: Optional numeric matrix (genes × covariates) of fixed-effect covariates (e.g., mean expression profiles of other cell types; default `NULL`).
- `adj`: Logical; if `TRUE`, automatically includes other cell types in `sce` (or user-supplied `fixCov`) as fixed-effect covariates (default `FALSE`).

#### Deconvolution Model & Correlation Structure (v2.0)
- `model`: Deconvolution estimator: `"gp_map"` (v2.0 default; REML-calibrated non-negative two-component GP-LMM), `"gp_blup"` (linear GP posterior mean with conditional SEs), or `"lmm_gls"` (marginal FWL-GLS per cell state, matching the v1.0 formulation).
- `kernel`: Prior covariance kernel over cell states for GP models: `"exp"` (default, exponential / Matérn-1/2), `"matern32"` (Matérn-3/2), `"rbf"` (Gaussian RBF), or `"diffusion"` (guaranteed-PSD graph diffusion kernel).
- `ell_grid`: Numeric vector of candidate kernel lengthscales searched via profiled REML (default `c(0.06, 0.12, 0.22, 0.40)`).
- `alpha_het_grid`: Numeric vector of candidate within-state heterogeneity ratios searched via profiled REML (default `c(0.0, 0.05, 0.25, 1.0, 4.0)`).
- `geneWeight`: Gene heteroscedasticity weighting scheme: `"sqrt"` (default, variance-mean stabilized), `"none"`, `"mean"`, or `"sd"`.
- `densityBalance`: Optional reference cell-density reweighting across bins (`"none"`, `"sqrt"`, `"inverse"`; default `"none"`).
- `deshrink`: Logical; whether to apply positive-gain deshrinkage to GP estimates (default `FALSE`).
- `CAR`: Logical; for `model = "lmm_gls"`, whether to model cell-to-cell trajectory correlation via Conditional Autoregressive (CAR) covariance with adaptive Chebyshev-Nyström Woodbury acceleration (default `FALSE`).
- `phi`: Numeric vector of candidate CAR correlation parameters (default `seq(0.1, 0.9, by = 0.1)`).
- `car_bw`, `car_zero_diag`: CAR bandwidth and zero-diagonal option (defaults `1.0` and `FALSE`).

#### Marker Selection
- `markerGene`: Optional character vector of signature genes. If `NULL` (default), MeDuSA calls `MeDuSA_marker()`.
- `method`: Marker selection method when `markerGene = NULL`: `"wilcox"` (default), `"gam"` (penalized `mgcv::gam`), `"spline"` (fast natural cubic spline F-test), or `"tradeSeq"`.
- `geneNumber`: Target number of marker genes (default `200`).
- `nbins`: Number of trajectory intervals used to balance marker selection across cell states (default `10`).
- `knots`: Number of basis knots for `"gam"` / `"spline"` / `"tradeSeq"` (default `10`).
- `family`: Distribution family for `"gam"` (default `"gaussian"`; count families such as `"poisson"` or `"nb"` automatically apply full-library log exposure offsets).

#### Branching / Multi-Dimensional Single-Cell Manifolds
- `coords`: Optional numeric matrix (cells × d) of multi-dimensional single-cell coordinates (e.g., UMAP, diffusion map) for branching trajectory deconvolution.
- `stateCol`: Optional metadata column in `sce@meta.data` specifying pre-defined discrete cell states or clusters.
- `distMatrix`: Optional pairwise state distance matrix for graph-based deconvolution.
- `distMetric`: Distance metric for `coords`: `"euclidean"` (default) or `"geodesic"` (kNN shortest-path distance for branching trajectories).

#### Post-Processing, Seurat v5/v6 & Runtime
- `smooth`: Logical or `NULL` (default). When `NULL`, defaults to `FALSE` for `"gp_map"` / `"gp_blup"` (smoothness is already calibrated by REML) and `TRUE` for `"lmm_gls"`.
- `smoothMethod`, `span`, `neighbor`: Optional post-hoc smoothing method (`"loess"`, `"neighbor"`, `"kernel"`), LOESS span (`0.35`), and neighbor count (`5`).
- `fractional`: Logical; normalize estimated cell-state abundances to fractions summing to 1 per sample (default `FALSE`).
- `normMethod`: Non-negativity normalization rule when `fractional = TRUE`: `"truncate"` (default), `"shift_neg"`, or `"orig"`.
- `zeroPolicy`: Behavior for all-zero / strictly negative columns under `fractional = TRUE`: `"na"` (default), `"uniform"`, or `"zero"`.
- `assay`, `layer`: Seurat assay and layer name (default `NULL` for default assay, `layer = "counts"`). Works seamlessly with Seurat v3/v4 and Seurat v5/v6 `Assay5` (including split layers).
- `ncpu`: Number of CPU cores for parallel execution (default `1`).
- `verbose`: Logical; print progress messages (default `TRUE`).
