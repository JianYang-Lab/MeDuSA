---
layout: page
title: News

---

#### We will report major updates and new releases of MeDuSA on this page.

## MeDuSA v2.0.0
We are pleased to release **MeDuSA v2.0.0**, a major upgrade for accuracy, speed, and usability in single-cell pseudotime deconvolution:

- **Same single-cell LMM core, upgraded to joint estimation (`model = "gp_map"`, new default)**: Continues to model individual reference cells as random effects to account for cell-to-cell heterogeneity, while estimating all cell states jointly under a non-negative Gaussian Process prior and learning trajectory smoothness automatically without manual LOESS tuning.
- **15–60× faster, thread-safe C++ solver**: Rebuilt in `RcppEigen` to run in seconds and scale cleanly across multiple CPU cores (`ncpu`).
- **Seamless Seurat v3-v6 support**: Works natively with `Assay`, `Assay5` (including split layers without calling `JoinLayers()`), `BPCells`, and `DelayedArray`.
- **More reliable downstream tests**: Sample-label permutation testing in `MANOVA_Pro()` (with optional donor/batch `blocks`) and finite-sample RLRT p-values in `MeDuSA_VarExplain()`.
- **Branching single-cell trajectories**: Extends `MeDuSA()` beyond 1D pseudotime to 2D/multi-dimensional embeddings (`coords`, `"geodesic"` / `"euclidean"`) and custom state graphs (`stateCol`, `distMatrix`).
- **Native Python / Scanpy package (`python/`)**: Full v2.0 implementation built on `scanpy` and `anndata` (zero R dependency, verified to numerical parity against the R/C++ engine).
- **Improved marker selection**: Fixed Wilcoxon edge cases, added a fast natural cubic spline F-test (`method = "spline"`) alongside penalized GAMs (`method = "gam"`), and added library-size offsets for count models.

![MeDuSA v2.0 Benchmark](../Benchmark_v2.png)

### Upgrading from MeDuSA 1.x
To reproduce v1.0-style marginal estimation inside MeDuSA 2.0, pass `model = "lmm_gls", smooth = TRUE, span = 0.35`. The original v1.x source remains maintained on the [`1.x` branch](https://github.com/JianYang-Lab/MeDuSA/tree/1.x) (`devtools::install_github("JianYang-Lab/MeDuSA@1.x", build_vignettes = FALSE)`).

## Update: 2023.5.9
MeDuSA now allows users to leverage [`tradeSeq`](https://github.com/statOmics/tradeSeq) to identify marker genes.
```r
# Please install tradeSeq
BiocManager::install("tradeSeq")
```
