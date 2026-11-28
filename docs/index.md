---
layout: full
homepage: true
disable_anchors: true

---
## MeDuSA
![MeDuSA Overview](Overview2.jpg)

### Introduction
**MeDuSA** estimates fine-resolution `cell-state abundance` in bulk RNA-seq data using a single-cell RNA-seq (scRNA-seq) reference, supporting both linear 1D pseudotime trajectories and branching multi-dimensional embeddings.

**MeDuSA v2.0** brings major improvements in accuracy, speed, and ease of use:
- **Same single-cell LMM core, upgraded to joint estimation (`model = "gp_map"`)**: Like v1.0, MeDuSA v2.0 models individual reference cells as random effects to account for cell-to-cell heterogeneity. Instead of fitting one bin at a time with manual LOESS smoothing, it estimates all states **jointly** under a non-negative Gaussian Process prior, learning smoothness automatically for much higher accuracy on real, noisy, and cross-platform bulk data.
- **15–60× faster & thread-safe**: Powered by a rebuilt, thread-safe `RcppEigen` C++ solver that finishes in seconds and scales cleanly across CPU cores.
- **Branching trajectories & Seurat v3-v6 support**: Supports 2D/multi-D manifolds (`coords`, `stateCol`, `distMatrix`) and works directly with Seurat v3, v4, v5, and v6 (including split `Assay5` layers without `JoinLayers()`), `BPCells`, and `DelayedArray`.
- **More reliable downstream tests**: Sample-label permutation testing in `MANOVA_Pro()` (with optional donor/batch `blocks`) and finite-sample RLRT p-values in `MeDuSA_VarExplain()`.

### Benchmark (Single-Cell Pseudotime)
![MeDuSA v2.0 Benchmark](Benchmark_v2.png)

*Head-to-head single-cell pseudotime deconvolution benchmark (50-bin trajectories) comparing **MeDuSA v2.0** (`model = "gp_map"`) against MeDuSA v1.0, InstaPrism (fast BayesPrism), CIBERSORT (ν-SVR), and MuSiC across (**a**) 4 real paired bulk + scRNA-seq datasets, (**b**) 2 multi-donor real bulk leave-one-donor-out CV datasets, (**c**) 4 cross-platform 10x Chromium ↔ Smart-seq2 transfers, (**d**) 17 CytoTRACE trajectories (50/50 held-out cells, clean and noisy σ = 0.35), and (**e**) mean accuracy versus total single-core runtime across all 42 paired/transfer/simulation tasks. Error bars in **a–c** denote 95% cluster bootstrap confidence intervals (*B* = 2,000; see [Benchmark Tutorial](documentation/06_Benchmark.html)).*

### Installation
* [Installation Guide](documentation/02_installation.html)

### Example Analysis
* [hPSC Differentiation Trajectory](documentation/05_hPSC_Example.html)
* [Human Monocytes Trajectory](documentation/04_Mon_Example.html)
* [Python / Scanpy Workflow (v2.0)](documentation/08_Python_Scanpy.html)
* [Single-Cell Pseudotime Benchmark (v2.0)](documentation/06_Benchmark.html)
* [Release Notes & News](documentation/07_News.html)
