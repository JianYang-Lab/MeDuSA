---
layout: page
title: Installation
description: ~
---

`MeDuSA` is implemented as an R package with a compiled `RcppEigen` C++ backend and can be installed directly from GitHub.

### Dependencies
* R version >= 3.6.0
* Core R packages: `Rcpp`, `RcppEigen`, `Matrix`, `SeuratObject`, `Seurat` (v3, v4, v5, or v6), `mgcv`, `splines`, `nnls`, `parallel`, `stats`
* Optional packages: `tradeSeq` (for `method = "tradeSeq"` marker selection), `BPCells` / `DelayedArray` (for on-disk backed count matrices)

#### 1. Installing Dependent Packages
```r
install.packages(c("devtools", "Seurat", "Rcpp", "RcppEigen", "Matrix", "mgcv", "nnls"))

# Optional: only needed if using method = "tradeSeq" in MeDuSA_marker()
# if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
# BiocManager::install("tradeSeq")
```

#### 2. Installing `MeDuSA`
```r
devtools::install_github("JianYang-Lab/MeDuSA", build_vignettes = FALSE)
```

#### 3. Loading Package
```r
library(MeDuSA)
```

#### 4. Documentation
```r
help(MeDuSA)
help(MeDuSA_marker)
help(MANOVA_Pro)
help(MeDuSA_VarExplain)
```

### Python / Scanpy Version
MeDuSA v2.0 also ships a native Python package (Python >= 3.10; built on `scanpy`, `anndata`, `numpy`, and `scipy`, with no R dependency):
```bash
pip install "git+https://github.com/JianYang-Lab/MeDuSA.git#subdirectory=python"
```
See the [Python / Scanpy Workflow](08_Python_Scanpy.html) page for full usage examples.

### Installing MeDuSA 1.x (Legacy)
To reproduce analyses run with the original *Nature Computational Science* (2023) release, install from the [`1.x` branch](https://github.com/JianYang-Lab/MeDuSA/tree/1.x) or tag `v1.0.0`:
```r
devtools::install_github("JianYang-Lab/MeDuSA@1.x", build_vignettes = FALSE)
```
