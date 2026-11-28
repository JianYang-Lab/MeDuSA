# MeDuSA (Python / Scanpy)

Native Python implementation of **MeDuSA v2.0** built directly on `scanpy`, `anndata`, `numpy`, and `scipy` (no R dependency), with numerical parity to the R/C++ v2.0 engine.

## Installation

```bash
pip install "git+https://github.com/JianYang-Lab/MeDuSA.git#subdirectory=python"
```

For plotting helpers (`medusa.plotting`), install with `[plot]`:

```bash
pip install "medusa-deconv[plot] @ git+https://github.com/JianYang-Lab/MeDuSA.git#subdirectory=python"
```

## Quick Start

### 1. Classic 1D Pseudotime Deconvolution (Scanpy `AnnData`)

Pass linear-scale normalized expression (e.g., CP10K in `adata.layers["cp10k"]` or `adata.X`, rather than `log1p`-transformed values) for both the single-cell reference and bulk RNA-seq:

```python
import pandas as pd
import scanpy as sc
import medusa as md

adata = sc.read_h5ad("reference.h5ad")     # cells x genes, with linear layer="cp10k" and obs["dpt_pseudotime"]
bulk = pd.read_csv("bulk.tsv", sep="\t", index_col=0)  # genes x samples (or AnnData: samples x genes)

res = md.medusa(
    bulk=bulk,
    adata=adata,
    select_ct="mon",
    trajectory_col="dpt_pseudotime",
    layer="cp10k",
    resolution=50,
    fractional=True,
)

# Estimated abundances (states x samples)
ab = res.abundance

# Export results as AnnData (samples x states) or attach to a bulk AnnData
ab_adata = res.to_anndata()
```

### 2. Branching / Multi-Dimensional Trajectories

```python
res_branch = md.medusa(
    bulk=bulk,
    adata=adata,
    select_ct="Tcell",
    obsm_key="X_umap",
    dist_metric="geodesic",
    layer="cp10k",
    resolution=50,
    model="gp_map",
    kernel="exp",
    fractional=True,
)
```

### 3. Calibrated Group Testing & Variance Explained

```python
# Sample-label permutation MANOVA-PRo (with optional donor/batch blocks)
stat = md.manova_pro(
    res,
    degree=3,
    condition=group_labels,
    perm_method="sample",
    n_perm=1000,
)

# Finite-sample spectral RLRT (pass independent marker_genes for valid null p-values)
res_ve = md.medusa(
    bulk=bulk,
    adata=adata,
    select_ct="mon",
    trajectory_col="dpt_pseudotime",
    marker_genes=indep_markers,
    layer="cp10k",
    resolution=50,
)
res_ve = md.medusa_var_explain(res_ve, test="rlrt", n_rlrt_sim=2000)
```
