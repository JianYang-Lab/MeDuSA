# MeDuSA: Mixed Model-Based Deconvolution of Cell-State Abundances

## Overview
![Overview](docs/Overview2.jpg)

**MeDuSA** estimates fine-resolution cell-state abundances in bulk RNA-seq data using a single-cell RNA-seq (scRNA-seq) reference. It works along both:
- **Linear trajectories** (1D pseudotime from Slingshot, CytoTRACE, Monocle3, or scVelo), and
- **Branching trajectories** (2D/multi-dimensional embeddings such as UMAP, diffusion maps, or cell-state graphs).

### What's New in MeDuSA v2.0
- **Same single-cell LMM core, upgraded to joint estimation (`model = "gp_map"`)**: Like v1.0, MeDuSA v2.0 models individual reference cells as random effects to account for cell-to-cell heterogeneity. Instead of fitting one state at a time with manual LOESS smoothing, it estimates all states **jointly** under a non-negative Gaussian Process prior, learning smoothness automatically for much higher accuracy. Legacy `"lmm_gls"` and `"gp_blup"` modes remain available.
- **15–60× faster & thread-safe**: Rebuilt with a fast, thread-safe `RcppEigen` C++ solver that finishes in seconds rather than minutes and scales cleanly across multiple cores (`ncpu`).
- **Branching & multi-dimensional trajectories**: Go beyond 1D pseudotime by passing 2D/multi-D coordinates (`coords`, with `"geodesic"` or `"euclidean"` distance), discrete states (`stateCol`), or custom state graphs (`distMatrix`).
- **More reliable downstream tests**: `MANOVA_Pro()` now uses sample-label permutation testing by default (with optional donor/batch `blocks`), and `MeDuSA_VarExplain()` adds finite-sample RLRT p-values.
- **Seamless Seurat v3-v6 support**: Works directly with `Assay`, `Assay5` (including split layers without calling `JoinLayers()`), `BPCells`, and `DelayedArray`.
- **Native Python / Scanpy support**: Full Python v2.0 implementation (`python/`, zero R dependency) built on `scanpy`, `anndata`, `numpy`, and `scipy` with numerical parity to the R/C++ engine.

## Benchmark (Single-Cell Pseudotime)
![MeDuSA v2.0 Benchmark](docs/Benchmark_v2.png)

*Head-to-head single-cell pseudotime deconvolution benchmark (50-bin trajectories) comparing **MeDuSA v2.0** (`model = "gp_map"`) against MeDuSA v1.0, InstaPrism (fast BayesPrism), CIBERSORT ($\nu$-SVR), and MuSiC across (**a**) 4 real paired bulk + scRNA-seq datasets, (**b**) 2 multi-donor real bulk leave-one-donor-out CV datasets, (**c**) 4 cross-platform 10x Chromium $\leftrightarrow$ Smart-seq2 transfers, (**d**) 17 CytoTRACE trajectories (50/50 held-out reference cells, clean and noisy $\sigma = 0.35$), and (**e**) mean accuracy versus total single-core runtime across all 42 paired/transfer/simulation tasks (Suites 1, 3, 4, and 5). Error bars in **a–c** denote 95% cluster bootstrap confidence intervals ($B = 2{,}000$; see [Benchmark Datasets](#benchmark-datasets) below and the [Benchmark Tutorial](https://jianyang-lab.github.io/MeDuSA/documentation/06_Benchmark.html)).*

## Installation

### R (Seurat v3-v6)
```r
if (!requireNamespace("devtools", quietly = TRUE)) {
  install.packages("devtools")
}
devtools::install_github("JianYang-Lab/MeDuSA", build_vignettes = FALSE)
```

### Python (Scanpy / AnnData)
```bash
pip install "git+https://github.com/JianYang-Lab/MeDuSA.git#subdirectory=python"
```

## Quick Start

### 1. Classic 1D Trajectory Deconvolution
```r
library(MeDuSA)

# MeDuSA v2.0 default (automatic smoothness, no manual tuning needed)
res_gp <- MeDuSA(
  bulk = bulk, sce = sce, select.ct = "mon",
  resolution = 50, fractional = TRUE
)

# Estimated cell-state abundance along the 1D trajectory
ab <- res_gp@Estimation$cell_state_abundance
```

### 2. Branching Single-Cell Trajectories
```r
# Branching 2D manifold with geodesic (kNN shortest-path) distance
res_branch <- MeDuSA(
  bulk = bulk, sce = sce, select.ct = "Tcell",
  coords = Seurat::Embeddings(sce, "umap"),
  distMetric = "geodesic",
  resolution = 50, model = "gp_map", kernel = "exp",
  fractional = TRUE
)
```

### 3. Calibrated Group Testing & Variance Explained
```r
# Sample-label permutation-calibrated MANOVA-PRo (with optional donor/batch blocks)
stat <- MANOVA_Pro(
  res_gp, degree = 3, condition = group_labels,
  perm_method = "sample", n_perm = 1000
)

# Variance-explained test (pass independent markerGene for valid null p-values)
res_ve <- MeDuSA(bulk = bulk, sce = sce, select.ct = "mon", markerGene = indep_markers, resolution = 50)
res_ve <- MeDuSA_VarExplain(res_ve, test = "rlrt", n_rlrt_sim = 2000)
```

### 4. Python / Scanpy Quick Start
```python
import medusa as md

# adata: Scanpy AnnData (cells x genes); bulk: DataFrame (genes x samples) or AnnData (samples x genes)
res = md.medusa(
    bulk=bulk, adata=adata, select_ct="mon",
    trajectory_col="dpt_pseudotime", resolution=50, fractional=True,
)
ab = res.abundance  # states x samples DataFrame
```

For detailed walkthroughs, see the [R and Python/Scanpy tutorials](https://jianyang-lab.github.io/MeDuSA/) (and the dedicated [Python / Scanpy guide](https://jianyang-lab.github.io/MeDuSA/documentation/08_Python_Scanpy.html)).

## Upgrading from MeDuSA 1.x

MeDuSA 2.0 keeps the same core `MeDuSA()` interface and single-cell LMM foundation while upgrading the default estimator and downstream tests:

| Area | MeDuSA 1.x | MeDuSA 2.0 (default) |
| :--- | :--- | :--- |
| Default estimator | Bin-by-bin marginal LMM + manual LOESS (`span = 0.35`) | Joint non-negative GP-LMM (`model = "gp_map"`), automatic smoothness |
| Gene weighting | Unweighted (`geneWeight = "none"`) | Variance-mean weighted (`geneWeight = "sqrt"`) |
| `MANOVA_Pro()` | Gene-level permutation (`perm_method = "gene"`) | Sample-label permutation (`perm_method = "sample"`, optional `blocks`) |
| `MeDuSA_VarExplain()` | Asymptotic LRT | Finite-sample spectral RLRT (`test = "rlrt"`) |
| Seurat support | Seurat v3 / v4 | Seurat v3-v6 (`Assay5`, split layers, `BPCells`, `DelayedArray`) |

To reproduce v1.0-style marginal estimation inside MeDuSA 2.0, pass `model = "lmm_gls", smooth = TRUE, span = 0.35`.

MeDuSA 1.x remains available on the [`1.x` branch](https://github.com/JianYang-Lab/MeDuSA/tree/1.x) (and tag [`v1.0.0`](https://github.com/JianYang-Lab/MeDuSA/releases/tag/v1.0.0)) for reproducing existing analyses:
```r
devtools::install_github("JianYang-Lab/MeDuSA@1.x", build_vignettes = FALSE)
```

For full release notes, see [NEWS.md](https://github.com/JianYang-Lab/MeDuSA/blob/master/NEWS.md).

## Citation
Song, L., Sun, X., Qi, T. et al. Mixed model-based deconvolution of cell-state abundances (MeDuSA) along a one-dimensional trajectory. *Nat Comput Sci* **3**, 630–643 (2023). https://doi.org/10.1038/s43588-023-00487-2

## Contact
Please open an issue on GitHub or contact Liyang Song (`songliyang@westlake.edu.cn`).

## Benchmark Datasets

### 1. Real Paired Bulk + scRNA-seq & Leave-One-Donor-Out CV (Panels a–b)

| Dataset | Tissue / Lineage | Bulk Samples | Evaluation Mode | Source / Accession |
| :--- | :--- | :---: | :--- | :--- |
| `hPSC` | Human pluripotent stem cells | 6 (`H1`, `H9`, `DEC`, `EC`, `HFF`, `NPC`) | Shared reference | `GSE75748` (Chu et al., *Genome Biol.* 2016) |
| `Embryo` | Human embryonic differentiation time-course | 5 (`12h`–`96h`) | Shared reference | `GSE75748` (Chu et al., *Genome Biol.* 2016) |
| `Monocytes` | Human bone marrow monocytes | 8 donors | Shared reference & LODO CV | Bulk `GSE120444`, scRNA-seq `GSE120221` (Oetjen et al., *JCI Insight* 2018) |
| `Esophagus` | Human esophageal epithelium | 15 (5 donors × 3 timepoints) | Shared reference & LODO CV | `PRJEB31843` (Madissoon et al., *Genome Biol.* 2019) |

### 2. Cross-Platform Single-Cell Pseudotime Transfer (Panel c)

| Tissue | Transfers (20 pseudo-bulk samples each) | Reference / Target Datasets | Source |
| :--- | :--- | :--- | :--- |
| Bone Marrow | `10x → Smart-seq2`, `Smart-seq2 → 10x` | `Bone_marrow_10x`, `Bone_marrow_smartseq2` | Tabula Muris via CytoTRACE (Gulati et al., *Science* 2020) |
| Intestine | `10x → Smart-seq2`, `Smart-seq2 → 10x` | `GSE92332_Intestine` (10x), `Whole_intestine_smartseq2` | CytoTRACE benchmark portal (Gulati et al., *Science* 2020) |

### 3. 17 Diverse CytoTRACE Single-Cell Pseudotime Datasets (Panel d)
Curated from the [CytoTRACE benchmark portal](https://cytotrace.stanford.edu/) (Gulati et al., *Science* 2020; 50/50 held-out reference vs. pseudo-bulk cells; 10 paired pseudo-bulk samples × 1,000 cells per dataset under clean and noisy $\sigma = 0.35$ regimes):
`Bone_marrow_10x`, `Bone_marrow_smartseq2`, `Ciliated_neurons_celegans`, `GSE107122_Neural_stem_cell`, `GSE107910_Thymus`, `GSE75330_Oligodendrocyte`, `GSE75748_hESC`, `GSE86146_Germ_Cell`, `GSE92332_Intestine`, `GSE95753_Dentate_gyrus`, `GSE97391_Direct_in_vitro_neuron`, `GSE97391_Standard_in_vitro_neuron`, `Hypodermis_and_seam_celegans`, `IPSC`, `Muscle_and_mesoderm_celegans`, `Whole_intestine_smartseq2`, and `Zebrafish`.
