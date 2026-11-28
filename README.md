# MeDuSA: Mixed Model-Based Deconvolution of Cell-State Abundances

**[Tutorials & Documentation](https://jianyang-lab.github.io/MeDuSA/)** · **[R Walkthroughs](https://jianyang-lab.github.io/MeDuSA/documentation/04_Mon_Example.html)** · **[Python / Scanpy Guide](https://jianyang-lab.github.io/MeDuSA/documentation/08_Python_Scanpy.html)** · **[Benchmark](https://jianyang-lab.github.io/MeDuSA/documentation/06_Benchmark.html)** · **[Release Notes](https://github.com/JianYang-Lab/MeDuSA/blob/master/NEWS.md)** · **[Paper (*Nat Comput Sci*, 2023)](https://doi.org/10.1038/s43588-023-00487-2)**

---

## Overview

![Overview](docs/Overview2.jpg)

**MeDuSA** estimates fine-resolution cell-state abundances in bulk RNA-seq data using a single-cell RNA-seq (scRNA-seq) reference. It supports both:
- **Linear trajectories**: 1D pseudotime from Slingshot, CytoTRACE, Monocle3, Diffusion Pseudotime (DPT), or scVelo.
- **Branching trajectories**: 2D or multi-dimensional embeddings (UMAP, diffusion maps) and discrete cell-state graphs.

### What's New in MeDuSA v2.0

- **Same single-cell LMM core, upgraded to joint estimation (`model = "gp_map"`)**: Like v1.0, MeDuSA v2.0 models individual reference cells as random effects to account for cell-to-cell heterogeneity. Instead of fitting one state at a time with manual LOESS smoothing, it estimates all states **jointly** under a non-negative Gaussian Process prior, learning smoothness automatically for substantially higher accuracy. Legacy `"lmm_gls"` and `"gp_blup"` modes remain available.
- **15–60× faster & thread-safe**: Rebuilt with a thread-safe `RcppEigen` C++ solver that finishes in seconds rather than minutes and scales cleanly across multiple CPU cores (`ncpu`).
- **Branching & multi-dimensional trajectories**: Extend beyond 1D pseudotime using 2D/multi-D coordinates (`coords`, with `"geodesic"` or `"euclidean"` distance), discrete states (`stateCol`), or custom state graphs (`distMatrix`).
- **Calibrated downstream tests**: `MANOVA_Pro()` uses sample-label permutation testing by default (with optional donor/batch `blocks`), and `MeDuSA_VarExplain()` adds finite-sample spectral RLRT p-values.
- **Seamless Seurat v3-v6 support**: Works directly with `Assay`, `Assay5` (including split layers without calling `JoinLayers()`), `BPCells`, and `DelayedArray`.
- **Native Python / Scanpy package**: Full Python v2.0 implementation (`python/`, zero R dependency) built on `scanpy`, `anndata`, `numpy`, and `scipy` with numerical parity to the R/C++ engine.

---

## Tutorials & Documentation

Full tutorials, parameter documentation, and example datasets are hosted on the **[MeDuSA Documentation Site](https://jianyang-lab.github.io/MeDuSA/)**:

| Topic | Tutorial Page |
| :--- | :--- |
| Overview & Parameters | [About & Full Parameter Reference](https://jianyang-lab.github.io/MeDuSA/documentation/01_About.html) |
| Installation | [R (Seurat v3-v6) & Python Installation](https://jianyang-lab.github.io/MeDuSA/documentation/02_installation.html) |
| Example Data | [Download Processed & Raw Datasets](https://jianyang-lab.github.io/MeDuSA/documentation/03_data.html) |
| R Tutorial 1 | [hPSC Differentiation Trajectory](https://jianyang-lab.github.io/MeDuSA/documentation/05_hPSC_Example.html) |
| R Tutorial 2 | [Human Monocytes Trajectory & Downstream Inference](https://jianyang-lab.github.io/MeDuSA/documentation/04_Mon_Example.html) |
| Python / Scanpy Tutorial | [Native Python / AnnData Workflow (v2.0)](https://jianyang-lab.github.io/MeDuSA/documentation/08_Python_Scanpy.html) |
| Benchmark (v2.0) | [Single-Cell Pseudotime Benchmark Details](https://jianyang-lab.github.io/MeDuSA/documentation/06_Benchmark.html) |
| Updates | [Release Notes & News](https://jianyang-lab.github.io/MeDuSA/documentation/07_News.html) |

---

## Installation

### R Package (Seurat v3-v6)

```r
if (!requireNamespace("devtools", quietly = TRUE)) {
  install.packages("devtools")
}
devtools::install_github("JianYang-Lab/MeDuSA", build_vignettes = FALSE)
```

### Python Package (Scanpy / AnnData, Python >= 3.10)

```bash
pip install "git+https://github.com/JianYang-Lab/MeDuSA.git#subdirectory=python"
```

To include optional matplotlib plotting helpers (`medusa.plotting`):

```bash
pip install "medusa-deconv[plot] @ git+https://github.com/JianYang-Lab/MeDuSA.git#subdirectory=python"
```

---

## Quick Start

### R (`MeDuSA`)

#### 1. Classic 1D Trajectory Deconvolution

```r
library(MeDuSA)

# Default model = "gp_map" (automatic smoothness, no manual span tuning needed)
res_gp <- MeDuSA(
  bulk = bulk, sce = sce, select.ct = "mon",
  resolution = 50, fractional = TRUE
)

# Estimated cell-state abundance along the 1D trajectory
ab <- res_gp@Estimation$cell_state_abundance
```

#### 2. Branching / Multi-Dimensional Trajectories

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

#### 3. Calibrated Group Testing & Variance Explained

```r
# Sample-label permutation MANOVA-PRo (with optional donor/batch blocks)
stat <- MANOVA_Pro(
  res_gp, degree = 3, condition = group_labels,
  perm_method = "sample", n_perm = 1000
)

# Finite-sample spectral RLRT (pass independent markerGene for valid null p-values)
res_ve <- MeDuSA(bulk = bulk, sce = sce, select.ct = "mon", markerGene = indep_markers, resolution = 50)
res_ve <- MeDuSA_VarExplain(res_ve, test = "rlrt", n_rlrt_sim = 2000)
```

### Python (`medusa` + Scanpy)

```python
import medusa as md

# adata: Scanpy AnnData (cells x genes) with linear normalized layer (e.g., CP10K)
# bulk:  DataFrame (genes x samples) or AnnData (samples x genes) on the same linear scale
res = md.medusa(
    bulk=bulk,
    adata=adata,
    select_ct="mon",
    trajectory_col="dpt_pseudotime",
    layer="cp10k",
    resolution=50,
    fractional=True,
)

ab = res.abundance         # states x samples DataFrame
ab_ad = res.to_anndata()   # export as samples x states AnnData
```

See the [Python / Scanpy Tutorial](https://jianyang-lab.github.io/MeDuSA/documentation/08_Python_Scanpy.html) and [python/README.md](https://github.com/JianYang-Lab/MeDuSA/blob/master/python/README.md) for branching `obsm_key`, `manova_pro()`, and `medusa_var_explain()` examples.

---

## Benchmark (Single-Cell Pseudotime)

![MeDuSA v2.0 Benchmark](docs/Benchmark_v2.png)

*Head-to-head single-cell pseudotime deconvolution benchmark (50-bin trajectories) comparing **MeDuSA v2.0** (`model = "gp_map"`) against MeDuSA v1.0, InstaPrism (fast BayesPrism), CIBERSORT (ν-SVR), and MuSiC across (**a**) 4 real paired bulk + scRNA-seq datasets, (**b**) 2 multi-donor real bulk leave-one-donor-out CV datasets, (**c**) 4 cross-platform 10x Chromium ↔ Smart-seq2 transfers, (**d**) 17 CytoTRACE trajectories (50/50 held-out reference cells, clean and noisy σ = 0.35), and (**e**) mean accuracy versus total single-core runtime across all 42 paired/transfer/simulation tasks (Suites 1, 3, 4, and 5). Error bars in **a–c** denote 95% cluster bootstrap confidence intervals (B = 2,000; see the [Benchmark Tutorial](https://jianyang-lab.github.io/MeDuSA/documentation/06_Benchmark.html)).*

<details>
<summary><strong>Benchmark Datasets (Panels a–d)</strong></summary>

#### 1. Real Paired Bulk + scRNA-seq & Leave-One-Donor-Out CV (Panels a–b)

| Dataset | Tissue / Lineage | Bulk Samples | Evaluation Mode | Source / Accession |
| :--- | :--- | :---: | :--- | :--- |
| `hPSC` | Human pluripotent stem cells | 6 (`H1`, `H9`, `DEC`, `EC`, `HFF`, `NPC`) | Shared reference | `GSE75748` (Chu et al., *Genome Biol.* 2016) |
| `Embryo` | Human embryonic differentiation time-course | 5 (`12h`–`96h`) | Shared reference | `GSE75748` (Chu et al., *Genome Biol.* 2016) |
| `Monocytes` | Human bone marrow monocytes | 8 donors | Shared reference & LODO CV | Bulk `GSE120444`, scRNA-seq `GSE120221` (Oetjen et al., *JCI Insight* 2018) |
| `Esophagus` | Human esophageal epithelium | 15 (5 donors × 3 timepoints) | Shared reference & LODO CV | `PRJEB31843` (Madissoon et al., *Genome Biol.* 2019) |

#### 2. Cross-Platform Single-Cell Pseudotime Transfer (Panel c)

| Tissue | Transfers (20 pseudo-bulk samples each) | Reference / Target Datasets | Source |
| :--- | :--- | :--- | :--- |
| Bone Marrow | `10x → Smart-seq2`, `Smart-seq2 → 10x` | `Bone_marrow_10x`, `Bone_marrow_smartseq2` | Tabula Muris via CytoTRACE (Gulati et al., *Science* 2020) |
| Intestine | `10x → Smart-seq2`, `Smart-seq2 → 10x` | `GSE92332_Intestine` (10x), `Whole_intestine_smartseq2` | CytoTRACE benchmark portal (Gulati et al., *Science* 2020) |

#### 3. 17 Diverse CytoTRACE Single-Cell Pseudotime Datasets (Panel d)

Curated from the [CytoTRACE benchmark portal](https://cytotrace.stanford.edu/) (Gulati et al., *Science* 2020; 50/50 held-out reference vs. pseudo-bulk cells; 10 paired pseudo-bulk samples × 1,000 cells per dataset under clean and noisy σ = 0.35 regimes):
`Bone_marrow_10x`, `Bone_marrow_smartseq2`, `Ciliated_neurons_celegans`, `GSE107122_Neural_stem_cell`, `GSE107910_Thymus`, `GSE75330_Oligodendrocyte`, `GSE75748_hESC`, `GSE86146_Germ_Cell`, `GSE92332_Intestine`, `GSE95753_Dentate_gyrus`, `GSE97391_Direct_in_vitro_neuron`, `GSE97391_Standard_in_vitro_neuron`, `Hypodermis_and_seam_celegans`, `IPSC`, `Muscle_and_mesoderm_celegans`, `Whole_intestine_smartseq2`, and `Zebrafish`.

</details>

---

## Upgrading from MeDuSA 1.x

MeDuSA 2.0 keeps the same core `MeDuSA()` interface and single-cell LMM foundation while upgrading the default estimator and downstream tests:

| Area | MeDuSA 1.x | MeDuSA 2.0 (default) |
| :--- | :--- | :--- |
| Default estimator | Bin-by-bin marginal LMM + manual LOESS (`span = 0.35`) | Joint non-negative GP-LMM (`model = "gp_map"`), automatic smoothness |
| Gene weighting | Unweighted (`geneWeight = "none"`) | Variance-mean weighted (`geneWeight = "sqrt"`) |
| `MANOVA_Pro()` | Gene-level permutation (`perm_method = "gene"`) | Sample-label permutation (`perm_method = "sample"`, optional `blocks`) |
| `MeDuSA_VarExplain()` | Asymptotic LRT | Finite-sample spectral RLRT (`test = "rlrt"`) |
| Seurat support | Seurat v3 / v4 | Seurat v3-v6 (`Assay5`, split layers, `BPCells`, `DelayedArray`) |
| Python support | R only | Native Python / Scanpy (`python/`, zero R dependency) |

To reproduce v1.0-style marginal estimation inside MeDuSA 2.0, pass `model = "lmm_gls", smooth = TRUE, span = 0.35`.

MeDuSA 1.x remains maintained on the [`1.x` branch](https://github.com/JianYang-Lab/MeDuSA/tree/1.x) (and tag [`v1.0.0`](https://github.com/JianYang-Lab/MeDuSA/releases/tag/v1.0.0)) for reproducing existing analyses:

```r
devtools::install_github("JianYang-Lab/MeDuSA@1.x", build_vignettes = FALSE)
```

For full release notes, see [NEWS.md](https://github.com/JianYang-Lab/MeDuSA/blob/master/NEWS.md).

---

## Citation

Song, L., Sun, X., Qi, T. et al. Mixed model-based deconvolution of cell-state abundances (MeDuSA) along a one-dimensional trajectory. *Nat Comput Sci* **3**, 630–643 (2023). https://doi.org/10.1038/s43588-023-00487-2

## Contact

Please open an issue on [GitHub Issues](https://github.com/JianYang-Lab/MeDuSA/issues) or contact Liyang Song (`songliyang@westlake.edu.cn`).
