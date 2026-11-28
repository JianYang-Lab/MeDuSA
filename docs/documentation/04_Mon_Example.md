---
layout: page
title: Example (monocytes)
description: ~
---
This tutorial offers an illustrative analysis of the human monocytes data from [Oetjen et al., 2018](https://insight.jci.org/articles/view/124928) using MeDuSA v2.0. Ensure that MeDuSA v2.0 is installed first (see [Installation](02_installation.html)).

## Input Data
`MeDuSA` requires two inputs:
- Bulk RNA-seq expression matrix (genes × samples).
- Reference scRNA-seq `Seurat` object (v3, v4, v5, or v6) with `cell_type` and `cell_trajectory` metadata columns.

The processed tutorial dataset can be downloaded from [Monocytes.tar.gz](https://yanglab.westlake.edu.cn/data/MeDuSA_data/Monocytes.tar.gz).

### 1. Bulk RNA-seq Data
```r
bulk = readRDS("../Monocytes_bulk.rds")
```

### 2. Reference scRNA-seq Data
```r
sce = readRDS("./Monocytes_sce.rds")
class(sce)
SeuratObject::LayerData(sce, assay = "RNA", layer = "counts")[1:3, 1:3]
sce$cell_trajectory[1:3]
sce$cell_type[1:3]
```

Example output:
```text
[1] "Seurat"
attr(,"package")
[1] "SeuratObject"

              A/A.rds_AAACCTGCAGCGAACA-1 A/A.rds_AAACCTGGTCGACTGC-1 A/A.rds_AAACCTGGTCGCTTCT-1
FO538757.2                             .                          .                          .
AP006222.2                             .                          .                          .
RP4-669L17.10                          .                          .                          .

A/A.rds_AAACCTGCAGCGAACA-1 A/A.rds_AAACCTGGTCGACTGC-1 A/A.rds_AAACCTGGTCGCTTCT-1
                 0.9220488                  0.5167408                  0.4567616

A/A.rds_AAACCTGCAGCGAACA-1 A/A.rds_AAACCTGGTCGACTGC-1 A/A.rds_AAACCTGGTCGCTTCT-1
                     "mon"                      "mon"                      "mon"
```

MeDuSA supports Seurat v3, v4, v5, and v6 (`Assay5`) (including split layers without requiring `JoinLayers()`). Reference counts are read from the `counts` slot/layer (configurable via `assay` and `layer`), pseudotime from `sce$cell_trajectory`, and cell types from `sce$cell_type`.

## Cell-State Deconvolution Analysis
```r
library(MeDuSA)
help(MeDuSA)
```

### 1. Basic Usage of MeDuSA (v2.0)
- `bulk`: Numeric matrix of bulk RNA-seq data (genes × samples).
- `sce`: `Seurat` object (v3, v4, v5, or v6) of reference scRNA-seq data.
- `select.ct`: Character scalar indicating the focal cell type in `sce$cell_type`.
- `markerGene`: Optional character vector of signature genes; if `NULL`, MeDuSA calls `MeDuSA_marker()`.
- `resolution`: Integer number of cell-state bins along the trajectory (default `50`).
- `model`: Default `"gp_map"` (REML-calibrated non-negative two-component GP-LMM), which learns trajectory smoothness automatically without manual `smooth = TRUE, span = 0.35` tuning (`"gp_blup"` and legacy `"lmm_gls"` remain available).
- `fractional`: Logical; normalize abundances to sum to 1 per sample.
- `ncpu`: Number of CPU cores.

For full parameter documentation, see [About](01_About.html).

```r
# MeDuSA v2.0 default (model = "gp_map", automatic REML smoothness calibration)
MeDuSA_obj = MeDuSA(
  bulk, sce,
  select.ct = "mon",
  resolution = 50,
  fractional = TRUE,
  ncpu = 4
)
```

Results are stored in `MeDuSA_obj@Estimation`:
- Estimated cell-state abundance: `MeDuSA_obj@Estimation$cell_state_abundance`
- Median pseudotime of cell-state bins: `MeDuSA_obj@Estimation$TimeBin`
- Marker genes used: `MeDuSA_obj@Estimation$markerGene`
- Model diagnostics and REML hyperparameters: `MeDuSA_obj@Estimation$ModelInfo`

### 2. How to Select Marker Genes
Users can either supply curated `markerGene` or select trajectory-informative genes via four built-in methods:
- **`"wilcox"`** (default): Divides the trajectory into `nbins` intervals and runs Wilcoxon rank-sum tests (`Seurat::FindMarkers`) per bin.
- **`"gam"`**: Fits penalized `mgcv::gam` along pseudotime (applying full-library log exposure offsets automatically for count families such as `"poisson"` or `"nb"`).
- **`"spline"`**: Fast chunked natural cubic spline F-test across all genes.
- **`"tradeSeq"`**: Fits negative-binomial GAMs via the optional `tradeSeq` package.

```r
# Default Wilcoxon marker selection
MeDuSA_obj = MeDuSA(bulk, sce, select.ct = "mon", method = "wilcox",
                    resolution = 50, fractional = TRUE, ncpu = 4)

# Fast natural cubic spline F-test or penalized GAM
MeDuSA_obj = MeDuSA(bulk, sce, select.ct = "mon", method = "spline",
                    resolution = 50, fractional = TRUE, ncpu = 4)
MeDuSA_obj = MeDuSA(bulk, sce, select.ct = "mon", method = "gam",
                    resolution = 50, fractional = TRUE, ncpu = 4)

# Or pre-select marker genes using MeDuSA_marker()
marker = MeDuSA_marker(sce[, which(sce$cell_type == "mon")], bulk,
                       geneNumber = 200, nbins = 10,
                       family = "gaussian", k = 10, ncpu = 4, method = "wilcox")
help(MeDuSA_marker)
```

### 3. How to Include Other Cell Types as Covariates
MeDuSA offers two ways to include background cell types as fixed-effect covariates (`adj = TRUE`) to control for tissue composition confounding:

#### Option A: Pre-computed covariate matrix (recommended)
Pre-compute mean profiles of other cell types and pass them with `fixCov` and `adj = TRUE`:

```r
sce_otherCT = readRDS("../Monocytes_OtherCell.rds")
# For Seurat v5/v6, use layer = "counts"; for Seurat v3/v4, use slot = "counts"
cov_otherCT = Seurat::AverageExpression(object = sce_otherCT, group.by = "cell_type",
                                        assays = "RNA", layer = "counts")$RNA
remove(sce_otherCT)

MeDuSA_obj = MeDuSA(bulk, sce, fixCov = cov_otherCT, adj = TRUE,
                    select.ct = "mon", resolution = 50,
                    fractional = TRUE, ncpu = 4)
```

#### Option B: Merged Seurat object
Merge the focal and background cell types into a combined `Seurat` object and set `adj = TRUE` so MeDuSA automatically constructs background cell-type covariates from `sce_big$cell_type`:

```r
sce_otherCT = readRDS("../Monocytes_OtherCell.rds")
sce_big = merge(sce, sce_otherCT)
cell_type = c(sce$cell_type, sce_otherCT$cell_type)
sce_big$cell_type = cell_type[colnames(sce_big)]
remove(sce_otherCT)

MeDuSA_obj = MeDuSA(bulk, sce = sce_big, select.ct = "mon", adj = TRUE,
                    resolution = 50, fractional = TRUE, ncpu = 4)
```

### 4. Trajectory Correlation: GP Kernels & Fast CAR Mode
In **MeDuSA v2.0**, the default `model = "gp_map"` captures trajectory correlation via a Gaussian Process prior over cell states (`kernel = "exp"`, `"matern32"`, `"rbf"`, or `"diffusion"`), selecting smoothness automatically via REML. For the legacy marginal LMM (`model = "lmm_gls"`) with `CAR = TRUE`, v2.0 uses Chebyshev-Nyström Woodbury acceleration:

```r
# Default v2.0 GP-MAP+ with Matérn-3/2 kernel (or default "exp")
MeDuSA_obj = MeDuSA(bulk, sce, select.ct = "mon",
                    model = "gp_map", kernel = "matern32",
                    resolution = 50, fractional = TRUE, ncpu = 4)

# Legacy marginal LMM with accelerated Woodbury CAR
MeDuSA_obj = MeDuSA(bulk, sce, select.ct = "mon",
                    model = "lmm_gls", CAR = TRUE, phi = seq(0.1, 0.9, by = 0.1),
                    resolution = 50, fractional = TRUE, ncpu = 4)
```

### 5. How to Normalize the Data
Normalize bulk and reference scRNA-seq data to a compatible linear scale (e.g., CP10K) before running MeDuSA:

```r
bulk = sweep(bulk, 2, colSums(bulk), "/") * 1e+4
cnt_m = SeuratObject::LayerData(sce, assay = "RNA", layer = "counts")
cnt_m = sweep(cnt_m, 2, Matrix::colSums(cnt_m), "/") * 1e+4
SeuratObject::LayerData(sce, assay = "RNA", layer = "counts") = cnt_m
```

### 6. Variance Explained & Finite-Sample RLRT P-Values
`MeDuSA_VarExplain()` tests the random-effect variance component of the reference trajectory on the selected genes via finite-sample spectral RLRT (`test = "rlrt"`). Supply independently selected `indep_markers` for valid null p-value calibration:

```r
res_ve = MeDuSA(bulk, sce, select.ct = "mon", markerGene = indep_markers, resolution = 50)
res_ve = MeDuSA_VarExplain(res_ve, test = "rlrt", n_rlrt_sim = 2000)
res_ve@VarianceExplain
```

### 7. Group Comparison Along the Trajectory (`MANOVA_Pro`)
Test whether cell-state abundance profiles along the trajectory differ across conditions (with optional donor/batch `blocks`) via sample-label permutation-calibrated `MANOVA_Pro()`:

```r
stat = MANOVA_Pro(
  MeDuSA_obj,
  degree = 3,
  condition = group_labels,
  perm_method = "sample",
  n_perm = 1000
)
```

## Preparing Reference Data
This section documents the steps used to build the reference scRNA-seq trajectory from GEO.

### 1. Downloading Raw scRNA-seq Data
```bash
#!/bin/bash
mkdir -p JCI && cd JCI
wget https://ftp.ncbi.nlm.nih.gov/geo/series/GSE120nnn/GSE120221/suppl/GSE120221_RAW.tar
tar -xvf GSE120221_RAW.tar

ls *mtx.gz | while read file
do
  id=$(echo $file | cut -d "_" -f 3 | cut -d "." -f 1)
  mkdir -p "$(pwd)/${id}"
  mv *barcodes_${id}.tsv.gz "$(pwd)/${id}/barcodes.tsv.gz"
  mv *genes_${id}.tsv.gz "$(pwd)/${id}/features.tsv.gz"
  mv *matrix_${id}.mtx.gz "$(pwd)/${id}/matrix.mtx.gz"
done
```

### 2. Processing Raw scRNA-seq Data
We use [DoubletFinder](https://github.com/chris-mcginnis-ucsf/DoubletFinder) to remove doublets in each donor directory before merging into a single Seurat object:

```r
library(Seurat)
library(DoubletFinder)
library(dplyr)

# 1. Per-donor QC and doublet removal
sample_dirs = list.dirs("../JCI", full.names = FALSE, recursive = FALSE)
for (id in sample_dirs) {
  path = file.path("../JCI", id)
  data = Read10X(data.dir = path)
  data = CreateSeuratObject(counts = data, min.cells = 3, min.features = 200)
  data[["percent.mt"]] = PercentageFeatureSet(data, pattern = "^MT-")

  data = NormalizeData(data) %>%
    FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
    ScaleData() %>%
    RunPCA() %>%
    RunUMAP(dims = 1:15) %>%
    FindNeighbors(reduction = "pca", dims = 1:15) %>%
    FindClusters()

  ncell = ncol(data)
  dbrate = approx(
    x = c(500, 1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000, 9000, 10000),
    y = c(0.4, 0.8, 1.6, 2.3, 3.1, 3.9, 4.6, 5.4, 6.1, 6.9, 7.6) / 100,
    xout = ncell, rule = 2
  )$y
  nExp_poi = round(dbrate * ncell)
  data = DoubletFinder::doubletFinder(
    data, PCs = 1:10, pN = 0.25, pK = 0.09, nExp = nExp_poi, reuse.pANN = NULL, sct = FALSE
  )
  saveRDS(data, file.path(path, paste0(id, ".rds")))
}

# 2. Merge singlets across donors
data_list = lapply(sample_dirs, function(id) {
  dat = readRDS(file.path("../JCI", id, paste0(id, ".rds")))
  df_col = grep("^DF\\.classifications", colnames(dat@meta.data))[1]
  dat.qc = dat[, dat@meta.data[, df_col] == "Singlet" & dat$percent.mt < 20]
  dat.qc = RenameCells(dat.qc, new.names = paste(id, colnames(dat.qc), sep = "_"))
  dat.qc$sample = id
  dat.qc
})
data.merge = Reduce(function(x, y) merge(x, y), data_list)
saveRDS(data.merge, "../Human_BoneMarrow_JCI_Insight.rds")
```

The merged dataset can also be downloaded directly from [Monocytes.tar.gz](https://yanglab.westlake.edu.cn/data/MeDuSA_data/Monocytes.tar.gz).

### 3. Cell Type Annotation
To control for technical confounding during clustering, blacklist genes from [Xue et al.](https://www.nature.com/articles/s41586-022-05400-x) are scored and regressed out:

```r
library(Seurat)
library(dplyr)
library(ggplot2)

BlackGene = read.csv("../Gene_BlackList.csv", fill = TRUE)
BM = readRDS("../Human_BoneMarrow_JCI_Insight.rds")
BM$sample[which(BM$sample == "C1")] = "C"

mt_gene    = intersect(unique(BlackGene[, "Mitochondria"]), rownames(BM))
hsp_gene   = intersect(unique(BlackGene[, "Heat.shock.protein"]), rownames(BM))
rib_gene   = intersect(unique(BlackGene[, "Ribosome"]), rownames(BM))
disso_gene = intersect(unique(BlackGene[, "Dissociation"]), rownames(BM))
noisy_gene = c(mt_gene, hsp_gene, rib_gene, disso_gene)

BM = AddModuleScore(BM, features = list(mt_gene),    name = "mt_score",    nbin = 10)
BM = AddModuleScore(BM, features = list(hsp_gene),   name = "hsp_score",   nbin = 10)
BM = AddModuleScore(BM, features = list(rib_gene),   name = "rib_score",   nbin = 10)
BM = AddModuleScore(BM, features = list(disso_gene), name = "disso_score", nbin = 10)

out = c("mt_score1", "hsp_score1", "rib_score1", "disso_score1")
BM = BM[!rownames(BM) %in% noisy_gene, ]
BM = NormalizeData(BM) %>%
  FindVariableFeatures() %>%
  ScaleData(vars.to.regress = out) %>%
  RunPCA(verbose = FALSE) %>%
  RunUMAP(reduction = "pca", dims = 1:50) %>%
  FindNeighbors(reduction = "pca", dims = 1:50) %>%
  FindClusters(resolution = 2)

# Annotate focal monocyte lineage vs. background bone marrow cell types
HSPC = c("21")
HSPCtoMon = c("22", "23", "26", "30", "1", "16")
ct = as.character(Idents(BM))
ct[ct %in% HSPC] = "HSPC"
ct[ct %in% HSPCtoMon] = "HSPCtoMon"
BM$ct = ct

Mon = BM[, BM$ct %in% c("HSPC", "HSPCtoMon")]
OtherCell = BM[, !BM$ct %in% c("HSPC", "HSPCtoMon")]
saveRDS(Mon, "../Mon.rds")
saveRDS(OtherCell, "../OtherCell.rds")
```

### 4. Inferring the Cell-State Trajectory
We use [Slingshot](https://bioconductor.org/packages/devel/bioc/vignettes/slingshot/inst/doc/vignette.html) to infer monocyte differentiation pseudotime:

```r
library(Seurat)
library(dplyr)
library(slingshot)
library(ggplot2)

Mon = readRDS("../Mon.rds")
confounding = c("mt_score1", "hsp_score1", "rib_score1", "disso_score1", "nCount_RNA", "sample")
Mon = NormalizeData(Mon) %>%
  SCTransform(vars.to.regress = confounding, return.only.var.genes = TRUE) %>%
  RunPCA(verbose = FALSE) %>%
  RunUMAP(reduction = "pca", dims = 1:15) %>%
  FindNeighbors(reduction = "pca", dims = 1:15) %>%
  FindClusters(resolution = 2)

sce = Mon[, !Idents(Mon) %in% c("18", "12", "27", "2", "25")]
remove(Mon)

umap = as.data.frame(Embeddings(sce, "umap"))
umap$ct = as.character(Idents(sce))
sds = getLineages(umap[, 1:2], umap$ct, start.clus = "21")
sds = getCurves(sds)
pseudo_time = sds@metadata$curves$Lineage1$lambda
pseudo_time = pseudo_time / max(pseudo_time)

sce$cell_type = "mon"
sce$cell_trajectory = pseudo_time[colnames(sce)]

colors = rev(c("#9e0142", "#d53e4f", "#f46d43", "#fdae61", "#fee08b",
               "#ffffbf", "#e6f598", "#abdda4", "#66c2a5", "#3288bd", "#5e4fa2"))
p1 = ggplot(umap, aes(x = UMAP_1, y = UMAP_2)) +
  geom_point(aes(col = pseudo_time), size = 0.5) +
  xlab("PATH-1") + ylab("PATH-2") +
  theme(legend.position = "right",
        legend.justification = "left",
        panel.border = element_blank(), axis.line = element_line(linewidth = 0.8)) +
  annotate("text", x = -2, y = -9, label = "GMPs", size = 5) +
  annotate("text", x = 3, y = -3, label = "Non-classical monocytes", size = 5) +
  scale_color_gradientn(colours = colors, name = "Pseudotime",
                        labels = scales::number_format(accuracy = 0.1))
print(p1)

saveRDS(sce, "../Monocytes_sce.rds")
```

![Monocytes Pseudotime](Monocytes_pseudotime.png)

## Validation of the MeDuSA Method
Below we compare MeDuSA v2.0 estimates from paired bulk RNA-seq against scRNA-seq ground truth across all 8 donors:

```r
library(dplyr)
library(ggplot2)

bulk = readRDS("../Monocytes_bulk.rds")
sce = readRDS("./Monocytes_sce.rds")

# Ground-truth cell-state abundance from scRNA-seq
pseudotime = sce$cell_trajectory
sampleID = sce$sample
pseudotime = pseudotime[names(sampleID)]
abundance_expect = sapply(unique(sampleID), function(id) {
  pt_sub = sort(pseudotime[which(sampleID == id)])
  cnt_bin = hist(pt_sub, breaks = seq(0, 1, 1 / 50), plot = FALSE)$counts
  cnt_bin / sum(cnt_bin)
})
rownames(abundance_expect) = paste0("bin", seq_len(nrow(abundance_expect)))
abundance_expect = abundance_expect[, colnames(abundance_expect) %in% colnames(bulk)]

# Run MeDuSA v2.0 (default GP-MAP+)
MeDuSA_obj = MeDuSA(
  bulk, sce,
  select.ct = "mon",
  resolution = 50,
  fractional = TRUE,
  ncpu = 4
)

abundance_estimate = MeDuSA_obj@Estimation$cell_state_abundance
state = MeDuSA_obj@Estimation$TimeBin
commonId = intersect(colnames(abundance_expect), colnames(abundance_estimate))

df_plot = bind_rows(lapply(commonId, function(s) {
  bind_rows(
    data.frame(Sample = s, Trajectory = as.numeric(state), Abundance = abundance_expect[, s], Source = "Expected truth"),
    data.frame(Sample = s, Trajectory = as.numeric(state), Abundance = abundance_estimate[, s], Source = "MeDuSA v2.0")
  )
}))
p2 = ggplot(df_plot, aes(x = Trajectory, y = Abundance, colour = Source)) +
  geom_line(linewidth = 0.85) +
  facet_wrap(~Sample, nrow = 2, scales = "free_y") +
  scale_colour_manual(values = c("Expected truth" = "#8ec4de", "MeDuSA v2.0" = "#eb7c2d")) +
  labs(x = "Cell state trajectory", y = "Cell state abundance", colour = NULL) +
  theme_bw() +
  theme(panel.grid = element_blank(), legend.position = "bottom")
print(p2)
```

![Monocytes Estimation](Monocytes_estimation.png)
