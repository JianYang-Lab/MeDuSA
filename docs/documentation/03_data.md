---
layout: page
title: Data
description: Link to download the example dataset
---
The following are the links for the example dataset used in the MeDuSA tutorial.

1. hPSC
   * [Processed data](https://yanglab.westlake.edu.cn/data/MeDuSA_data/hPSC.tar.gz)
   * [Raw scRNA-seq data](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE75nnn/GSE75748/suppl/GSE75748_sc_cell_type_ec.csv.gz)
   * [Raw bulk RNA-seq data](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE75nnn/GSE75748/suppl/GSE75748_bulk_cell_type_ec.csv.gz)

2. Monocytes
   * [Processed data](https://yanglab.westlake.edu.cn/data/MeDuSA_data/Monocytes.tar.gz)
   * [Raw scRNA-seq data](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE120nnn/GSE120221/suppl/GSE120221_RAW.tar)
   * [Raw bulk RNA-seq data](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE120nnn/GSE120444/suppl/GSE120444_RNASeqCounts.txt.gz)

## Benchmark Datasets (v2.0)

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

Curated from the [CytoTRACE benchmark portal](https://cytotrace.stanford.edu/) (Gulati et al., *Science* 2020; 50/50 held-out reference vs. pseudo-bulk cells, 10 paired pseudo-bulk samples × 1,000 cells per dataset under clean and noisy σ = 0.35 regimes):
`Bone_marrow_10x`, `Bone_marrow_smartseq2`, `Ciliated_neurons_celegans`, `GSE107122_Neural_stem_cell`, `GSE107910_Thymus`, `GSE75330_Oligodendrocyte`, `GSE75748_hESC`, `GSE86146_Germ_Cell`, `GSE92332_Intestine`, `GSE95753_Dentate_gyrus`, `GSE97391_Direct_in_vitro_neuron`, `GSE97391_Standard_in_vitro_neuron`, `Hypodermis_and_seam_celegans`, `IPSC`, `Muscle_and_mesoderm_celegans`, `Whole_intestine_smartseq2`, and `Zebrafish`.
