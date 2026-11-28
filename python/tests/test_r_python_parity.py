"""Cross-language numerical parity tests comparing Python MeDuSA v2.0 against R MeDuSA v2.0.

Automatically skipped if R or the R MeDuSA v2.0 package is not installed.
"""

import json
import os
import shutil
import subprocess
import tempfile

import anndata as ad
import numpy as np
import pandas as pd
import pytest

import medusa as md

R_LIB_PATH = os.environ.get("MEDUSA_R_LIB", "/storage/yangjianLab/songliyang/medusa_improve/R_lib")


def _has_r_medusa() -> bool:
    if shutil.which("Rscript") is None:
        return False
    cmd = [
        "Rscript", "-e",
        f".libPaths(c('{R_LIB_PATH}', .libPaths())); cat(as.character(packageVersion('MeDuSA')))",
    ]
    p = subprocess.run(cmd, capture_output=True, text=True)
    return p.returncode == 0 and p.stdout.strip().startswith("2.")


pytestmark = pytest.mark.skipif(not _has_r_medusa(), reason="R MeDuSA v2.0 not available")


def test_exact_r_vs_python_parity_all_modes():
    rng = np.random.default_rng(2026)
    G, C, N = 80, 160, 6
    pt = np.sort(rng.uniform(0.0, 1.0, size=C))
    centers = rng.uniform(0.0, 1.0, size=G)
    widths = rng.uniform(0.10, 0.25, size=G)
    mu = 0.5 + 8.0 * np.exp(-0.5 * ((pt[None, :] - centers[:, None]) / widths[:, None]) ** 2)
    Z = rng.poisson(mu).astype(np.float64)
    Z = Z / np.maximum(Z.sum(axis=0, keepdims=True), 1.0) * 1000.0

    # Background covariate (1 cell type)
    bg = rng.uniform(0.5, 5.0, size=(G, 1))
    genes = [f"G{i + 1}" for i in range(G)]
    cells = [f"C{i + 1}" for i in range(C)]

    bulks = {}
    cond = []
    for j in range(N):
        pk = 0.25 if j < 3 else 0.75
        w = np.exp(-0.5 * ((pt - pk) / 0.10) ** 2)
        w /= w.sum()
        b = np.maximum(Z @ w + 0.2 * bg[:, 0] + rng.normal(0.0, 0.05, size=G), 0.0)
        b = b / b.sum() * 1000.0
        bulks[f"S{j + 1}"] = b
        cond.append("A" if j < 3 else "B")

    bulk_df = pd.DataFrame(bulks, index=genes)
    fix_cov_df = pd.DataFrame(bg, index=genes, columns=["BG1"])
    obs = pd.DataFrame({"cell_type": ["focal"] * C, "cell_trajectory": pt}, index=cells)
    adata = ad.AnnData(X=Z.T, obs=obs, var=pd.DataFrame(index=genes))

    with tempfile.TemporaryDirectory() as td:
        bulk_df.to_csv(os.path.join(td, "bulk.csv"))
        pd.DataFrame(Z, index=genes, columns=cells).to_csv(os.path.join(td, "sc.csv"))
        fix_cov_df.to_csv(os.path.join(td, "cov.csv"))
        obs.to_csv(os.path.join(td, "meta.csv"))

        r_script = f"""
loadNamespace("Matrix")
.libPaths(c("{R_LIB_PATH}", .libPaths()))
suppressPackageStartupMessages({{ library(MeDuSA); library(Seurat) }})
bulk <- as.matrix(read.csv("{td}/bulk.csv", row.names = 1, check.names = FALSE))
sc   <- as.matrix(read.csv("{td}/sc.csv", row.names = 1, check.names = FALSE))
cov  <- as.matrix(read.csv("{td}/cov.csv", row.names = 1, check.names = FALSE))
meta <- read.csv("{td}/meta.csv", row.names = 1, check.names = FALSE)
sce  <- CreateSeuratObject(counts = sc, meta.data = meta)
mk   <- rownames(bulk)
cond <- c("A","A","A","B","B","B")

r_map  <- MeDuSA(bulk, sce, select.ct="focal", markerGene=mk, fixCov=cov, adj=TRUE, resolution=20, model="gp_map", fractional=TRUE, verbose=FALSE)
r_blup <- MeDuSA(bulk, sce, select.ct="focal", markerGene=mk, fixCov=cov, adj=TRUE, resolution=20, model="gp_blup", fractional=FALSE, verbose=FALSE)
r_gls  <- MeDuSA(bulk, sce, select.ct="focal", markerGene=mk, fixCov=cov, adj=TRUE, resolution=20, model="lmm_gls", CAR=TRUE, phi=c(0.2, 0.5, 0.8), smooth=TRUE, fractional=TRUE, verbose=FALSE)
m_stat <- MANOVA_Pro(r_map, degree=3, condition=cond, n_perm=100, perm_method="sample", seed=42)
blks   <- c("B2", "B1", "B3", "B2", "B1", "B3")
m_blk  <- MANOVA_Pro(r_map, degree=3, condition=cond, blocks=blks, n_perm=100, perm_method="sample", seed=42)
r_ve   <- MeDuSA_VarExplain(r_map, test="lrt", n_rlrt_sim=0)

write.csv(r_map@Estimation$cell_state_abundance,  "{td}/r_map.csv")
write.csv(r_blup@Estimation$cell_state_abundance, "{td}/r_blup.csv")
write.csv(r_blup@Estimation$cell_state_se,        "{td}/r_blup_se.csv")
write.csv(r_gls@Estimation$cell_state_abundance,  "{td}/r_gls.csv")
write.csv(data.frame(key=names(m_stat), val=as.numeric(m_stat)), "{td}/r_manova.csv", row.names=FALSE)
write.csv(data.frame(key=names(m_blk), val=as.numeric(m_blk)), "{td}/r_manova_blk.csv", row.names=FALSE)
write.csv(data.frame(sample=names(r_ve@VarianceExplain$VarExplain),
                     pve=as.numeric(r_ve@VarianceExplain$VarExplain),
                     lrt=as.numeric(r_ve@VarianceExplain$LRT_VarExplain)), "{td}/r_ve.csv", row.names=FALSE)
"""
        proc = subprocess.run(["Rscript", "-e", r_script], capture_output=True, text=True)
        assert proc.returncode == 0, f"R parity script failed:\n{proc.stderr}"

        r_map = pd.read_csv(os.path.join(td, "r_map.csv"), index_col=0)
        r_blup = pd.read_csv(os.path.join(td, "r_blup.csv"), index_col=0)
        r_blup_se = pd.read_csv(os.path.join(td, "r_blup_se.csv"), index_col=0)
        r_gls = pd.read_csv(os.path.join(td, "r_gls.csv"), index_col=0)
        r_manova = pd.read_csv(os.path.join(td, "r_manova.csv")).set_index("key")["val"]
        r_manova_blk = pd.read_csv(os.path.join(td, "r_manova_blk.csv")).set_index("key")["val"]
        r_ve = pd.read_csv(os.path.join(td, "r_ve.csv")).set_index("sample")

    py_map = md.medusa(bulk_df, adata, select_ct="focal", marker_genes=genes, fix_cov=fix_cov_df, adj=True, resolution=20, model="gp_map", fractional=True, verbose=False)
    py_blup = md.medusa(bulk_df, adata, select_ct="focal", marker_genes=genes, fix_cov=fix_cov_df, adj=True, resolution=20, model="gp_blup", fractional=False, verbose=False)
    py_gls = md.medusa(bulk_df, adata, select_ct="focal", marker_genes=genes, fix_cov=fix_cov_df, adj=True, resolution=20, model="lmm_gls", car=True, phi=(0.2, 0.5, 0.8), smooth=True, fractional=True, verbose=False)
    py_manova = md.manova_pro(py_map, degree=3, condition=cond, n_perm=100, perm_method="sample", seed=42)
    py_manova_blk = md.manova_pro(py_map, degree=3, condition=cond, blocks=["B2", "B1", "B3", "B2", "B1", "B3"], n_perm=100, perm_method="sample", seed=42)
    py_ve = md.medusa_var_explain(py_map, test="lrt", n_rlrt_sim=0)

    # Exact parity checks across labels and values
    assert list(py_map.abundance.index) == list(r_map.index)
    assert list(py_map.abundance.columns) == list(r_map.columns)
    assert np.allclose(py_map.abundance.to_numpy(), r_map.to_numpy(), atol=1e-7, rtol=1e-6)
    assert np.allclose(py_blup.abundance.to_numpy(), r_blup.to_numpy(), atol=1e-8, rtol=1e-7)
    assert np.allclose(py_blup.se.to_numpy(), r_blup_se.to_numpy(), atol=1e-8, rtol=1e-7)
    assert np.allclose(py_gls.abundance.to_numpy(), r_gls.to_numpy(), atol=1e-8, rtol=1e-7)

    # Exact MANOVA-PRo parity including identical unblocked & non-alphabetical blocked permutation p-values!
    assert py_manova["Pillai"] == pytest.approx(r_manova["Pillai"], rel=1e-8, abs=1e-8)
    assert py_manova["approx_F"] == pytest.approx(r_manova["approx F"], rel=1e-8, abs=1e-8)
    assert py_manova["Perm_Pval"] == pytest.approx(r_manova["Perm_Pval"], abs=1e-12)
    assert py_manova_blk["Exceed_Count"] == pytest.approx(r_manova_blk["Exceed_Count"], abs=1e-12)
    assert py_manova_blk["Perm_Pval"] == pytest.approx(r_manova_blk["Perm_Pval"], abs=1e-12)

    # Exact VarExplain PVE & LRT parity
    assert np.allclose(py_ve.var_explain["var_explain"].to_numpy(), r_ve["pve"].to_numpy(), atol=1e-8, rtol=1e-7)
    assert np.allclose(py_ve.var_explain["lrt_var_explain"].to_numpy(), r_ve["lrt"].to_numpy(), atol=1e-7, rtol=1e-6)


def test_exact_r_vs_python_loess_irregular_grid():
    from medusa.kernels import build_loess_smoother_matrix

    rng = np.random.default_rng(7)
    x = np.sort(rng.exponential(1.0, size=50))
    y = np.sin(2.0 * np.pi * (x - x.min()) / float(np.ptp(x)))
    S_py = build_loess_smoother_matrix(x, span=0.35)
    assert S_py is not None
    f_py = S_py @ y

    r_code = (
        f"x <- c({','.join(repr(float(v)) for v in x)}); "
        f"y <- c({','.join(repr(float(v)) for v in y)}); "
        "cat(paste(suppressWarnings(predict(loess(y ~ x, span = 0.35))), collapse = ','))"
    )
    proc = subprocess.run(["Rscript", "-e", r_code], capture_output=True, text=True)
    assert proc.returncode == 0
    f_r = np.array([float(v) for v in proc.stdout.strip().split(",")])
    assert np.allclose(f_py, f_r, atol=1e-12, rtol=1e-12)
