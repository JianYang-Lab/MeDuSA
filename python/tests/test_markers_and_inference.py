"""Tests for Scanpy marker selection (Wilcoxon & spline), MANOVA-PRo, and RLRT VarExplain."""

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

import medusa as md
from test_deconv_and_anndata import _make_synthetic_dataset


def test_scanpy_wilcox_and_spline_marker_selection():
    adata, bulk_df, _ = _make_synthetic_dataset(n_genes=150, n_cells=320, n_bulks=4, seed=99)
    adata_f = adata[adata.obs["cell_type"] == "focal"].copy()

    mk_w = md.medusa_marker(adata_f, bulk_df, gene_number=80, nbins=8, method="wilcox")
    assert len(mk_w) >= 15
    assert len(mk_w) == len(set(mk_w))

    mk_s = md.medusa_marker(adata_f, bulk_df, gene_number=80, nbins=8, method="spline")
    assert len(mk_s) >= 15
    assert len(mk_s) == len(set(mk_s))

    # Auto marker selection inside medusa()
    res = md.medusa(bulk_df, adata, select_ct="focal", resolution=20, gene_number=60, nbins=8, fractional=True, verbose=False)
    assert len(res.marker_genes) >= 10
    assert np.allclose(res.abundance.sum(axis=0), 1.0, atol=1e-10)


def test_manova_pro_sample_blocks_and_gene_perm():
    adata, bulk_df, _ = _make_synthetic_dataset(n_genes=100, n_cells=240, n_bulks=6, seed=21)
    # Create two clearly separated conditions (early vs late)
    rng = np.random.default_rng(21)
    pt = adata[adata.obs["cell_type"] == "focal"].obs["cell_trajectory"].to_numpy()
    Z = adata[adata.obs["cell_type"] == "focal"].X.toarray().T
    bulks = {}
    cond = []
    blocks = []
    for i in range(8):
        pk = 0.2 if i < 4 else 0.8
        w = np.exp(-0.5 * ((pt - pk) / 0.08) ** 2)
        w /= w.sum()
        b = np.maximum(Z @ w + rng.normal(0.0, 0.05, size=Z.shape[0]), 0.0)
        b = b / b.sum() * 1000.0
        bulks[f"S{i + 1}"] = b
        cond.append("Early" if i < 4 else "Late")
        blocks.append(f"B{(i % 4) + 1}")
    b_df = pd.DataFrame(bulks, index=bulk_df.index)

    res = md.medusa(
        b_df, adata, select_ct="focal", marker_genes=list(b_df.index[:60]),
        resolution=20, fractional=True, zero_policy="zero", verbose=False,
    )

    stat_s = md.manova_pro(res, degree=3, condition=cond, n_perm=200, perm_method="sample", seed=42)
    assert stat_s["Perm_Pval"] < 0.05
    assert stat_s["N_Perm_Valid"] == 200

    stat_blk = md.manova_pro(res, degree=3, condition=cond, blocks=blocks, n_perm=200, perm_method="sample", seed=42)
    assert np.isfinite(stat_blk["Perm_Pval"])

    stat_g = md.manova_pro(res, degree=3, condition=cond, n_perm=20, perm_method="gene", seed=42)
    assert stat_g["N_Perm_Valid"] == 20
    assert np.isfinite(stat_g["Perm_Pval"])


def test_medusa_var_explain_rlrt():
    adata, bulk_df, _ = _make_synthetic_dataset(n_genes=100, n_cells=200, n_bulks=4, seed=55)
    # Add pure-noise null bulk column
    rng = np.random.default_rng(55)
    bulk_df = bulk_df.copy()
    bulk_df["NullBulk"] = rng.uniform(1.0, 10.0, size=bulk_df.shape[0])

    res = md.medusa(bulk_df, adata, select_ct="focal", marker_genes=list(bulk_df.index[:60]), resolution=20, verbose=False)
    res = md.medusa_var_explain(res, test="rlrt", n_rlrt_sim=500, seed=42)

    ve = res.var_explain["var_explain"]
    pv = res.var_explain["pval_rlrt"]
    assert ve["Bulk1"] > 0.5
    assert pv["Bulk1"] < 0.02
    assert pv["NullBulk"] > 0.05
