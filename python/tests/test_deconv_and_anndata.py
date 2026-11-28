"""Integration tests for AnnData / Scanpy inputs, GP-MAP+, GP-BLUP, LMM-GLS+CAR, and 2D manifolds."""

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

import medusa as md


def _make_synthetic_dataset(n_genes=120, n_cells=300, n_bulks=6, seed=42, sparse_x=True):
    rng = np.random.default_rng(seed)
    pt = np.sort(rng.uniform(0.0, 1.0, size=n_cells))
    centers = rng.uniform(0.0, 1.0, size=n_genes)
    widths = rng.uniform(0.08, 0.25, size=n_genes)
    mu = 0.5 + 8.0 * np.exp(-0.5 * ((pt[None, :] - centers[:, None]) / widths[:, None]) ** 2)
    counts_gc = rng.poisson(mu).astype(np.float64)
    # Normalize per cell to CP1K
    counts_gc = counts_gc / np.maximum(counts_gc.sum(axis=0, keepdims=True), 1.0) * 1000.0

    # Add a background cell type
    n_bg = 60
    bg_mu = rng.uniform(0.5, 4.0, size=(n_genes, 1))
    bg_gc = rng.poisson(np.repeat(bg_mu, n_bg, axis=1)).astype(np.float64)
    bg_gc = bg_gc / np.maximum(bg_gc.sum(axis=0, keepdims=True), 1.0) * 1000.0

    all_gc = np.hstack([counts_gc, bg_gc])
    genes = [f"Gene{i}" for i in range(n_genes)]
    cells = [f"Cell{i}" for i in range(n_cells + n_bg)]
    obs = pd.DataFrame(
        {
            "cell_type": ["focal"] * n_cells + ["bg"] * n_bg,
            "cell_trajectory": np.concatenate([pt, np.full(n_bg, np.nan)]),
            "state_label": [f"st{int(p * 10)}" for p in pt] + ["bg"] * n_bg,
        },
        index=cells,
    )
    X = sparse.csr_matrix(all_gc.T) if sparse_x else all_gc.T
    adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))
    # Distinct layer values (2x scaled counts, linear) so layer="counts" genuinely tests layer dispatch
    adata.layers["counts"] = sparse.csc_matrix((all_gc * 2.0).T)
    # Also store an explicit corrupted X copy test via layer="cp1k"
    adata.layers["cp1k"] = sparse.csc_matrix(all_gc.T)
    adata.obsm["X_umap"] = np.column_stack(
        [np.concatenate([pt, rng.uniform(2, 3, n_bg)]), np.concatenate([np.sin(np.pi * pt), rng.uniform(-1, 1, n_bg)])]
    )

    # Generate true unimodal & bimodal bulk mixtures from focal cells
    bins = md.partition_cell_trajectory(pt, 25)
    bin_order = [f"bin{i}" for i in range(1, 26)]
    bulks = {}
    truth = {}
    peaks = [0.2, 0.35, 0.5, 0.65, 0.8, 0.25]
    for s_idx, pk in enumerate(peaks[:n_bulks]):
        w_c = np.exp(-0.5 * ((pt - pk) / 0.10) ** 2)
        w_c /= w_c.sum()
        b_vec = counts_gc @ w_c + rng.normal(0.0, 0.05, size=n_genes)
        b_vec = np.maximum(b_vec, 0.0)
        b_vec = b_vec / b_vec.sum() * 1000.0
        bulks[f"Bulk{s_idx + 1}"] = b_vec
        t_vec = np.array([w_c[bins == b].sum() for b in bin_order])
        truth[f"Bulk{s_idx + 1}"] = t_vec

    bulk_df = pd.DataFrame(bulks, index=genes)
    truth_df = pd.DataFrame(truth, index=bin_order)
    return adata, bulk_df, truth_df


def test_medusa_gp_map_accuracy_and_anndata_interop():
    adata, bulk_df, truth_df = _make_synthetic_dataset()
    res = md.medusa(
        bulk=bulk_df,
        adata=adata,
        select_ct="focal",
        marker_genes=list(bulk_df.index[:80]),
        resolution=25,
        model="gp_map",
        fractional=True,
        verbose=False,
    )
    assert res.abundance.shape == (25, 6)
    assert np.allclose(res.abundance.sum(axis=0), 1.0, atol=1e-10)
    assert np.all(res.abundance.to_numpy() >= 0.0)
    assert np.all(np.isnan(res.se.to_numpy()))

    # High correlation with true synthetic trajectory abundance
    obs_v = truth_df.to_numpy().ravel()
    est_v = res.abundance.reindex(truth_df.index).to_numpy().ravel()
    corr = float(np.corrcoef(obs_v, est_v)[0, 1])
    assert corr > 0.88

    # AnnData bulk input & write_to_adata / to_anndata with distinct layer check
    bulk_ad = ad.AnnData(
        X=bulk_df.T.to_numpy(),
        obs=pd.DataFrame(index=bulk_df.columns),
        var=pd.DataFrame(index=bulk_df.index),
    )
    adata_corrupt_x = adata.copy()
    adata_corrupt_x.X = np.ones_like(adata_corrupt_x.X.toarray() if sparse.issparse(adata_corrupt_x.X) else adata_corrupt_x.X)
    res2 = md.medusa(
        bulk=bulk_ad,
        adata=adata_corrupt_x,
        select_ct="focal",
        marker_genes=list(bulk_df.index[:80]),
        resolution=25,
        layer="cp1k",
        fractional=True,
        verbose=False,
    )
    assert np.allclose(res.abundance.to_numpy(), res2.abundance.to_numpy(), atol=1e-12)

    out_ad = res2.to_anndata()
    assert out_ad.shape == (6, 25)
    res2.write_to_adata(bulk_ad)
    assert "X_medusa" in bulk_ad.obsm
    assert bulk_ad.obsm["X_medusa"].shape == (6, 25)


def test_medusa_all_models_and_covariates():
    adata, bulk_df, _ = _make_synthetic_dataset(n_genes=90, n_cells=180, n_bulks=3, sparse_x=False)
    mk = list(bulk_df.index[:60])

    # GP-BLUP with plug-in SE
    res_blup = md.medusa(bulk_df, adata, select_ct="focal", marker_genes=mk, resolution=20, model="gp_blup", adj=True, verbose=False)
    assert np.all(np.isfinite(res_blup.se.to_numpy()))
    assert res_blup.covariates.shape[1] == 2

    # LMM-GLS + Woodbury CAR
    res_car = md.medusa(
        bulk_df, adata, select_ct="focal", marker_genes=mk, resolution=20,
        model="lmm_gls", car=True, phi=(0.2, 0.5, 0.8), smooth=True, fractional=True, verbose=False,
    )
    assert np.allclose(res_car.abundance.sum(axis=0), 1.0, atol=1e-10)


def test_medusa_branching_obsm_and_state_col_only():
    adata, bulk_df, _ = _make_synthetic_dataset(n_genes=90, n_cells=180, n_bulks=3)
    mk = list(bulk_df.index[:60])

    res_2d = md.medusa(
        bulk_df, adata, select_ct="focal", marker_genes=mk,
        obsm_key="X_umap", dist_metric="geodesic", resolution=15, fractional=True, verbose=False,
    )
    assert res_2d.abundance.shape == (15, 3)
    assert res_2d.state_coords.shape == (15, 2)

    # state_col-only mode without cell_trajectory
    adata_no_pt = adata.copy()
    del adata_no_pt.obs["cell_trajectory"]
    res_st = md.medusa(
        bulk_df, adata_no_pt, select_ct="focal", marker_genes=mk,
        state_col="state_label", fractional=True, verbose=False,
    )
    assert res_st.time_bin is None
    assert np.allclose(res_st.abundance.sum(axis=0), 1.0, atol=1e-10)
