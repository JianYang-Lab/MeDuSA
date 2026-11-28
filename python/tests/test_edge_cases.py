"""Edge-case and numerical stability tests for MeDuSA v2.0."""

import os
import tempfile

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import linalg, sparse

import medusa as md
from medusa.anndata_io import normalize_counts_to_log1p_cp10k, prepare_bulk
from medusa.deconv import decov_gp
from medusa.kernels import build_loess_smoother_matrix, compute_state_distances
from medusa.markers import _mk_spline, _mk_wilcox_scanpy
from medusa.reml import spectral_reml_batch
from test_deconv_and_anndata import _make_synthetic_dataset


def test_gp_map_covariate_unit_invariance():
    adata, bulk_df, _ = _make_synthetic_dataset(n_genes=80, n_cells=160, n_bulks=3, seed=101)
    rng = np.random.default_rng(101)
    mk = list(bulk_df.index[:60])
    cov1 = pd.DataFrame({"c1": rng.uniform(0.5, 5.0, size=len(mk))}, index=mk)
    cov2 = pd.DataFrame({"c1": cov1["c1"] * 1e-12}, index=mk)

    r1 = md.medusa(bulk_df, adata, select_ct="focal", marker_genes=mk, fix_cov=cov1, adj=True, resolution=15, verbose=False)
    r2 = md.medusa(bulk_df, adata, select_ct="focal", marker_genes=mk, fix_cov=cov2, adj=True, resolution=15, verbose=False)
    assert np.allclose(r1.abundance.to_numpy(), r2.abundance.to_numpy(), atol=1e-7, rtol=1e-6)


def test_backed_anndata_dense_csr_csc_end_to_end():
    adata_mem, bulk_df, _ = _make_synthetic_dataset(n_genes=110, n_cells=220, n_bulks=3, seed=102, sparse_x=False)
    X_dense = np.asarray(adata_mem.X, dtype=np.float64)
    mk = list(bulk_df.index[:60])

    ref_auto = md.medusa(bulk_df, adata_mem, select_ct="focal", adj=True, resolution=15, gene_number=50, nbins=6, fractional=True, verbose=False)
    ref_supp = md.medusa(bulk_df, adata_mem, select_ct="focal", marker_genes=mk, adj=True, resolution=15, fractional=True, verbose=False)

    with tempfile.TemporaryDirectory() as td:
        for fmt, X in [("dense", X_dense), ("csr", sparse.csr_matrix(X_dense)), ("csc", sparse.csc_matrix(X_dense))]:
            h5_path = os.path.join(td, f"{fmt}.h5ad")
            a_disk = ad.AnnData(X=X, obs=adata_mem.obs.copy(), var=adata_mem.var.copy())
            a_disk.write_h5ad(h5_path)
            a_backed = ad.read_h5ad(h5_path, backed="r")
            try:
                res_auto = md.medusa(bulk_df, a_backed, select_ct="focal", adj=True, resolution=15, gene_number=50, nbins=6, fractional=True, verbose=False)
                res_supp = md.medusa(bulk_df, a_backed, select_ct="focal", marker_genes=mk, adj=True, resolution=15, fractional=True, verbose=False)
                assert res_auto.marker_genes == ref_auto.marker_genes
                assert np.allclose(res_auto.abundance.to_numpy(), ref_auto.abundance.to_numpy(), atol=1e-10)
                assert np.allclose(res_supp.abundance.to_numpy(), ref_supp.abundance.to_numpy(), atol=1e-10)

                # Direct backed view passed to standalone medusa_marker()
                mk_view = md.medusa_marker(a_backed[a_backed.obs["cell_type"] == "focal"], bulk_df, gene_number=50, nbins=6)
                assert mk_view == ref_auto.marker_genes
            finally:
                a_backed.file.close()


def test_wilcox_small_bin_pool_and_full_bonferroni():
    # Two eligible bins (15 cells each) + one surviving tiny bin (3 cells, no 1D traj so not merged)
    n_expr = 10
    n_zero = 990
    n_genes = n_expr + n_zero
    n_cells = 33
    mat = np.zeros((n_genes, n_cells), dtype=np.float64)
    # Strong differential genes so selection is non-empty
    mat[0, :15] = 2.0
    mat[1, :15] = 60.0
    mat[2, 15:30] = 60.0
    # Marginal gene: 10/15 cells in b1 vs 0/18 in rest -> raw p ~ 7e-5 (< 0.01/10, > 0.01/1000)
    mat[3, :10] = 20.0
    mat[4:10, :] = 1.0

    all_genes = [f"G{i}" for i in range(n_genes)]
    bins = np.array(["b1"] * 15 + ["b2"] * 15 + ["tiny"] * 3, dtype=object)

    mk_small_univ, _ = _mk_wilcox_scanpy(mat, all_genes, all_genes[:n_expr], bins, gene_number=20, traj=None)
    mk_full_univ, _ = _mk_wilcox_scanpy(mat, all_genes, all_genes, bins, gene_number=20, traj=None)
    # Adding 990 unexpressed common genes MUST inflate Bonferroni denominator and drop marginal G3
    assert "G3" in mk_small_univ["b1"]
    assert "G3" not in mk_full_univ["b1"]

    # Surviving <=3-cell bin must remain in the 'rest' comparison pool:
    # making G0 huge in 'tiny' lowers b1-vs-rest log2FC below 0.25 and excludes G0
    assert "G0" in mk_small_univ["b1"]
    mat_tiny_high = mat.copy()
    mat_tiny_high[0, 30:] = 1000.0
    mk_tiny_high, _ = _mk_wilcox_scanpy(mat_tiny_high, all_genes, all_genes[:n_expr], bins, gene_number=20, traj=None)
    assert "G0" not in mk_tiny_high["b1"]


def test_sparse_duplicate_entries_and_sparse_arrays():
    # Duplicate (0, 0) entries 1 + 2 must equal single entry 3 after log1p(CP10K)
    coo = sparse.coo_matrix(([1.0, 2.0, 3.0], ([0, 0, 1], [0, 0, 0])), shape=(2, 1))
    csc_dup = coo.tocsc()  # does NOT automatically sum duplicates until requested
    log_gc = normalize_counts_to_log1p_cp10k(csc_dup, ["g0", "g1"], ["g0", "g1"])
    vals = log_gc.toarray().ravel()
    assert vals[0] == pytest.approx(vals[1], rel=1e-12, abs=1e-12)

    # csr_array and csc_array inputs work through full medusa() + Scanpy Wilcoxon
    adata, bulk_df, _ = _make_synthetic_dataset(n_genes=120, n_cells=220, n_bulks=2, seed=104, sparse_x=False)
    X_arr = np.asarray(adata.X, dtype=np.float64)
    for sp_cls in (sparse.csr_array, sparse.csc_array):
        ad_sp = ad.AnnData(X=sp_cls(X_arr), obs=adata.obs.copy(), var=adata.var.copy())
        res = md.medusa(bulk_df, ad_sp, select_ct="focal", resolution=15, gene_number=50, nbins=6, fractional=True, verbose=False)
        assert np.allclose(res.abundance.sum(axis=0), 1.0, atol=1e-10)


def test_reml_singular_unbounded_roundoff_and_flat_covariance():
    # Rank-1 singular covariance with exact response in signal space
    z = np.arange(1.0, 11.0, dtype=np.float64)
    A = np.outer(z, z) / 10.0
    eigvals, U = linalg.eigh(A)
    lam = np.maximum(eigvals, 0.0)
    X = np.ones((10, 1), dtype=np.float64)
    fit_sing = spectral_reml_batch(U.T @ z[:, None], U.T @ X, lam)
    assert not fit_sing["ok"][0]
    assert fit_sing["singular_unbounded"][0]
    assert np.isnan(fit_sing["sg2"][0])
    assert np.isnan(fit_sing["se2"][0])
    assert np.isposinf(fit_sing["logL"][0])

    # Flat spectrum A = I: variance split is unidentifiable (not zero biological signal)
    G = 12
    X_id = np.ones((G, 1), dtype=np.float64)
    y_id = np.arange(1.0, G + 1.0)[:, None]
    fit_flat = spectral_reml_batch(y_id, X_id, np.ones(G, dtype=np.float64))
    assert not fit_flat["ok"][0]
    assert fit_flat["unidentifiable"][0]
    assert np.isnan(fit_flat["sg2"][0])
    assert np.isnan(fit_flat["se2"][0])

    # Unidentifiable GP fit: E = I (states == genes, A_sig = I/M, no heterogeneity)
    M = 8
    genes = [f"G{i}" for i in range(M)]
    states = [f"s{i}" for i in range(M)]
    E_df = pd.DataFrame(np.eye(M), index=genes, columns=states)
    Z_df = E_df.copy()
    Y_df = pd.DataFrame({"B1": np.linspace(1.0, 2.0, M)}, index=genes)
    X_df = pd.DataFrame({"Intercept": np.ones(M)}, index=genes)
    D_orth = np.ones((M, M)) - np.eye(M)
    gp = decov_gp(
        Y_df, Z_df, E_df, X_df, np.array(states, dtype=object), states, D_orth,
        mode="gp_blup", kernel="rbf", ell_grid=(1e-6,), alpha_het_grid=(0.0,), gene_weight="none",
    )
    assert not gp["model_info"]["fit_ok"]["B1"]
    assert gp["model_info"]["unidentifiable"]["B1"]
    assert not gp["model_info"]["zero_signal"]["B1"]
    assert np.all(np.isnan(gp["abundance"]["B1"].to_numpy()))
    assert np.all(np.isnan(gp["se"]["B1"].to_numpy()))


def test_geodesic_coincident_and_tiny_edges():
    coords_dup = np.array([[0.0], [0.0], [1.0], [2.0]])
    D_dup = compute_state_distances(coords_dup, metric="geodesic", k_nn=2)
    assert D_dup[0, 1] == 0.0
    assert D_dup[0, 2] == pytest.approx(1.0)
    assert D_dup[0, 3] == pytest.approx(2.0)

    coords_tiny = np.array([[0.0], [1e-12], [2e-12], [3e-12]])
    D_tiny = compute_state_distances(coords_tiny, metric="geodesic", k_nn=2)
    assert np.all(np.isfinite(D_tiny))
    assert D_tiny[0, 3] == pytest.approx(3e-12, rel=1e-6)


def test_loess_small_M_returns_identity_not_kernel():
    t8 = np.linspace(0.0, 1.0, 8)
    S8 = build_loess_smoother_matrix(t8, span=0.35)
    assert S8 is not None
    assert np.allclose(S8, np.eye(8), atol=1e-12)


def test_spline_unit_invariance_and_fallback_knots():
    adata, bulk_df, _ = _make_synthetic_dataset(n_genes=100, n_cells=150, n_bulks=2, seed=108)
    ad_f = adata[adata.obs["cell_type"] == "focal"].copy()
    pt0 = ad_f.obs["cell_trajectory"].to_numpy(dtype=np.float64)

    ad_tiny = ad_f.copy()
    ad_tiny.obs["cell_trajectory"] = pt0 * 1e-6
    ad_shift = ad_f.copy()
    ad_shift.obs["cell_trajectory"] = 1000.0 + pt0 * 1e-6

    mk0 = md.medusa_marker(ad_f, bulk_df, gene_number=40, nbins=6, k=10, method="spline")
    mk_tiny = md.medusa_marker(ad_tiny, bulk_df, gene_number=40, nbins=6, k=10, method="spline")
    mk_shift = md.medusa_marker(ad_shift, bulk_df, gene_number=40, nbins=6, k=10, method="spline")
    assert mk0 == mk_tiny == mk_shift

    # Repeated-quantile fallback rounding (u_int length 4, n_int = 1 -> R selects index 2 (1-based) = 1 (0-based))
    idx_k = np.unique(np.rint(np.linspace(1.0, 4.0, 3)[1:-1]).astype(int) - 1)
    assert idx_k.tolist() == [1]


def test_missing_categorical_cell_type_excluded_from_covariates():
    adata, bulk_df, _ = _make_synthetic_dataset(n_genes=80, n_cells=120, n_bulks=2, seed=109)
    ct = pd.Categorical(adata.obs["cell_type"].tolist(), categories=["focal", "bg"])
    ct = ct.set_categories(["focal", "bg"])
    ct_series = pd.Series(ct, index=adata.obs_names)
    # Mark half of bg cells as missing (NaN)
    bg_idx = np.where(adata.obs["cell_type"] == "bg")[0]
    ct_series.iloc[bg_idx[: len(bg_idx) // 2]] = np.nan
    adata.obs["cell_type"] = ct_series

    res = md.medusa(bulk_df, adata, select_ct="focal", marker_genes=list(bulk_df.index[:50]), adj=True, resolution=15, verbose=False)
    assert list(res.covariates.columns) == ["Intercept", "bg"]
    assert "nan" not in res.covariates.columns


def test_integer_indexed_metadata_and_sparse_obsm():
    adata, bulk_df, _ = _make_synthetic_dataset(n_genes=80, n_cells=120, n_bulks=4, seed=110)
    # Give numeric string obs_names and integer-indexed coords/dist/condition/blocks
    adata.obs_names = pd.Index([str(i) for i in range(adata.n_obs)])
    bulk_df.columns = [str(100 + j) for j in range(bulk_df.shape[1])]
    mk = list(bulk_df.index[:50])

    # Sparse obsm
    adata.obsm["X_sp"] = sparse.csr_matrix(adata.obsm["X_umap"])
    res_sp = md.medusa(bulk_df, adata, select_ct="focal", marker_genes=mk, obsm_key="X_sp", resolution=10, verbose=False)
    assert res_sp.abundance.shape == (10, 4)

    # Integer-indexed coords DataFrame
    coords_df = pd.DataFrame(adata.obsm["X_umap"], index=np.arange(adata.n_obs), columns=["u1", "u2"])
    res_df = md.medusa(bulk_df, adata, select_ct="focal", marker_genes=mk, coords=coords_df, resolution=10, verbose=False)
    assert np.allclose(res_sp.abundance.to_numpy(), res_df.abundance.to_numpy(), atol=1e-12)

    # Integer-indexed dist_matrix DataFrame (state labels "0", "1", "2")
    adata.obs["int_state"] = [str(i % 3) for i in range(adata.n_obs)]
    dm_int = pd.DataFrame([[0.0, 1.0, 2.0], [1.0, 0.0, 1.0], [2.0, 1.0, 0.0]], index=[0, 1, 2], columns=[0, 1, 2])
    res_dm = md.medusa(bulk_df, adata, select_ct="focal", marker_genes=mk, state_col="int_state", dist_matrix=dm_int, verbose=False)
    assert res_dm.abundance.shape == (3, 4)

    # Integer-indexed condition & blocks Series and int-keyed dict
    cond_ser = pd.Series(["A", "A", "B", "B"], index=[100, 101, 102, 103])
    blk_dict = {100: "D1", 101: "D2", 102: "D1", 103: "D2"}
    stat = md.manova_pro(res_sp, degree=2, condition=cond_ser, blocks=blk_dict, n_perm=20, seed=42)
    assert np.isfinite(stat["Perm_Pval"])


def test_duplicate_bulk_sample_repair_no_collision():
    df = pd.DataFrame(np.ones((6, 3)), index=[f"G{i}" for i in range(6)], columns=["A", "A", "A.1"])
    with pytest.warns(RuntimeWarning, match="Duplicate sample names"):
        out = prepare_bulk(df)
    assert list(out.columns) == ["A", "A.2", "A.1"]
    assert not out.columns.duplicated().any()


def test_gene_perm_manova_replays_custom_car_seed():
    adata, bulk_df, _ = _make_synthetic_dataset(n_genes=70, n_cells=100, n_bulks=6, seed=113)
    mk = list(bulk_df.index[:50])
    # 2D CAR with 100 cells (> 60 Nystrom landmarks) and custom seed=19
    res = md.medusa(
        bulk_df, adata, select_ct="focal", marker_genes=mk, obsm_key="X_umap",
        resolution=12, model="lmm_gls", car=True, phi=(0.3, 0.7),
        smooth=False, fractional=True, zero_policy="zero", seed=19, verbose=False,
    )
    cond = ["A", "A", "A", "B", "B", "B"]
    stat = md.manova_pro(res, degree=2, condition=cond, n_perm=5, perm_method="gene", seed=77)
    assert stat["Obs_F_used"] == pytest.approx(stat["approx_F"], rel=1e-10, abs=1e-10)


def test_blocked_manova_level_ordering():
    adata, bulk_df, _ = _make_synthetic_dataset(n_genes=80, n_cells=160, n_bulks=6, seed=114)
    res = md.medusa(bulk_df, adata, select_ct="focal", marker_genes=list(bulk_df.index[:50]), resolution=15, fractional=True, verbose=False)
    cond = ["A", "B", "A", "B", "A", "B"]
    # Ordinary labels ["B2","B2","B1","B1","B3","B3"] must sort to B1, B2, B3 (same as pd.Categorical(sorted))
    blk_ord = ["B2", "B2", "B1", "B1", "B3", "B3"]
    blk_cat_sorted = pd.Categorical(blk_ord, categories=["B1", "B2", "B3"])
    s1 = md.manova_pro(res, degree=2, condition=cond, blocks=blk_ord, n_perm=49, seed=42)
    s2 = md.manova_pro(res, degree=2, condition=cond, blocks=blk_cat_sorted, n_perm=49, seed=42)
    assert s1["Exceed_Count"] == s2["Exceed_Count"]
    assert s1["Perm_Pval"] == s2["Perm_Pval"]


def test_manifold_state_naming_first_occurrence_order():
    rng = np.random.default_rng(115)
    # 6 cells with 3 unique 2D coords in non-lexicographic first-occurrence order
    coords = np.array([
        [1.0, 0.0],
        [0.0, 0.0],
        [1.0, 0.0],
        [0.5, 0.0],
        [0.0, 0.0],
        [0.5, 0.0],
    ])
    X = rng.uniform(1.0, 5.0, size=(6, 20))
    genes = [f"G{i}" for i in range(20)]
    adata = ad.AnnData(
        X=X,
        obs=pd.DataFrame({"cell_type": ["focal"] * 6}, index=[f"c{i}" for i in range(6)]),
        var=pd.DataFrame(index=genes),
    )
    bulk = pd.DataFrame({"B1": rng.uniform(1.0, 5.0, size=20)}, index=genes)
    res = md.medusa(bulk, adata, select_ct="focal", marker_genes=genes, coords=coords, resolution=3, verbose=False)
    assert list(res.state_coords.index) == ["state1", "state2", "state3"]
    assert np.allclose(res.state_coords.loc["state1"].to_numpy(), [1.0, 0.0])
    assert np.allclose(res.state_coords.loc["state2"].to_numpy(), [0.0, 0.0])
    assert np.allclose(res.state_coords.loc["state3"].to_numpy(), [0.5, 0.0])


def test_to_anndata_copy_isolation_and_plot_sorting():
    adata, bulk_df, _ = _make_synthetic_dataset(n_genes=80, n_cells=120, n_bulks=2, seed=116)
    res = md.medusa(bulk_df, adata, select_ct="focal", marker_genes=list(bulk_df.index[:50]), resolution=10, verbose=False)
    orig_val = float(res.abundance.iloc[0, 0])
    out_ad = res.to_anndata()
    out_ad.X[0, 0] = -999.0
    out_ad.layers["raw_abundance"][0, 0] = -888.0
    assert float(res.abundance.iloc[0, 0]) == orig_val
    assert float(res.raw_abundance.iloc[0, 0]) == orig_val

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from medusa.plotting import plot_abundance
    except ImportError:
        return

    # Scramble state order in a 1D result and verify plot_abundance plots monotonically sorted x
    perm_idx = res.abundance.index[::-1]
    res_unsorted = md.MeDuSAResult(
        abundance=res.abundance.loc[perm_idx],
        se=res.se.loc[perm_idx],
        raw_abundance=res.raw_abundance.loc[perm_idx],
        raw_se=res.raw_se.loc[perm_idx],
        time_bin=res.time_bin.loc[perm_idx],
        state_coords=res.state_coords.loc[perm_idx],
        marker_genes=res.marker_genes,
        exp_cell=res.exp_cell,
        exp_bulk=res.exp_bulk,
        covariates=res.covariates,
        model_info=res.model_info,
    )
    fig, axes = plot_abundance(res_unsorted, ncols=2)
    try:
        xdata = axes.ravel()[0].lines[0].get_xdata()
        assert np.all(np.diff(xdata) >= 0.0)
    finally:
        plt.close(fig)
