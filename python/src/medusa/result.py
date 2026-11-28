"""Result container for MeDuSA v2.0 deconvolution and downstream inference."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import anndata as ad
import numpy as np
import pandas as pd


@dataclass
class MeDuSAResult:
    """Container storing MeDuSA deconvolution estimates and provenance.

    Attributes
    ----------
    abundance : pd.DataFrame
        Estimated cell-state abundances (states x samples), after any requested
        post-hoc smoothing and/or fractional normalization.
    se : pd.DataFrame
        Standard errors aligned with ``abundance`` (NaN when nonlinear
        estimation or post-processing invalidates Gaussian plug-in SEs).
    raw_abundance : pd.DataFrame
        Raw estimated cell-state abundances prior to smoothing/normalization.
    raw_se : pd.DataFrame
        Raw plug-in standard errors (NaN for nonlinear ``gp_map`` or deshrunk ``gp_blup``).
    time_bin : pd.Series | None
        Median pseudotime coordinate per cell state for 1D trajectories.
    state_coords : pd.DataFrame | None
        Cell-state coordinate centroids (states x dims).
    marker_genes : list[str]
        Signature genes used for deconvolution.
    exp_cell : pd.DataFrame
        Focal reference single-cell expression matrix (genes x cells).
    exp_bulk : pd.DataFrame
        Bulk RNA-seq expression matrix restricted to ``marker_genes`` (genes x samples).
    covariates : pd.DataFrame
        Full-rank fixed-effect covariate design matrix (genes x covariates).
    model_info : dict[str, Any]
        REML hyperparameters, diagnostics, and preprocessing metadata.
    var_explain : dict[str, Any]
        Results populated by :func:`medusa.medusa_var_explain`.
    """

    abundance: pd.DataFrame
    se: pd.DataFrame
    raw_abundance: pd.DataFrame
    raw_se: pd.DataFrame
    time_bin: pd.Series | None
    state_coords: pd.DataFrame | None
    marker_genes: list[str]
    exp_cell: pd.DataFrame
    exp_bulk: pd.DataFrame
    covariates: pd.DataFrame
    model_info: dict[str, Any] = field(default_factory=dict)
    var_explain: dict[str, Any] = field(default_factory=dict)

    @property
    def n_states(self) -> int:
        return self.abundance.shape[0]

    @property
    def n_samples(self) -> int:
        return self.abundance.shape[1]

    @property
    def n_genes(self) -> int:
        return len(self.marker_genes)

    def to_anndata(self) -> ad.AnnData:
        """Export cell-state abundances as an AnnData object (samples x states)."""
        obs = pd.DataFrame(index=self.abundance.columns.astype(str))
        if self.var_explain and "var_explain" in self.var_explain:
            ve = self.var_explain["var_explain"]
            if isinstance(ve, pd.Series):
                obs["medusa_var_explain"] = ve.reindex(obs.index).to_numpy()
            if "pval_var_explain" in self.var_explain:
                pv = self.var_explain["pval_var_explain"]
                if isinstance(pv, pd.Series):
                    obs["medusa_pval_var_explain"] = pv.reindex(obs.index).to_numpy()

        var = pd.DataFrame(index=self.abundance.index.astype(str))
        if self.time_bin is not None:
            var["time_bin"] = self.time_bin.reindex(var.index).to_numpy()
        if self.state_coords is not None:
            for col in self.state_coords.columns:
                var[f"coord_{col}"] = self.state_coords.reindex(var.index)[col].to_numpy()

        layers: dict[str, np.ndarray] = {
            "raw_abundance": self.raw_abundance.T.to_numpy(dtype=np.float64, copy=True),
            "se": self.se.T.to_numpy(dtype=np.float64, copy=True),
            "raw_se": self.raw_se.T.to_numpy(dtype=np.float64, copy=True),
        }
        uns: dict[str, Any] = {
            "marker_genes": list(self.marker_genes),
            "model": self.model_info.get("model"),
            "gene_weight": self.model_info.get("gene_weight"),
            "fractional": self.model_info.get("fractional"),
            "se_status": self.model_info.get("se_status"),
        }
        return ad.AnnData(
            X=self.abundance.T.to_numpy(dtype=np.float64, copy=True),
            obs=obs,
            var=var,
            layers=layers,
            uns=uns,
        )

    def write_to_adata(self, bulk_adata: ad.AnnData, key: str = "medusa") -> ad.AnnData:
        """Attach deconvolution abundances and metadata to a bulk AnnData (samples x genes)."""
        sample_order = bulk_adata.obs_names.astype(str)
        missing = [s for s in sample_order if s not in self.abundance.columns]
        if missing:
            raise ValueError(
                f"bulk_adata contains samples absent from MeDuSAResult (e.g. {missing[0]!r})."
            )
        aligned = self.abundance.loc[:, sample_order]
        bulk_adata.obsm[f"X_{key}"] = aligned.T.to_numpy(dtype=np.float64)
        bulk_adata.uns[key] = {
            "state_names": list(self.abundance.index),
            "time_bin": None if self.time_bin is None else self.time_bin.to_numpy(dtype=np.float64),
            "marker_genes": list(self.marker_genes),
            "model": self.model_info.get("model"),
            "fractional": self.model_info.get("fractional"),
        }
        return bulk_adata

    def __repr__(self) -> str:
        model = self.model_info.get("model", "unknown")
        frac = self.model_info.get("fractional", False)
        return (
            f"MeDuSAResult(n_states={self.n_states}, n_samples={self.n_samples}, "
            f"n_genes={self.n_genes}, model={model!r}, fractional={frac})"
        )
