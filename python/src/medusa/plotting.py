"""Optional matplotlib visualization helpers for MeDuSA v2.0 Python results."""

from __future__ import annotations

from typing import Sequence

import numpy as np
import pandas as pd

from .result import MeDuSAResult


def plot_abundance(
    result: MeDuSAResult,
    samples: Sequence[str] | None = None,
    ncols: int = 4,
    figsize: tuple[float, float] | None = None,
    color: str = "#eb7c2d",
):
    """Plot estimated 1D cell-state abundance curves across bulk samples."""
    import matplotlib.pyplot as plt

    ab = result.abundance
    s_list = list(ab.columns) if samples is None else [str(s) for s in samples]
    if result.time_bin is not None:
        x_raw = result.time_bin.to_numpy(dtype=np.float64)
        ord_idx = np.argsort(x_raw, kind="mergesort")
        x = x_raw[ord_idx]
        ab = ab.iloc[ord_idx, :]
        xlabel = "Cell-state trajectory"
    else:
        x = np.arange(1, ab.shape[0] + 1)
        xlabel = "Cell-state index"

    n_s = len(s_list)
    nc = min(max(1, int(ncols)), n_s)
    nr = int(np.ceil(n_s / nc))
    if figsize is None:
        figsize = (3.4 * nc, 2.8 * nr)

    fig, axes = plt.subplots(nr, nc, figsize=figsize, squeeze=False)
    for idx, s in enumerate(s_list):
        ax = axes[idx // nc, idx % nc]
        ax.plot(x, ab[s].to_numpy(dtype=np.float64), color=color, linewidth=1.8)
        ax.set_title(s, fontsize=11)
        ax.set_xlabel(xlabel)
        ax.set_ylabel("Cell-state abundance")
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
    for idx in range(n_s, nr * nc):
        axes[idx // nc, idx % nc].axis("off")

    fig.tight_layout()
    return fig, axes
