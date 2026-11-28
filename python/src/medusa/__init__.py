"""MeDuSA v2.0: Mixed model-based deconvolution of cell-state abundances (Python/Scanpy)."""

from .api import medusa
from .inference import manova_pro, medusa_var_explain
from .markers import medusa_marker, partition_cell_trajectory
from .result import MeDuSAResult

__version__ = "2.0.0"

__all__ = [
    "__version__",
    "MeDuSAResult",
    "medusa",
    "medusa_marker",
    "manova_pro",
    "medusa_var_explain",
    "partition_cell_trajectory",
]
