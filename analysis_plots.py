"""Export figures used by the notebooks"""

from pathlib import Path

from matplotlib.figure import Figure


def save_figure_pair(fig: Figure, stem: Path, *, dpi: int = 400) -> None:
    """Save PNG and PDF versions with the same tight bounding box"""

    fig.savefig(stem.with_suffix(".png"), dpi=dpi, bbox_inches="tight")
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
