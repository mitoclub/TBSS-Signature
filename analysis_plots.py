"""Shared figure style and exports used by the notebooks"""

from pathlib import Path

from matplotlib.figure import Figure


_TEXT_COLOR = "#20262E"
AMINO_ACID_PLOT_STYLE = {
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9.5,
    "axes.labelcolor": _TEXT_COLOR,
    "axes.titlecolor": _TEXT_COLOR,
    "xtick.color": _TEXT_COLOR,
    "ytick.color": _TEXT_COLOR,
    "text.color": _TEXT_COLOR,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
    "savefig.facecolor": "white",
}


def save_figure_pair(fig: Figure, stem: Path, *, dpi: int = 400) -> None:
    """Save PNG and PDF versions with the same tight bounding box"""

    fig.savefig(stem.with_suffix(".png"), dpi=dpi, bbox_inches="tight")
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
