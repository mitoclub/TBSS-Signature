"""Mitochondrial gene metadata on the shared human rCRS scale (NC_012920.1)"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

MTDNA_LENGTH = 16_569
"""Human rCRS genome length in base pairs"""

ORIL_START = 5_730
"""First rCRS position of the light-strand origin"""


@dataclass(frozen=True)
class MitochondrialGene:
    """One protein-coding gene in the human rCRS reference"""

    key: str
    display: str
    start: int
    end: int
    strand: str


MTDNA_GENES: tuple[MitochondrialGene, ...] = (
    MitochondrialGene("ND1", "ND1", 3_307, 4_262, "H"),
    MitochondrialGene("ND2", "ND2", 4_470, 5_511, "H"),
    MitochondrialGene("CO1", "COX1", 5_904, 7_445, "H"),
    MitochondrialGene("CO2", "COX2", 7_586, 8_269, "H"),
    MitochondrialGene("A8", "ATP8", 8_366, 8_572, "H"),
    MitochondrialGene("A6", "ATP6", 8_527, 9_207, "H"),
    MitochondrialGene("CO3", "COX3", 9_207, 9_990, "H"),
    MitochondrialGene("ND3", "ND3", 10_059, 10_404, "H"),
    MitochondrialGene("ND4L", "ND4L", 10_470, 10_766, "H"),
    MitochondrialGene("ND4", "ND4", 10_760, 12_137, "H"),
    MitochondrialGene("ND5", "ND5", 12_337, 14_148, "H"),
    MitochondrialGene("ND6", "ND6", 14_149, 14_673, "L"),
    MitochondrialGene("Cytb", "CytB", 14_747, 15_887, "H"),
)
"""The 13 protein-coding genes in rCRS start order"""

GENES_BY_KEY = {gene.key: gene for gene in MTDNA_GENES}

CANONICAL_ORDER: tuple[str, ...] = tuple(gene.key for gene in MTDNA_GENES)

DISPLAY_NAMES: dict[str, str] = {gene.key: gene.display for gene in MTDNA_GENES}

MAJOR_ARC_HEAVY_STRAND: tuple[str, ...] = tuple(
    gene.key
    for gene in MTDNA_GENES
    if gene.strand == "H" and gene.start >= ORIL_START
)
"""The ten heavy-strand Major Arc genes downstream of OriL"""

# Major Arc palette for the MIDORI2 figures
MAJOR_ARC_GENE_COLORS: dict[str, str] = {
    "ND1": "#B07AA1",
    "ND2": "#CC79A7",
    "CO1": "#0072B2",
    "CO2": "#348ABD",
    "A8": "#E69F00",
    "A6": "#F0B44D",
    "CO3": "#56B4E9",
    "ND3": "#8E6CBE",
    "ND4L": "#9B7EBD",
    "ND4": "#7A5195",
    "ND5": "#5F4B8B",
    "ND6": "#D55E00",
    "Cytb": "#009E73",
}


def canonical_order(
    genes: Iterable[str], *, min_genes: int = 0, max_genes: int | None = None
) -> tuple[str, ...]:
    """Sort known, unique gene keys by rCRS position"""

    selected = tuple(genes)
    if max_genes is not None and not min_genes <= len(selected) <= max_genes:
        raise ValueError(f"genes must contain between {min_genes} and {max_genes} entries")
    if max_genes is None and len(selected) < min_genes:
        raise ValueError(f"genes must contain at least {min_genes} entries")
    if len(set(selected)) != len(selected):
        raise ValueError(f"genes must be unique: {selected}")
    unknown = [key for key in selected if key not in GENES_BY_KEY]
    if unknown:
        raise KeyError(
            f"Unknown mitochondrial genes: {unknown}. "
            f"Known keys: {', '.join(CANONICAL_ORDER)}"
        )
    return tuple(sorted(selected, key=CANONICAL_ORDER.index))


def gene_metadata_frame(genes: Iterable[str], *, plot_label: bool = False):
    """Build an ordered table of rCRS positions and DssH, with optional axis labels"""

    import pandas as pd

    ordered = canonical_order(genes, min_genes=2)
    records = [GENES_BY_KEY[key] for key in ordered]
    arc_labels = ["beginning"] + ["middle"] * (len(records) - 2) + ["end"]
    frame = pd.DataFrame(
        {
            "Gene": [record.key for record in records],
            "display_gene": [record.display for record in records],
            "arc_position": arc_labels,
            "rCRS_start": [record.start for record in records],
            "rCRS_end": [record.end for record in records],
        }
    )
    frame["rCRS_midpoint"] = (frame["rCRS_start"] + frame["rCRS_end"]) / 2
    # The unwrapped proxy can exceed 1 and is negative upstream of OriL
    frame["dssh_proxy"] = 2 * (frame["rCRS_midpoint"] - ORIL_START) / MTDNA_LENGTH
    if plot_label:
        frame["plot_label"] = (
            frame["display_gene"]
            + "\nDssH="
            + frame["dssh_proxy"].map(lambda value: f"{value:.3f}")
        )
    return frame


def validate_gene_metadata(gene_metadata, genes, *, gene_col, tsss_col, label_col):
    """Select one complete, finite position per gene and sort by position"""

    import numpy as np
    import pandas as pd

    columns = [gene_col, tsss_col]
    if label_col is not None:
        columns.append(label_col)
    missing = set(columns).difference(gene_metadata.columns)
    if missing:
        raise ValueError(f"gene_metadata is missing columns: {sorted(missing)}")
    metadata = gene_metadata.loc[gene_metadata[gene_col].isin(genes), columns].copy()
    if metadata[gene_col].duplicated().any():
        raise ValueError("gene_metadata must contain one row per gene")
    absent = set(genes).difference(metadata[gene_col])
    if absent:
        raise ValueError(f"gene_metadata is missing genes: {sorted(absent)}")
    positions = pd.to_numeric(metadata[tsss_col], errors="coerce")
    if not np.isfinite(positions.to_numpy(dtype=float, na_value=np.nan)).all():
        raise ValueError(f"{tsss_col} values must be numeric, complete, and finite")
    if label_col is not None and metadata[label_col].isna().any():
        raise ValueError(f"{label_col} values must be complete")
    if positions.duplicated().any():
        raise ValueError(f"{tsss_col} values must be unique across genes")
    metadata[tsss_col] = positions
    return metadata.sort_values(tsss_col).reset_index(drop=True)


__all__ = [
    "MTDNA_LENGTH",
    "ORIL_START",
    "MitochondrialGene",
    "MTDNA_GENES",
    "GENES_BY_KEY",
    "CANONICAL_ORDER",
    "DISPLAY_NAMES",
    "MAJOR_ARC_HEAVY_STRAND",
    "MAJOR_ARC_GENE_COLORS",
    "canonical_order",
    "gene_metadata_frame",
    "validate_gene_metadata",
]
