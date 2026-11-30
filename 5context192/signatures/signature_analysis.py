"""Definitions shared by the COSMIC SBS96 runners and report notebook."""
from __future__ import annotations

from pathlib import Path
import sys
from typing import Sequence

import pandas as pd

STAGE_DIR = Path(__file__).resolve().parent.parent
if str(STAGE_DIR) not in sys.path:
    sys.path.insert(0, str(STAGE_DIR))

from context192_analysis import BASE_ORDER, parse_context_mutation, reverse_complement_context
from mtdna import DISPLAY_NAMES, canonical_order


GENES = canonical_order(("CO1", "CO3", "Cytb"))
GENE_LABELS = {gene: DISPLAY_NAMES[gene] for gene in GENES}
BRANCHES = ("low_Ts", "high_Ts", "high_minus_low_Ts")
BRANCH_LABELS = {
    "low_Ts": "Low transitions",
    "high_Ts": "High transitions",
    "high_minus_low_Ts": "High - low transitions",
}
SPECTRUM_TYPES = ("Ts_only", "Ts_and_Tv")

COSMIC_SBS6 = ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
SBS96_ORDER = tuple(
    f"{left}[{substitution}]{right}"
    for substitution in COSMIC_SBS6
    for left in BASE_ORDER
    for right in BASE_ORDER
)
HIGH_TRANSITIONS = frozenset(("C>T", "A>G"))
LOW_TRANSITIONS = frozenset(("G>A", "T>C"))
TRANSVERSIONS = frozenset(
    ("A>C", "A>T", "C>A", "C>G", "G>C", "G>T", "T>A", "T>G")
)
HUMAN_SCALE_COEFFICIENT = 6.6e-5


def collapse_selected_components(
    mean_long: pd.DataFrame,
    substitutions: frozenset[str],
    *,
    genes: Sequence[str] = GENES,
) -> pd.DataFrame:
    """Select SBS192 substitutions and collapse complementary contexts."""

    selected_rows: list[dict[str, object]] = []
    for row in mean_long.itertuples(index=False):
        parsed = parse_context_mutation(row.Mut)
        if parsed.central_substitution not in substitutions:
            continue
        # Merge complementary contexts into the COSMIC C/T-centred convention.
        canonical = row.Mut if parsed.reference in "CT" else reverse_complement_context(parsed)
        if canonical not in SBS96_ORDER:
            raise ValueError(f"Could not map {row.Mut!r} to a canonical SBS96 context")
        selected_rows.append(
            {
                "Gene": row.Gene,
                "MutationType": canonical,
                "Weight": float(row.Weight),
            }
        )
    if not selected_rows:
        raise ValueError(f"No components found for substitutions={sorted(substitutions)}")
    collapsed = (
        pd.DataFrame(selected_rows)
        .groupby(["Gene", "MutationType"], observed=True)["Weight"]
        .sum()
        .unstack(fill_value=0.0)
        .reindex(index=list(genes), columns=list(SBS96_ORDER), fill_value=0.0)
    )
    collapsed.index.name = "Gene"
    collapsed.columns.name = "MutationType"
    return collapsed.astype(float)


def parse_sample_name(sample: str) -> tuple[str, str]:
    parts = str(sample).split("__")
    if len(parts) != 2 or parts[1] not in SPECTRUM_TYPES:
        raise ValueError(f"Unexpected sample name: {sample!r}")
    return parts[0], parts[1]
