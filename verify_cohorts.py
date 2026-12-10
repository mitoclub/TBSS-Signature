"""Check mammalian mutation-spectrum cohorts, profile sizes and DssH tables

Run from the repository root with `python verify_cohorts.py`
"""

from __future__ import annotations

from itertools import combinations
from pathlib import Path

import pandas as pd

from mtdna import CANONICAL_ORDER, canonical_order, gene_metadata_frame

ROOT = Path(__file__).resolve().parent
CLASS_FILTER = "Mammalia"
SPECTRA_DIR = ROOT / "mutation_spectra"
COVERAGE_DIR = SPECTRA_DIR / "inputs_and_coverage"
SPECTRUM_12 = COVERAGE_DIR / "source_data/MutSpecVertebrates12.csv.gz"
SPECTRUM_192 = COVERAGE_DIR / "source_data/MutSpecVertebrates192.csv.gz"

# Source, genes, saved cohort and profile size by stage
COHORTS = {
    "Gene comparison": (
        SPECTRUM_12,
        ("CO1", "Cytb"),
        SPECTRA_DIR / "gene_comparison/results/common_species_CO1_vs_Cytb.csv",
        12,
    ),
    "Positional analysis": (
        SPECTRUM_12,
        ("CO1", "CO3", "Cytb"),
        SPECTRA_DIR / "positional_analysis/results/matched_species_CO1_CO3_Cytb.csv",
        12,
    ),
    "Sequence context": (
        SPECTRUM_192,
        ("CO1", "CO3", "Cytb"),
        SPECTRA_DIR / "sequence_context/results/matched_species_CO1_CO3_Cytb.csv",
        192,
    ),
}

PROXY_TABLES = (
    SPECTRA_DIR / "positional_analysis/results/gene_tsss_proxy.csv",
    SPECTRA_DIR / "sequence_context/results/gene_tsss_proxy.csv",
)


if __name__ == "__main__":
    assert canonical_order(reversed(CANONICAL_ORDER)) == CANONICAL_ORDER
    for genes in (("Cytb", "CO1"), ("Cytb", "CO3", "CO1"), ("ND2", "CO1")):
        assert canonical_order(genes) == canonical_order(sorted(genes)), genes
    print("Gene order: canonical rCRS order is stable for any input order.")

    mammal_profiles = {}
    species_by_gene = {}
    for source in (SPECTRUM_12, SPECTRUM_192):
        table = pd.read_csv(source, usecols=["Class", "Gene", "Species"])
        mammals = table.loc[table["Class"].eq(CLASS_FILTER)]
        mammal_profiles[source] = mammals
        species_by_gene[source] = mammals.groupby("Gene")["Species"].agg(set).to_dict()

    # Check membership as well as counts to catch species swaps
    intersection_dir = COVERAGE_DIR / "results"
    counts = pd.read_csv(intersection_dir / "species_intersection_counts.csv")
    members = pd.read_csv(intersection_dir / "species_intersection_members.csv")
    genes_12 = sorted(species_by_gene[SPECTRUM_12])
    expected_combinations = {
        " + ".join(genes)
        for size in range(2, min(4, len(genes_12)) + 1)
        for genes in combinations(genes_12, size)
    }
    assert set(counts["genes"]) == expected_combinations
    assert not counts["genes"].duplicated().any()
    assert not members.duplicated(["genes", "species"]).any()
    member_lists = members.groupby("genes")["species"].agg(set).to_dict()
    assert member_lists.keys() <= expected_combinations
    for row in counts.itertuples(index=False):
        genes = tuple(part.strip() for part in row.genes.split("+"))
        expected = set.intersection(
            *(species_by_gene[SPECTRUM_12][gene] for gene in genes)
        )
        assert len(expected) == row.n_common_species, (
            f"{row.genes}: saved {row.n_common_species}, recomputed {len(expected)}"
        )
        assert member_lists.get(row.genes, set()) == expected, (
            f"{row.genes}: saved members differ from the source intersection"
        )
    print(f"Coverage: counts and members match all {len(counts)} source intersections.")

    for stage, (source, genes, cohort_file, components) in COHORTS.items():
        ordered = canonical_order(genes)
        assert ordered == genes, f"{stage} lists genes out of canonical order: {genes}"
        expected = set.intersection(*(species_by_gene[source][gene] for gene in genes))
        saved_species = pd.read_csv(cohort_file)["Species"]
        assert not saved_species.duplicated().any(), f"{stage}: duplicate saved species"
        saved = set(saved_species)
        assert saved == expected, (
            f"{stage}: saved cohort differs from the exact all-gene intersection "
            f"(saved {len(saved)}, expected {len(expected)})"
        )
        mammals = mammal_profiles[source]
        matched = mammals.loc[
            mammals["Species"].isin(saved) & mammals["Gene"].isin(ordered)
        ]
        profile_sizes = matched.groupby(["Species", "Gene"]).size()
        assert len(profile_sizes) == len(saved) * len(ordered), (
            f"{stage}: expected one profile per species and gene"
        )
        assert profile_sizes.eq(components).all(), (
            f"{stage}: every profile must contain {components} components"
        )
        print(
            f"{stage}: {len(saved):>3} species x {len(ordered)} genes "
            f"= exact intersection, {components} components per profile."
        )

    # Only the positional analysis includes figure labels
    for table_path in PROXY_TABLES:
        saved = pd.read_csv(table_path)
        rebuilt = gene_metadata_frame(
            saved["Gene"], plot_label="plot_label" in saved.columns
        )
        pd.testing.assert_frame_equal(
            saved.reset_index(drop=True),
            rebuilt[saved.columns].reset_index(drop=True),
            check_exact=False,
            rtol=1e-12,
        )
    print("Positional and context results: saved DssH metadata matches mtdna.gene_metadata_frame.")
    print("Cohort verification passed.")
