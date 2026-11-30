"""Verify the matched-cohort and gene-order contract of stages 2-5.

Stages 2-5 must compare genes only on species that have a complete, valid
profile for *every* selected gene, and every stage must place genes in the one
canonical mitochondrial order defined in ``mtdna.py``.  This script re-derives
both properties from the source tables and compares them with the tables saved
in each stage, so a silent change in cohort composition cannot pass unnoticed.

Run it from the repository root::

    python verify_cohorts.py

Stage 6 has its own contract check in ``6amino_acid_shift/verify_midori.py``.
"""

from __future__ import annotations

from itertools import combinations
from pathlib import Path

import pandas as pd

from mtdna import CANONICAL_ORDER, canonical_order, gene_metadata_frame

ROOT = Path(__file__).resolve().parent
CLASS_FILTER = "Mammalia"
SPECTRUM_12 = Path("1init_data/data/MutSpecVertebrates12.csv.gz")
SPECTRUM_192 = Path("1init_data/data/MutSpecVertebrates192.csv.gz")

# stage directory -> (source table, genes, saved cohort file, components per profile)
COHORTS = {
    "3compare_t_genes": (
        SPECTRUM_12,
        ("CO1", "Cytb"),
        Path("3compare_t_genes/data/common_species_CO1_vs_Cytb.csv"),
        12,
    ),
    "4tsss_gradient": (
        SPECTRUM_12,
        ("CO1", "CO3", "Cytb"),
        Path("4tsss_gradient/data/matched_species_CO1_CO3_Cytb.csv"),
        12,
    ),
    "5context192": (
        SPECTRUM_192,
        ("CO1", "CO3", "Cytb"),
        Path("5context192/data/matched_species_CO1_CO3_Cytb.csv"),
        192,
    ),
}

PROXY_TABLES = (
    Path("4tsss_gradient/data/gene_tsss_proxy.csv"),
    Path("5context192/data/gene_tsss_proxy.csv"),
)


if __name__ == "__main__":
    # Check the gene order before using it to validate saved tables.
    assert canonical_order(reversed(CANONICAL_ORDER)) == CANONICAL_ORDER
    for genes in (("Cytb", "CO1"), ("Cytb", "CO3", "CO1"), ("ND2", "CO1")):
        assert canonical_order(genes) == canonical_order(sorted(genes)), genes
    print("Gene order: canonical rCRS order is stable for any input order.")

    mammal_profiles = {}
    species_by_gene = {}
    for source in (SPECTRUM_12, SPECTRUM_192):
        table = pd.read_csv(ROOT / source, usecols=["Class", "Gene", "Species"])
        mammals = table.loc[table["Class"].eq(CLASS_FILTER)]
        mammal_profiles[source] = mammals
        species_by_gene[source] = mammals.groupby("Gene")["Species"].agg(set).to_dict()

    # Stage 2 saves both the size and the members of each inclusive intersection.
    intersection_dir = ROOT / "2species_intersection/data"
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
    print(f"Stage 2: counts and members match all {len(counts)} source intersections.")

    # Stages 3-5 save their cohort and use one spectrum per species and gene.
    for stage, (source, genes, cohort_file, components) in COHORTS.items():
        ordered = canonical_order(genes)
        assert ordered == genes, f"{stage} lists genes out of canonical order: {genes}"
        expected = set.intersection(*(species_by_gene[source][gene] for gene in genes))
        saved_species = pd.read_csv(ROOT / cohort_file)["Species"]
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
            f"Stage {stage[0]}: {len(saved):>3} species x {len(ordered)} genes "
            f"= exact intersection, {components} components per profile."
        )

    # The positional tables also include the published labels for stage 4.
    for table_path in PROXY_TABLES:
        saved = pd.read_csv(ROOT / table_path)
        rebuilt = gene_metadata_frame(
            saved["Gene"], plot_label="plot_label" in saved.columns
        )
        assert list(saved["Gene"]) == list(rebuilt["Gene"]), table_path
        pd.testing.assert_frame_equal(
            saved.reset_index(drop=True),
            rebuilt[saved.columns].reset_index(drop=True),
            check_exact=False,
            rtol=1e-12,
        )
    print("Stages 4-5: saved DssH metadata matches mtdna.gene_metadata_frame.")
    print("Cohort verification passed.")
