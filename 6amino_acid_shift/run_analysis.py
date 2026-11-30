"""Extract and QC the mammalian MIDORI2 data used by stage 6."""

from __future__ import annotations

import argparse
from pathlib import Path

from midori_analysis import run_midori_analysis


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--class-filter",
        default="Mammalia",
        choices=("Mammalia",),
        help="MIDORI taxonomic class (currently Mammalia only)",
    )
    args = parser.parse_args()

    result = run_midori_analysis(
        Path(__file__).resolve().parent,
        class_filter=args.class_filter,
    )
    summary = result["summary"]
    print()
    print(f"Taxonomic scope: {result['taxonomic_scope']}")
    print(
        "MIDORI2 taxa represented by at least one target gene: "
        f"{summary['n_taxa_any_target_gene']}"
    )
    print(
        "Taxa with nucleotide records for all target genes: "
        f"{summary['n_taxa_all_target_nucleotide_genes']}"
    )
    print(
        "Taxa in the final paired QC cohort: "
        f"{summary['n_taxa_final_paired_qc']}"
    )
    print(f"Retrieval backend: {result['retrieval_backend']}")
