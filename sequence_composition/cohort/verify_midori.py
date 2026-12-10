"""Verify the minimal MIDORI2 data contract and notebook figures."""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

from utils import TARGET_GENES, sha256

from mtdna import count_amino_acids


PSEUDOCOUNT = 0.5


if __name__ == "__main__":
    cohort = Path(__file__).resolve().parent
    analysis = cohort.parent / "between_genes"
    derived = cohort / "data"
    cache = cohort / "cache"

    files = pd.read_csv(derived / "midori_file_manifest.csv", dtype={"sha256": str})
    assert len(files) == 2 * len(TARGET_GENES)
    assert set(files["Gene"]) == set(TARGET_GENES)
    assert set(files["molecule"]) == {"NUC", "AA"}
    assert files[["Gene", "molecule"]].duplicated().sum() == 0
    if cache.is_dir():
        for row in files.itertuples(index=False):
            path = cache / row.filename
            assert path.exists() and path.stat().st_size == int(row.compressed_bytes)
            assert sha256(path) == row.sha256
            with gzip.open(path, "rt", encoding="utf-8") as handle:
                assert handle.readline().startswith(">")

    sequences = pd.read_csv(
        derived / "midori_gene_sequences.csv.gz",
        dtype={"TaxID": str},
    )
    required = {
        "Species", "TaxID", "Gene", "coding_cds_sequence",
        "computed_translation", "sequence_qc_status", "translation_match",
        "same_feature_pair", "transl_table",
    }
    assert required.issubset(sequences.columns)
    assert not sequences.duplicated(["Species", "Gene"]).any()
    assert set(sequences["Gene"]) == set(TARGET_GENES)
    assert sequences.groupby("Species")["Gene"].nunique().eq(len(TARGET_GENES)).all()
    assert sequences.groupby("Species")["TaxID"].nunique().eq(1).all()
    assert sequences["sequence_qc_status"].eq("pass").all()
    assert sequences["translation_match"].eq(True).all()
    assert sequences["same_feature_pair"].eq(True).all()
    assert sequences["transl_table"].eq(2).all()

    count_rows = []
    for row in sequences.itertuples(index=False):
        amino_acids, leu_ttr = count_amino_acids(
            str(row.computed_translation), str(row.coding_cds_sequence)
        )
        count_rows.append((
            row.Species, row.Gene, amino_acids["N"] + amino_acids["K"],
            amino_acids["G"], amino_acids["P"], amino_acids["F"] + leu_ttr,
        ))
    counts = pd.DataFrame(
        count_rows,
        columns=[
            "Species", "Gene", "Asn+Lys", "Gly", "Pro", "Phe+LeuTTR",
        ],
    )
    ratio_components = {
        "(Asn+Lys)/Gly": ("Asn+Lys", "Gly"),
        "Pro/(Phe+LeuTTR)": ("Pro", "Phe+LeuTTR"),
    }
    for ratio_name, (numerator, denominator) in ratio_components.items():
        counts[ratio_name] = (
            (counts[numerator] + PSEUDOCOUNT) / (counts[denominator] + PSEUDOCOUNT)
        )
        wide = counts.pivot(index="Species", columns="Gene", values=ratio_name)
        assert np.isfinite(wide.to_numpy()).all()
        assert np.median(wide["Cytb"] / wide["CO1"]) > 1

    # Require positive counts in every species for the uncorrected ratios
    pseudocount_free = {}
    for ratio_name, (numerator, denominator) in ratio_components.items():
        positive = counts.groupby("Gene")[[numerator, denominator]].min().gt(0).all(axis=1)
        pseudocount_free[ratio_name] = set(positive.index[positive])
    assert pseudocount_free["(Asn+Lys)/Gly"] == set(TARGET_GENES) - {"A8"}
    assert pseudocount_free["Pro/(Phe+LeuTTR)"] == set(TARGET_GENES) - {"ND4L"}
    for ratio_name, (numerator, denominator) in ratio_components.items():
        retained = counts.loc[counts["Gene"].isin(pseudocount_free[ratio_name])].copy()
        retained[ratio_name] = retained[numerator] / retained[denominator]
        wide = retained.pivot(index="Species", columns="Gene", values=ratio_name)
        assert np.isfinite(wide.to_numpy()).all()
        assert (wide.to_numpy() > 0).all()
        assert np.median(wide["Cytb"] / wide["CO1"]) > 1

    notebook_path = analysis / "AminoAcidShift.ipynb"
    notebook = json.loads(notebook_path.read_text(encoding="utf-8"))
    assert notebook["nbformat"] == 4
    for index, cell in enumerate(notebook["cells"]):
        if cell["cell_type"] == "code":
            compile("".join(cell["source"]), f"notebook-cell-{index}", "exec")

    for stem in ("amino_acid_ratios_by_gene", "paired_ratio_fold_changes"):
        png = analysis / "figures" / f"{stem}.png"
        pdf = analysis / "figures" / f"{stem}.pdf"
        assert png.exists() and png.stat().st_size > 50_000
        assert pdf.exists() and pdf.stat().st_size > 10_000
        with Image.open(png) as image:
            assert image.width >= 2_000 and image.height >= 1_000
        assert pdf.read_bytes()[:4] == b"%PDF"

    print(
        "MIDORI2 verification passed: "
        f"{sequences['Species'].nunique():,} paired species, "
        f"{len(TARGET_GENES)} Major Arc genes, two minimal data outputs, "
        "and two publication-style figures."
    )
