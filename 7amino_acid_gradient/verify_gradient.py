"""Verify the stage-7 position contract, single-model fits, aggregation, and outputs.

Plain checks in the style of the other verifiers: no test framework and no
network access.  Synthetic data only exercise the code.  The real stage-6 table
is checked for its contracts, never for the direction of any slope.  The
notebook's own QC, model-table, and aggregation functions are executed here on
a real subset and on synthetic slopes, so the checks cover the code that
produced the saved results.
"""

from __future__ import annotations

from collections import Counter
from importlib.metadata import version
import json
from pathlib import Path
import re
import sys

import numpy as np
import pandas as pd
from PIL import Image
from scipy.special import expit

STAGE = Path(__file__).resolve().parent
ROOT = STAGE.parent
for directory in (ROOT, STAGE):
    if str(directory) not in sys.path:
        sys.path.insert(0, str(directory))

import amino_acid_gradient as gradient  # noqa: E402  (also puts stage 6 on sys.path)
from mtdna import MAJOR_ARC_HEAVY_STRAND, canonical_order  # noqa: E402

SEQUENCE_TABLE = ROOT / "6amino_acid_shift" / "data" / "derived_midori" / "midori_gene_sequences.csv.gz"
NOTEBOOK = STAGE / "AminoAcidGradient.ipynb"
REQUIREMENTS = ROOT / "requirements.txt"
GENES = list(canonical_order(MAJOR_ARC_HEAVY_STRAND))
CATEGORIES = list(gradient.AMINO_ACID_CATEGORIES)
SINGLE_RESIDUE = {"Asn": "N", "Lys": "K", "Gly": "G", "Pro": "P", "Phe": "F"}
ALLOWED_TERMINALS = {"complete_stop", "incomplete_stop_T", "incomplete_stop_TA", "none"}
FIGURE_STEMS = (
    "taxon_slope_distributions",
    "slope_summary",
    "gene_slope_heatmap",
    "example_taxon_profiles",
    "example_logistic_fits",
)
RESULT_TABLES = (
    "sequence_qc",
    "model_results",
    "fit_diagnostics",
    "species_summary",
    "gene_summary",
    "amino_acid_summary",
    "complete_panel_sensitivity",
)
SUBSET_TAXA = 12


# ------------------------------------------------------------ positions
def check_codon_categories() -> None:
    """Leu(TTA/TTG) needs both the residue L and a TTA/TTG codon."""

    codons = ["ATG", "TTA", "TTG", "CTT", "CTC", "CTA", "CTG", "AAT", "AAA", "GGA", "CCC", "TTT"]
    protein = "MLLLLLLNKGPF"
    positions = gradient.sequence_positions("".join(codons) + "TAA", protein)
    assert positions.usable, positions.problems
    leucine = gradient.category_indicator(positions, "Leu(TTA/TTG)")
    assert leucine.tolist() == [0, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0]
    for category, residue in SINGLE_RESIDUE.items():
        expected = [int(letter == residue) for letter in protein]
        assert gradient.category_indicator(positions, category).tolist() == expected, category


def check_terminal_material() -> None:
    """Stops are never positions; T/TA are allowed; anything else is a frame error."""

    body = "ATGAAAGGG"  # M K G
    for terminal, expected in [
        ("TAA", "complete_stop"),
        ("AGG", "complete_stop"),
        ("T", "incomplete_stop_T"),
        ("TA", "incomplete_stop_TA"),
        ("", "none"),
    ]:
        positions = gradient.sequence_positions(body + terminal, "MKG")
        assert positions.usable and positions.terminal_class == expected, terminal
        assert positions.protein_length == len(positions.codons) == 3
        assert not set(positions.codons) & gradient.STOP_CODONS
    for terminal in ("TT", "G", "GA", "AAA", "TAAT", "TAN"):
        positions = gradient.sequence_positions(body + terminal, "MKG")
        assert "frame_error_or_unrecognised_terminal_material" in positions.problems, terminal
    internal = gradient.sequence_positions("ATGTAAGGGTAA", "M*G")
    assert "stop_inside_protein" in internal.problems
    wrong = gradient.sequence_positions(body + "TAA", "MKA")
    assert "codons_do_not_reproduce_protein" in wrong.problems
    assert "paired_protein_mismatch" in gradient.sequence_positions(
        body + "TAA", "MKG", paired_protein="MKS*"
    ).problems
    assert gradient.sequence_positions(body + "TAA", "MKG", paired_protein="MKG*").usable
    assert gradient.sequence_positions("ATTAAAGGGTAA", "MKG", apply_start_rule=True).usable
    assert not gradient.sequence_positions("ATTAAAGGGTAA", "MKG", apply_start_rule=False).usable


def check_masking() -> None:
    """A masked residue keeps its place and x; the mask is shared by all categories."""

    positions = gradient.sequence_positions("ATGAAANNNGGGCCCTAA", "MKXGP")
    assert positions.usable, positions.problems
    assert positions.valid.tolist() == [True, True, False, True, True]
    assert positions.exclusion_reason.tolist() == ["", "", "ambiguous_codon", "", ""]
    assert np.allclose(positions.x, [0, 0.25, 0.5, 0.75, 1])
    assert np.allclose(positions.x[positions.valid], [0, 0.25, 0.75, 1])
    for category in CATEGORIES:
        assert gradient.category_indicator(positions, category)[2] == 0


# --------------------------------------------------------------- models
def check_intercept_and_curve() -> None:
    """An explicit intercept, and two coefficients that redraw the MLE curve."""

    rng = np.random.default_rng(7)
    x = np.linspace(0, 1, 4_000)
    y = (rng.random(x.size) < 0.05).astype(float)
    fit = gradient.fit_position_model(x, y)
    assert fit["fit_status"] == "estimable" and fit["eligible_for_aggregation"]
    # A flat profile far from p = 0.5 needs the intercept, not the slope.
    assert abs(fit["intercept"] - np.log(y.mean() / (1 - y.mean()))) < 0.3
    assert abs(fit["beta"]) < 4 * fit["standard_error"]
    # expit(intercept + beta * x) satisfies both score equations of the MLE.
    curve = expit(fit["intercept"] + fit["beta"] * x)
    assert abs(np.sum(y - curve)) < 1e-3
    assert abs(np.sum(x * (y - curve))) < 1e-3


def check_synthetic_slopes() -> None:
    """Known positive and negative slopes are recovered with the right sign."""

    rng = np.random.default_rng(11)
    x = np.linspace(0, 1, 20_000)
    for true_beta in (1.5, -1.5):
        y = (rng.random(x.size) < expit(-2.0 + true_beta * x)).astype(float)
        fit = gradient.fit_position_model(x, y)
        assert fit["eligible_for_aggregation"]
        assert np.sign(fit["beta"]) == np.sign(true_beta)
        assert abs(fit["beta"] - true_beta) < 4 * fit["standard_error"]
        assert abs(fit["intercept"] + 2.0) < 4 * 0.1


def check_reversal(x: np.ndarray, y: np.ndarray, label: str) -> None:
    """x -> 1 - x flips the slope and moves the intercept to the other end."""

    forward = gradient.fit_position_model(x, y)
    reverse = gradient.fit_position_model(1 - x, y)
    assert forward["eligible_for_aggregation"] and reverse["eligible_for_aggregation"], label
    assert np.isclose(reverse["beta"], -forward["beta"], rtol=1e-5, atol=1e-6), label
    assert np.isclose(reverse["intercept"], forward["intercept"] + forward["beta"], rtol=1e-5, atol=1e-6)
    assert np.isclose(reverse["standard_error"], forward["standard_error"], rtol=1e-4), label
    assert reverse["fit_status"] == forward["fit_status"]


def check_diagnostic_statuses() -> None:
    """No events or separation give a status and NaN, never an eligible zero."""

    x = np.linspace(0, 1, 60)
    for reason, y in (("no_target_events", np.zeros(60)), ("no_non_target_positions", np.ones(60))):
        fit = gradient.fit_position_model(x, y)
        assert fit["fit_status"] == "not_estimable" and fit["fit_reason"] == reason
        assert fit["fit_method"] == gradient.NOT_FITTED
        assert np.isnan(fit["beta"]) and np.isnan(fit["intercept"])
        assert not fit["eligible_for_aggregation"]
    tail = (x > 0.9).astype(float)
    for coordinate, side in ((x, "C-terminal"), (1 - x, "N-terminal")):
        fit = gradient.fit_position_model(coordinate, tail)
        assert fit["fit_reason"] == "complete_separation", fit["fit_reason"]
        assert fit["separation"] == f"complete:{side}"
        assert np.isnan(fit["beta"]) and not fit["eligible_for_aggregation"]
    tied = gradient.fit_position_model(
        np.array([0, 0.25, 0.5, 0.5, 0.75, 1.0]), np.array([0, 0, 0, 1, 1, 1])
    )
    assert tied["fit_reason"] == "quasi_complete_separation" and np.isnan(tied["beta"])
    flat = gradient.fit_position_model(np.full(5, 0.5), np.array([0, 1, 0, 1, 0]))
    assert flat["fit_reason"] == "fewer_than_2_distinct_positions"
    rare = np.zeros(60)
    rare[[10, 30, 45]] = 1
    fit = gradient.fit_position_model(x, rare, min_events=5)
    assert fit["fit_status"] == "rare_events" and not fit["eligible_for_aggregation"]
    assert np.isfinite(fit["beta"]) and fit["fit_reason"] == "fewer_than_5_target_events"
    mirrored = gradient.fit_position_model(1 - x, rare, min_events=5)
    assert mirrored["fit_status"] == "rare_events"


# ------------------------------------------------------------ real input
def check_real_input() -> tuple[pd.DataFrame, dict[str, int]]:
    """Contracts of the stage-6 table and of every record's codon mapping."""

    if not SEQUENCE_TABLE.is_file():
        raise FileNotFoundError(f"Missing stage-6 input: {SEQUENCE_TABLE}")
    sequences = pd.read_csv(SEQUENCE_TABLE, dtype={"TaxID": str})
    required = {
        "Species", "TaxID", "Gene", "coding_cds_sequence", "computed_translation",
        "sequence_qc_status", "translation_match", "same_feature_pair", "transl_table",
    }
    assert required <= set(sequences.columns), required - set(sequences.columns)
    assert not sequences.duplicated(["TaxID", "Gene"]).any()
    assert sequences.groupby("TaxID")["Species"].nunique().eq(1).all()
    assert sequences.groupby("Species")["TaxID"].nunique().eq(1).all()
    assert set(sequences["Gene"]) == set(GENES)
    assert sequences.groupby("TaxID")["Gene"].nunique().eq(len(GENES)).all()
    assert sequences["sequence_qc_status"].eq("pass").all()
    assert sequences["translation_match"].eq(True).all()
    assert sequences["same_feature_pair"].eq(True).all()
    assert sequences["transl_table"].eq(2).all()

    terminals: Counter[str] = Counter()
    for record in sequences.itertuples(index=False):
        positions = gradient.sequence_positions(
            record.coding_cds_sequence,
            record.computed_translation,
            apply_start_rule=bool(record.apply_start_rule),
            paired_protein=record.protein_sequence,
        )
        key = (record.TaxID, record.Gene)
        assert positions.usable, (key, positions.problems)
        length = positions.protein_length
        protein = record.computed_translation
        coding = record.coding_cds_sequence
        assert length == record.protein_length == len(protein), key
        assert len(coding) == 3 * length + len(positions.terminal_material), key
        assert not set(positions.codons) & gradient.STOP_CODONS, key
        assert int((~positions.valid).sum()) == protein.count("X"), key
        assert np.allclose(positions.x[positions.valid], np.flatnonzero(positions.valid) / (length - 1))
        complete_codons = [coding[start:start + 3] for start in range(0, len(coding) - 2, 3)]
        stage6_leucine = sum(codon in {"TTA", "TTG"} for codon in complete_codons)
        assert gradient.category_indicator(positions, "Leu(TTA/TTG)").sum() == stage6_leucine, key
        for category, residue in SINGLE_RESIDUE.items():
            assert gradient.category_indicator(positions, category).sum() == protein.count(residue), key
        terminals[positions.terminal_class] += 1
    assert set(terminals) <= ALLOWED_TERMINALS, terminals

    atp8 = sequences.loc[sequences["Gene"].eq("A8"), "computed_translation"]
    facts = {
        "n_taxa": sequences["TaxID"].nunique(),
        "n_records": len(sequences),
        "n_planned": sequences["TaxID"].nunique() * len(GENES) * len(CATEGORIES),
        "atp8_without_gly": int((~atp8.str.contains("G")).sum()),
    }
    human = sequences.loc[sequences["TaxID"].eq("9606") & sequences["Gene"].eq("CO1")]
    if len(human):
        record = human.iloc[0]
        positions = gradient.sequence_positions(
            record["coding_cds_sequence"], record["computed_translation"],
            apply_start_rule=bool(record["apply_start_rule"]),
        )
        events = gradient.category_indicator(positions, "Gly")[positions.valid]
        check_reversal(positions.x[positions.valid], events, "Homo sapiens COX1 Gly")
    return sequences, facts


# --------------------------------------------------------- notebook code
def notebook_cell(notebook: dict, marker: str) -> str:
    sources = [
        "".join(cell["source"])
        for cell in notebook["cells"]
        if cell["cell_type"] == "code" and marker in "".join(cell["source"])
    ]
    assert len(sources) == 1, f"expected one notebook cell with {marker!r}"
    return sources[0]


def notebook_functions(notebook: dict) -> dict[str, object]:
    """Execute the notebook cells that only define functions."""

    namespace: dict[str, object] = {"np": np, "pd": pd, "Counter": Counter}
    namespace.update({name: getattr(gradient, name) for name in gradient.__all__})
    for marker in ("def build_sequence_qc(", "def fit_all_models(", "def describe_coefficients("):
        exec(compile(notebook_cell(notebook, marker), f"notebook:{marker}", "exec"), namespace)
    return namespace


def check_model_table(functions: dict[str, object], sequences: pd.DataFrame) -> None:
    """One row per planned model on a real subset; excluded records keep their rows."""

    taxa = sorted(sequences["TaxID"].unique(), key=int)[:SUBSET_TAXA]
    subset = sequences.loc[sequences["TaxID"].isin(taxa)].copy()
    subset = subset.assign(
        _taxid=subset["TaxID"].astype(int), _gene=subset["Gene"].map(GENES.index)
    ).sort_values(["_taxid", "_gene"], kind="stable").drop(columns=["_taxid", "_gene"])

    def run(table: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
        sequence_qc, positions = functions["build_sequence_qc"](table)
        reasons = dict(zip(zip(sequence_qc["TaxID"], sequence_qc["Gene"]), sequence_qc["record_reason"]))
        return functions["fit_all_models"](table, positions, reasons, CATEGORIES, 5), positions

    results, positions = run(subset)
    planned = functions["check_model_table"](results, taxa, GENES, CATEGORIES)
    assert planned == len(results) == SUBSET_TAXA * len(GENES) * len(CATEGORIES)
    assert set(results["fit_status"]) <= set(gradient.FIT_STATUSES)

    row = results.loc[results["eligible_for_aggregation"]].iloc[0]
    record_positions = positions[(row["TaxID"], row["Gene"])]
    direct = gradient.fit_position_model(
        record_positions.x[record_positions.valid],
        gradient.category_indicator(record_positions, row["amino_acid"])[record_positions.valid],
        min_events=5,
    )
    assert np.isclose(direct["beta"], row["beta"]) and np.isclose(direct["intercept"], row["intercept"])

    broken = subset.copy()
    broken.loc[broken.index[0], "translation_match"] = False
    broken_results, _ = run(broken)
    first = broken_results.loc[
        broken_results["TaxID"].eq(broken.iloc[0]["TaxID"]) & broken_results["Gene"].eq(broken.iloc[0]["Gene"])
    ]
    assert len(first) == len(CATEGORIES) and first["fit_status"].eq("not_estimable").all()
    assert first["beta"].isna().all() and first["fit_reason"].str.startswith("record_excluded:").all()
    assert len(broken_results) == len(results)


def synthetic_models() -> pd.DataFrame:
    """Four taxa with known coverage: 2 genes, all 10, none, and one zero slope."""

    eligible = {
        "1": {"CO2": 3.0, "CO1": 1.0},
        "2": {gene: -1.0 for gene in GENES},
        "3": {},
        "4": {"CO1": 0.0},
    }
    rows = []
    for taxid, slopes in eligible.items():
        for gene in reversed(GENES):  # deliberately not in canonical order
            for amino_acid in ("Asn", "Lys"):
                beta = slopes.get(gene) if amino_acid == "Asn" else None
                rows.append({
                    "TaxID": taxid,
                    "Species": f"taxon_{taxid}",
                    "Gene": gene,
                    "amino_acid": amino_acid,
                    "beta": np.nan if beta is None else beta,
                    "fit_status": "not_estimable" if beta is None else "estimable",
                    "eligible_for_aggregation": beta is not None,
                })
    return pd.DataFrame(rows)


def check_aggregation(functions: dict[str, object]) -> None:
    """Denominators, equal taxon weights, and explicit gene coverage."""

    models = synthetic_models()
    taxa = functions["summarise_taxa"](models, GENES).set_index(["TaxID", "amino_acid"])
    one = taxa.loc[("1", "Asn")]
    assert one["n_genes_planned"] == 10 and one["n_genes_estimable"] == 2
    assert one["genes_used"] == "CO1;CO2" and one["taxon_mean_beta"] == 2.0 and one["taxon_median_beta"] == 2.0
    assert taxa.loc[("2", "Asn"), "complete_panel"] and not taxa.loc[("1", "Asn"), "complete_panel"]
    empty = taxa.loc[("3", "Asn")]
    assert empty["n_genes_estimable"] == 0 and empty["genes_used"] == "" and np.isnan(empty["taxon_mean_beta"])

    between = functions["summarise_between_taxa"](taxa.reset_index(), ["Asn", "Lys"]).set_index(["amino_acid", "level"])
    means = between.loc[("Asn", "taxon means")]
    assert means["n_planned"] == 4 and means["n_eligible"] == 3
    assert np.isclose(means["share_not_eligible"], 1 / 4)
    # Equal taxon weights: mean of 2, -1, and 0, not of the 13 gene slopes.
    assert np.isclose(means["mean"], 1 / 3) and means["median"] == 0.0
    assert np.isclose(means["share_positive"], 1 / 3) and np.isclose(means["share_zero"], 1 / 3)
    lys = between.loc[("Lys", "taxon means")]
    assert lys["n_eligible"] == 0 and lys["share_not_eligible"] == 1 and np.isnan(lys["mean"])

    individual = functions["summarise_individual"](models, ["Asn", "Lys"]).set_index("amino_acid")
    asn = individual.loc["Asn"]
    assert asn["n_planned"] == 40 and asn["n_eligible"] == 13
    assert np.isclose(asn["share_not_eligible"], 27 / 40)
    assert np.isclose(asn["share_positive"], 2 / 13) and np.isclose(asn["share_negative"], 10 / 13)
    assert np.isclose(asn["share_zero"], 1 / 13) and np.isclose(asn["mean"], -6 / 13)

    genes = functions["summarise_genes"](models, GENES, ["Asn", "Lys"]).set_index(["Gene", "amino_acid"])
    co1 = genes.loc[("CO1", "Asn")]
    assert co1["n_planned"] == 4 and co1["n_eligible"] == 3 and np.isclose(co1["share_positive"], 1 / 3)
    nd5 = genes.loc[("ND5", "Asn")]
    assert nd5["n_eligible"] == 1 and np.isnan(nd5["sd"]) and nd5["median"] == -1.0
    assert genes.loc[("CO1", "Lys"), "n_eligible"] == 0 and np.isnan(genes.loc[("CO1", "Lys"), "median"])

    panels = functions["summarise_complete_panels"](models, taxa.reset_index(), GENES, ["Asn", "Lys"], 0.5)
    asn_panel = panels.loc[panels["amino_acid"].eq("Asn")]
    assert asn_panel["n_taxa_complete_panel"].eq(1).all() and asn_panel["panel_note"].eq("small").all()
    assert asn_panel.loc[asn_panel["level"].eq("gene"), "n_eligible"].eq(1).all()
    assert panels.loc[panels["amino_acid"].eq("Lys"), "panel_note"].eq("empty").all()

    try:
        functions["describe_coefficients"]([1.0, np.nan], 2)
    except ValueError:
        pass
    else:
        raise AssertionError("describe_coefficients must reject non-eligible (NaN) slopes")


# ------------------------------------------------- saved notebook and figures
def output_text(cell: dict) -> str:
    parts = []
    for output in cell.get("outputs", []):
        if output["output_type"] == "stream":
            parts.append("".join(output["text"]))
        else:
            parts.append("".join(output.get("data", {}).get("text/plain", "")))
    return "\n".join(parts)


def check_notebook(notebook: dict, facts: dict[str, int]) -> None:
    """Executed top to bottom in one fresh kernel, without errors, on the current input."""

    assert notebook["nbformat"] == 4
    code_cells = [cell for cell in notebook["cells"] if cell["cell_type"] == "code"]
    counts = [cell.get("execution_count") for cell in code_cells]
    assert counts == list(range(1, len(code_cells) + 1)), "run every cell once, top to bottom"
    for index, cell in enumerate(code_cells):
        compile("".join(cell["source"]), f"notebook-cell-{index}", "exec")
        for output in cell.get("outputs", []):
            assert output["output_type"] != "error", f"error output in code cell {index}"
            assert output.get("name") != "stderr", f"stderr output in code cell {index}"
    text = "\n".join(output_text(cell) for cell in code_cells)
    genes, categories = len(GENES), len(CATEGORIES)
    expected = [
        f"Input: {facts['n_taxa']:,} taxa × {genes} genes = {facts['n_records']:,} records",
        f"Model table contract: {facts['n_planned']:,} planned models = {facts['n_taxa']:,} taxa × "
        f"{genes} genes × {categories} categories; one row per model, unique keys.",
        f"ATP8 Gly: {facts['atp8_without_gly']:,} of {facts['n_taxa']:,} records contain no glycine",
        "EXPORT_TABLES = False",
    ]
    for line in expected:
        assert line in text, f"missing from the saved notebook output: {line}"
    for name in RESULT_TABLES:
        assert re.search(rf"^\s+{name}\s+[\d,]+ rows", text, re.M), f"result table {name} not reported"

    pinned = re.search(r"^statsmodels==(\S+)$", REQUIREMENTS.read_text(encoding="utf-8"), re.M)
    assert pinned, "statsmodels is not pinned in requirements.txt"
    assert re.search(rf"^\s+statsmodels\s+{re.escape(pinned.group(1))}$", text, re.M), (
        "the saved notebook was not run with the pinned statsmodels"
    )
    code = "\n".join("".join(cell["source"]) for cell in code_cells)
    assert "PSEUDOCOUNT" not in code, "the stage-6 continuity correction does not belong here"


def check_figures(notebook: dict) -> None:
    markdown = "\n".join("".join(cell["source"]) for cell in notebook["cells"] if cell["cell_type"] == "markdown")
    for stem in FIGURE_STEMS:
        png = STAGE / "figures" / f"{stem}.png"
        pdf = STAGE / "figures" / f"{stem}.pdf"
        assert png.is_file() and pdf.is_file(), stem
        with Image.open(png) as image:
            image.verify()
        with Image.open(png) as image:
            assert image.width >= 2_000 and image.height >= 1_000, stem
            dpi = image.info.get("dpi", (0, 0))
            assert abs(dpi[0] - 400) < 1, (stem, dpi)
        assert pdf.read_bytes()[:5] == b"%PDF-" and pdf.stat().st_size > 10_000, stem
        assert f"figures/{stem}.png" in markdown, f"{stem} is not shown in the notebook"


def main() -> None:
    check_codon_categories()
    check_terminal_material()
    check_masking()
    check_intercept_and_curve()
    check_synthetic_slopes()
    rng = np.random.default_rng(3)
    x = np.linspace(0, 1, 500)
    check_reversal(x, (rng.random(x.size) < expit(-2 + x)).astype(float), "synthetic profile")
    check_diagnostic_statuses()
    sequences, facts = check_real_input()

    notebook = json.loads(NOTEBOOK.read_text(encoding="utf-8"))
    functions = notebook_functions(notebook)
    check_model_table(functions, sequences)
    check_aggregation(functions)
    check_notebook(notebook, facts)
    check_figures(notebook)

    print(
        "Stage-7 verification passed: "
        f"{facts['n_records']:,} records of {facts['n_taxa']:,} taxa map residue by residue to codons; "
        f"{facts['n_planned']:,} planned models in the executed notebook; synthetic slope, "
        "separation, and aggregation contracts hold; five figures as PNG and PDF "
        f"(statsmodels {version('statsmodels')})."
    )


if __name__ == "__main__":
    main()
