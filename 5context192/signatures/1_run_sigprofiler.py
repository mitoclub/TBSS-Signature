"""Run COSMIC v3.3 assignment with SigProfilerAssignment for all gene spectra.

Usage:
    python 1_run_sigprofiler.py
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd

from signature_analysis import (
    BASE_ORDER,
    BRANCHES,
    GENES,
    GENE_LABELS,
    HIGH_TRANSITIONS,
    HUMAN_SCALE_COEFFICIENT,
    LOW_TRANSITIONS,
    SBS96_ORDER,
    SPECTRUM_TYPES,
    TRANSVERSIONS,
    collapse_selected_components,
    parse_context_mutation,
    parse_sample_name,
)

HERE = Path(__file__).resolve().parent
INPUT_DIR = HERE / "input"
WORK_DIR = HERE / "work" / "sigprofiler"
RESULTS_DIR = HERE / "results"

EXCLUDED_SIGNATURE_SUBGROUPS = [
    "Artifact_signatures",
    "Immunosuppressants_signatures",
    "Treatment_signatures",
    "Lymphoid_signatures",
    "Colibactin_signatures",
    "AA_signatures",
]


if __name__ == "__main__":
    genes = GENES
    class_filter = "Mammalia"
    make_plots = True
    cpu = -1

    print("Preparing SBS96 input matrices...")
    matched_path = HERE.parent / "data" / "matched_192_spectra_CO1_CO3_Cytb.csv.gz"
    data = pd.read_csv(matched_path)
    required = {"Gene", "Class", "Species", "Mut", "MutSpec", "ContextOrientation"}
    missing = required.difference(data.columns)
    if missing:
        raise ValueError(f"Matched SBS192 table is missing columns: {sorted(missing)}")
    data = data.loc[data["Gene"].isin(genes)].copy()
    if data.empty:
        raise ValueError("Matched SBS192 table contains no requested genes")
    if set(data["Gene"]) != set(genes):
        absent = sorted(set(genes).difference(data["Gene"]))
        raise ValueError(f"Matched SBS192 table is missing genes: {absent}")
    if set(data["Class"]) != {class_filter}:
        raise ValueError(
            f"Expected only {class_filter}; observed {sorted(set(data['Class']))}"
        )
    if set(data["ContextOrientation"].astype(str).str.lower()) != {"heavy"}:
        raise ValueError("Signature input must already be heavy-strand oriented")

    values = pd.to_numeric(data["MutSpec"], errors="coerce")
    if values.isna().any() or not np.isfinite(values).all() or values.lt(0).any():
        raise ValueError("MutSpec must be finite and non-negative")
    data["MutSpec"] = values
    duplicated = data.duplicated(["Species", "Gene", "Mut"])
    if duplicated.any():
        raise ValueError("Duplicate Species/Gene/Mut rows in matched SBS192 table")

    profile_sizes = data.groupby(["Species", "Gene"], sort=False).size()
    if not profile_sizes.eq(192).all():
        raise ValueError("Every matched Species/Gene profile must contain 192 rows")
    profile_sums = data.groupby(["Species", "Gene"], sort=False)["MutSpec"].sum()
    if not np.allclose(profile_sums.to_numpy(), 1.0, atol=1e-8, rtol=0):
        raise ValueError("Every matched Species/Gene MutSpec profile must sum to one")
    per_species = data.groupby("Species", sort=False)["Gene"].nunique()
    if not per_species.eq(len(genes)).all():
        raise ValueError("The signature cohort must contain every requested gene per species")

    # Average complete spectra with the same weight for every species.
    mean_long = (
        data.groupby(["Gene", "Mut"], sort=False, observed=True)["MutSpec"]
        .mean()
        .rename("Weight")
        .reset_index()
    )
    sizes = mean_long.groupby("Gene", sort=False).size().reindex(genes)
    if sizes.isna().any() or not sizes.eq(192).all():
        raise ValueError("Each mean gene spectrum must contain 192 contexts")
    sums = mean_long.groupby("Gene", sort=False)["Weight"].sum().reindex(genes)
    if not np.allclose(sums.to_numpy(), 1.0, atol=1e-8, rtol=0):
        raise ValueError("Mean gene SBS192 profiles must sum to one")

    # Assign complementary contexts to the same SBS96 class, then build each branch.
    low = collapse_selected_components(mean_long, LOW_TRANSITIONS, genes=genes)
    high = collapse_selected_components(mean_long, HIGH_TRANSITIONS, genes=genes)
    transversions = (
        collapse_selected_components(mean_long, TRANSVERSIONS, genes=genes) / 2.0
    )
    difference = (high - low).clip(lower=0.0)
    variants = {
        "low_Ts": (low, low + transversions),
        "high_Ts": (high, high + transversions),
        "high_minus_low_Ts": (difference, difference + transversions),
    }
    for branch, pair in variants.items():
        for spectrum in pair:
            if spectrum.shape != (len(genes), 96):
                raise AssertionError(f"Unexpected {branch} matrix shape: {spectrum.shape}")
            if not np.isfinite(spectrum.to_numpy()).all() or spectrum.lt(0).any().any():
                raise ValueError(f"Invalid values in {branch}")

    # Renormalize against uppercase GRCh37 trinucleotide counts.
    triplet_counts_path = HERE / "reference" / "triplet_counts_GRCh37_upper.json"
    counts = json.loads(triplet_counts_path.read_text(encoding="utf-8"))
    expected = {f"{a}{b}{c}" for a in BASE_ORDER for b in BASE_ORDER for c in BASE_ORDER}
    if set(counts) != expected:
        missing = sorted(expected.difference(counts))
        extra = sorted(set(counts).difference(expected))
        raise ValueError(f"GRCh37 triplet counts mismatch; missing={missing}, extra={extra}")
    triplet_counts = {key: int(value) for key, value in counts.items()}
    if any(value <= 0 for value in triplet_counts.values()):
        raise ValueError("All GRCh37 triplet counts must be positive integers")
    multipliers = np.array(
        [
            triplet_counts[parse_context_mutation(label).reference_trinucleotide]
            for label in SBS96_ORDER
        ],
        dtype=float,
    )
    n_matched_species = int(data["Species"].nunique())
    INPUT_DIR.mkdir(parents=True, exist_ok=True)

    manifest_rows: list[dict[str, object]] = []
    for branch in BRANCHES:
        ts_only, ts_and_tv = variants[branch]
        sample_rows = []
        sample_names = []
        for spectrum_type, spectrum in zip(SPECTRUM_TYPES, (ts_only, ts_and_tv)):
            if tuple(spectrum.columns) != SBS96_ORDER:
                raise ValueError("SBS96 columns are missing or not in canonical order")
            scaled_values = np.rint(
                spectrum.to_numpy(dtype=float)
                * multipliers[None, :]
                * HUMAN_SCALE_COEFFICIENT
            ).astype(np.int64)
            if (scaled_values < 0).any() or scaled_values.sum(axis=1).min() <= 0:
                raise ValueError(
                    "Rescaled spectra must have non-negative counts and positive totals"
                )
            scaled = pd.DataFrame(scaled_values, index=spectrum.index, columns=SBS96_ORDER)
            for gene in genes:
                sample_name = f"{gene}__{spectrum_type}"
                sample_names.append(sample_name)
                sample_rows.append(scaled.loc[gene].to_numpy())
                manifest_rows.append(
                    {
                        "Branch": branch,
                        "Sample": sample_name,
                        "Gene": gene,
                        "GeneLabel": GENE_LABELS.get(gene, gene),
                        "SpectrumType": spectrum_type,
                        "IncludesTransversions": spectrum_type == "Ts_and_Tv",
                        "NMatchedSpecies": n_matched_species,
                        "TotalIntegerCounts": int(scaled.loc[gene].sum()),
                    }
                )
        matrix = pd.DataFrame(sample_rows, index=sample_names, columns=SBS96_ORDER).T
        matrix.index.name = "MutationType"
        matrix.to_csv(INPUT_DIR / f"{branch}_samples.txt", sep="\t")

    manifest = pd.DataFrame(manifest_rows)
    manifest.to_csv(INPUT_DIR / "input_manifest.csv", index=False)

    print(f"Prepared {len(manifest)} spectra from {n_matched_species} matched mammalian species.")

    print("\nRunning SigProfilerAssignment...")
    try:
        import SigProfilerAssignment
        from SigProfilerAssignment import Analyzer as Analyze
    except ImportError as error:
        raise RuntimeError(
            "SigProfilerAssignment is not installed. "
            "Install it with: pip install SigProfilerAssignment"
        ) from error

    WORK_DIR.mkdir(parents=True, exist_ok=True)
    for branch in BRANCHES:
        samples = INPUT_DIR / f"{branch}_samples.txt"
        if not samples.is_file():
            raise FileNotFoundError(
                f"Missing prepared branch matrix: {samples}"
            )
        output = WORK_DIR / branch
        output.mkdir(parents=True, exist_ok=True)
        print(f"SigProfilerAssignment: {branch}")
        Analyze.cosmic_fit(
            samples=str(samples),
            output=str(output),
            input_type="matrix",
            context_type="96",
            genome_build="GRCh37",
            cosmic_version=3.3,
            exome=False,
            collapse_to_SBS96=True,
            nnls_remove_penalty=0.01,
            nnls_add_penalty=0.02,
            exclude_signature_subgroups=EXCLUDED_SIGNATURE_SUBGROUPS,
            export_probabilities=False,
            make_plots=make_plots,
            sample_reconstruction_plots=False,
            verbose=False,
            cpu=cpu,
            add_background_signatures=True,
        )
    version = str(SigProfilerAssignment.__version__)

    print(f"SigProfilerAssignment version: {version}")

    print("\nAggregating signature activities, diagnostics, and priors...")
    activity_frames = []
    quality_frames = []

    for branch in BRANCHES:
        solution = WORK_DIR / branch / "Assignment_Solution"
        activities_path = solution / "Activities" / "Assignment_Solution_Activities.txt"
        stats_path = solution / "Solution_Stats" / "Assignment_Solution_Samples_Stats.txt"

        if not activities_path.is_file() or not stats_path.is_file():
            raise FileNotFoundError(f"Incomplete results for {branch}: {solution}")

        # Parse activities
        wide = pd.read_csv(activities_path, sep="\t", index_col=0)
        wide.index = wide.index.astype(str)
        wide.index.name = "Sample"
        long = wide.reset_index().melt(
            id_vars="Sample", var_name="Signature", value_name="Activity"
        )
        long["Activity"] = pd.to_numeric(long["Activity"], errors="raise")
        long["Branch"] = branch
        parsed = long["Sample"].map(parse_sample_name)
        long["Gene"] = parsed.str[0]
        long["SpectrumType"] = parsed.str[1]
        denominator = long.groupby(["Branch", "Sample"])["Activity"].transform("sum")
        long["ActivityFraction"] = long["Activity"].div(
            denominator.where(denominator.gt(0))
        ).fillna(0.0)
        activity_frames.append(long)

        # Parse quality stats
        stats = pd.read_csv(stats_path, sep="\t")
        sample_column = "Sample Names" if "Sample Names" in stats.columns else stats.columns[0]
        stats = stats.rename(columns={sample_column: "Sample"})
        stats["Sample"] = stats["Sample"].astype(str)
        stats["Branch"] = branch
        parsed_stats = stats["Sample"].map(parse_sample_name)
        stats["Gene"] = parsed_stats.str[0]
        stats["SpectrumType"] = parsed_stats.str[1]
        quality_frames.append(stats)

    activities = pd.concat(activity_frames, ignore_index=True)
    activities = activities.loc[activities["Activity"].gt(0)].reset_index(drop=True)
    quality = pd.concat(quality_frames, ignore_index=True)

    # Calculate priors
    signature_totals = activities.groupby("Signature", as_index=False)["Activity"].sum()
    total_activity = signature_totals["Activity"].sum()
    if total_activity <= 0:
        raise ValueError("SigProfilerAssignment returned no assigned activity")

    signature_totals["PriorUnrounded"] = signature_totals["Activity"] / total_activity
    signature_totals["Prior"] = signature_totals["PriorUnrounded"].round(2)
    priors = (
        signature_totals.loc[
            signature_totals["Activity"].gt(0) & signature_totals["Prior"].ge(0.01)
        ]
        .rename(columns={"Activity": "TotalActivity"})
        .sort_values(["Prior", "Signature"], ascending=[False, True])
        .reset_index(drop=True)
    )

    if priors.empty:
        raise ValueError("No SigProfiler signature reached 1% prior threshold")

    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    activities.to_csv(RESULTS_DIR / "sigprofiler_activities.csv", index=False)
    quality.to_csv(RESULTS_DIR / "sigprofiler_quality.csv", index=False)
    priors.to_csv(RESULTS_DIR / "sigprofiler_priors.csv", index=False)


    metadata = {
        "tool": "SigProfilerAssignment",
        "version": version,
        "cosmic_version": "3.3",
        "genome_build": "GRCh37",
        "input_type": "matrix",
        "context_type": "96",
        "source_context_type": "192",
        "nnls_remove_penalty": 0.01,
        "nnls_add_penalty": 0.02,
        "add_background_signatures": True,
        "excluded_signature_subgroups": EXCLUDED_SIGNATURE_SUBGROUPS,
        "make_plots": make_plots,
        "cpu": cpu,
    }
    (RESULTS_DIR / "sigprofiler_run_metadata.json").write_text(
        json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
    )

    print(f"Aggregated {activities[['Branch', 'Sample']].drop_duplicates().shape[0]} spectra")
    print(f"Found {len(priors)} signatures with a rounded prior of at least 1%")
    print("\nTop signatures:")
    print(priors[["Signature", "Prior", "TotalActivity"]].head(10).to_string(index=False))
