"""Summarize and plot matched 12-component mutation spectra

Supply the same species for each selected gene. Resampling whole species
preserves the paired observations across genes.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from itertools import combinations
from math import ceil
from pathlib import Path
import sys

import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.colors import to_rgba
from matplotlib.figure import Figure
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.stats import wilcoxon

_REPOSITORY_ROOT = Path(__file__).resolve().parent.parent
if str(_REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPOSITORY_ROOT))

from analysis_stats import bootstrap_estimates, holm_adjust
from mtdna import DISPLAY_NAMES, canonical_order
from spectra import (
    COMPLEMENT,
    SBS12_ORDER,
    matched_species,
    select_common_species,
    validate_spectrum_profiles,
)


DEFAULT_GENE_LABELS = dict(DISPLAY_NAMES)

DEFAULT_GENE_COLORS = {
    "CO1": "#0072B2",
    "CO3": "#E69F00",
    "Cytb": "#009E73",
    "ND2": "#CC79A7",
    "ND6": "#D55E00",
}

_OKABE_ITO = (
    "#0072B2",
    "#E69F00",
    "#009E73",
    "#CC79A7",
    "#D55E00",
    "#56B4E9",
    "#F0E442",
    "#000000",
)
_PLOT_TEXT = "#20262E"
_PAIRED_LINE = "#667085"

DEFAULT_MUTATION_RATIOS = {
    "C>T/G>A": ("C>T", "G>A"),
    "A>G/T>C": ("A>G", "T>C"),
}

@dataclass(frozen=True)
class MatchedSpectrumInfo:
    """Validated dimensions of a matched spectrum table"""

    genes: tuple[str, ...]
    species: tuple[object, ...]
    mutations: tuple[str, ...]

    @property
    def n_species(self) -> int:
        return len(self.species)


@dataclass(frozen=True)
class SpectrumPlotResult:
    """Figure and the numerical values used to draw it"""

    fig: Figure
    axes: Axes | np.ndarray
    summary: pd.DataFrame
    genes: tuple[str, ...]
    n_species: int
    pairwise_tests: pd.DataFrame | None = None


def orient_substitutions_to_heavy_strand(
    data: pd.DataFrame,
    *,
    mutation_col: str = "Mut",
    keep_original: bool = True,
    original_col: str = "Mut_raw",
) -> pd.DataFrame:
    """Complement coding-strand labels once to obtain heavy-strand notation"""

    if mutation_col not in data.columns:
        raise ValueError(f"Missing mutation column: {mutation_col!r}")
    result = data.copy()
    if keep_original:
        if original_col in result.columns and original_col != mutation_col:
            raise ValueError(
                f"Cannot preserve source labels: {original_col!r} already exists"
            )
        result[original_col] = result[mutation_col]
    labels = result[mutation_col]
    if isinstance(labels.dtype, pd.CategoricalDtype):
        # Validate declared categories even when the matching rows are absent
        unique_labels = labels.cat.categories.to_list()
        if labels.isna().any():
            unique_labels.append(np.nan)
    elif labels.empty:
        return result
    else:
        unique_labels = labels.unique()
    complemented = {}
    for label in unique_labels:
        substitution = str(label)
        if (
            len(substitution) != 3
            or substitution[1] != ">"
            or substitution[0] not in "ACGT"
            or substitution[2] not in "ACGT"
        ):
            raise ValueError(f"Invalid single-base substitution label: {label!r}")
        complemented[label] = substitution.translate(COMPLEMENT)
    result[mutation_col] = labels.map(complemented)
    return result


def calculate_opportunity_adjusted_burden(data: pd.DataFrame) -> pd.DataFrame:
    """Add reconstructed substitutions per opportunity before normalization"""

    expected = pd.to_numeric(data["Expected"], errors="raise")
    observed = pd.to_numeric(data["Observed"], errors="raise").fillna(0)
    if not np.isfinite(expected).all() or expected.le(0).any():
        raise ValueError("Expected opportunities must be finite and strictly positive")
    if not np.isfinite(observed).all() or observed.lt(0).any():
        raise ValueError("Observed reconstructed burdens must be finite and non-negative")
    return data.assign(OpportunityAdjusted=observed / expected)



def validate_matched_spectra(
    data: pd.DataFrame,
    *,
    genes: Sequence[str],
    mutation_order: Sequence[str] = SBS12_ORDER,
    species_col: str = "Species",
    gene_col: str = "Gene",
    mutation_col: str = "Mut",
    value_col: str = "MutSpec",
    require_sum_to_one: bool = True,
    atol: float = 1e-8,
) -> MatchedSpectrumInfo:
    """Require complete 12-component spectra on an already matched cohort

    Extra genes, unequal species sets, duplicates and invalid values raise errors.
    """

    ordered_genes = canonical_order(genes, min_genes=2, max_genes=5)
    ordered_mutations = tuple(mutation_order)
    if len(ordered_mutations) != 12 or len(set(ordered_mutations)) != 12:
        raise ValueError("mutation_order must contain 12 unique substitutions")

    validate_spectrum_profiles(
        data, ordered_mutations,
        species_col=species_col,
        gene_col=gene_col,
        mutation_col=mutation_col,
        value_col=value_col,
        require_sum_to_one=require_sum_to_one,
        atol=atol,
    )
    species = matched_species(
        data, ordered_genes, gene_col=gene_col, species_col=species_col
    )

    return MatchedSpectrumInfo(
        genes=ordered_genes,
        species=species,
        mutations=ordered_mutations,
    )


def summarize_matched_spectra(
    data: pd.DataFrame,
    *,
    genes: Sequence[str],
    mutation_order: Sequence[str] = SBS12_ORDER,
    estimator: str = "mean",
    confidence: float = 0.95,
    n_boot: int = 2_000,
    random_state: int | np.random.Generator = 0,
    species_col: str = "Species",
    gene_col: str = "Gene",
    mutation_col: str = "Mut",
    value_col: str = "MutSpec",
    require_sum_to_one: bool = True,
) -> pd.DataFrame:
    """Summarise matched spectra with species-bootstrap intervals"""

    info = validate_matched_spectra(
        data,
        genes=genes,
        mutation_order=mutation_order,
        species_col=species_col,
        gene_col=gene_col,
        mutation_col=mutation_col,
        value_col=value_col,
        require_sum_to_one=require_sum_to_one,
    )
    if estimator not in {"mean", "median"}:
        raise ValueError("estimator must be 'mean' or 'median'")
    if not 0 < confidence < 1:
        raise ValueError("confidence must be between zero and one")
    if n_boot < 1:
        raise ValueError("n_boot must be at least one")

    values = spectrum_array(
        data,
        info,
        species_col=species_col,
        gene_col=gene_col,
        mutation_col=mutation_col,
        value_col=value_col,
    )
    estimate_function = np.mean if estimator == "mean" else np.median
    estimates = estimate_function(values, axis=0)
    bootstrap = bootstrap_estimates(
        values,
        estimate_function=estimate_function,
        n_boot=n_boot,
        random_state=random_state,
    )
    alpha = (1 - confidence) / 2
    lows, highs = np.quantile(bootstrap, [alpha, 1 - alpha], axis=0)

    records = []
    for gene_index, gene in enumerate(info.genes):
        for mutation_index, mutation in enumerate(info.mutations):
            records.append(
                {
                    gene_col: gene,
                    mutation_col: mutation,
                    "n_species": info.n_species,
                    "estimate": float(estimates[gene_index, mutation_index]),
                    "ci_low": float(lows[gene_index, mutation_index]),
                    "ci_high": float(highs[gene_index, mutation_index]),
                    "estimator": estimator,
                    "confidence": confidence,
                }
            )
    return pd.DataFrame.from_records(records)


def plot_mutation_comparison(
    data: pd.DataFrame,
    mutation: str,
    *,
    genes: Sequence[str],
    mutation_order: Sequence[str] = SBS12_ORDER,
    gene_labels: Mapping[str, str] | None = None,
    confidence: float = 0.95,
    n_boot: int = 2_000,
    random_state: int | np.random.Generator = 0,
    palette: Mapping[str, object] | Sequence[object] | None = None,
    show_species_lines: bool = True,
    pairwise_alternative: str = "two-sided",
    ax: Axes | None = None,
    species_col: str = "Species",
    gene_col: str = "Gene",
    mutation_col: str = "Mut",
    value_col: str = "MutSpec",
) -> SpectrumPlotResult:
    """Plot one substitution across 2–5 genes with paired Wilcoxon tests

    ``pairwise_alternative`` compares Gene2 with Gene1. Use ``"greater"`` for
    Gene2 > Gene1, ``"less"`` for Gene2 < Gene1, or the default ``"two-sided"``.
    """

    info = validate_matched_spectra(
        data,
        genes=genes,
        mutation_order=mutation_order,
        species_col=species_col,
        gene_col=gene_col,
        mutation_col=mutation_col,
        value_col=value_col,
    )
    if mutation not in info.mutations:
        raise ValueError(f"Unknown mutation {mutation!r}; expected {info.mutations}")
    summary = summarize_matched_spectra(
        data,
        genes=info.genes,
        mutation_order=info.mutations,
        confidence=confidence,
        n_boot=n_boot,
        random_state=random_state,
        species_col=species_col,
        gene_col=gene_col,
        mutation_col=mutation_col,
        value_col=value_col,
    )
    mutation_summary = summary.loc[summary[mutation_col].eq(mutation)].copy()
    labels = {**DEFAULT_GENE_LABELS, **(gene_labels or {})}
    colors = resolve_palette(info.genes, palette)
    values = _mutation_matrix(
        data,
        mutation,
        info,
        species_col=species_col,
        gene_col=gene_col,
        mutation_col=mutation_col,
        value_col=value_col,
    )
    pairwise_tests = paired_wilcoxon_tests(
        values,
        info.genes,
        comparison_label=mutation,
        comparison_col=mutation_col,
        alternative=pairwise_alternative,
    )
    pairwise_tests = apply_holm_correction(pairwise_tests)

    if ax is None:
        fig, ax = plt.subplots(figsize=(max(3.5, 1.55 * len(info.genes)), 3.45))
    else:
        fig = ax.figure
    draw_paired_boxplot(
        ax,
        values,
        info.genes,
        labels,
        colors,
        show_species_lines=show_species_lines,
    )
    style_paired_axis(ax)
    ax.set_ylabel("Normalized spectrum weight")
    ax.set_title(
        f"{mutation}  ·  N = {info.n_species} paired species",
        loc="left",
        fontsize=10.5,
        fontweight="bold",
        pad=8,
    )
    annotate_pairwise_tests(
        ax,
        pairwise_tests,
        info.genes,
        gene_labels=labels,
        y_position=0.90,
        stacked_single=True,
    )
    fig.tight_layout(pad=0.7)
    return SpectrumPlotResult(
        fig,
        ax,
        mutation_summary,
        info.genes,
        info.n_species,
        pairwise_tests,
    )


def plot_tsss_gradient(
    data: pd.DataFrame,
    gene_metadata: pd.DataFrame,
    *,
    genes: Sequence[str],
    mutations: Sequence[str] = ("C>T",),
    tsss_col: str = "dssh_proxy",
    label_col: str = "display_gene",
    proxy_label: str = "Relative single-stranded duration proxy (DssH)",
    mutation_order: Sequence[str] = SBS12_ORDER,
    confidence: float = 0.95,
    n_boot: int = 2_000,
    random_state: int | np.random.Generator = 0,
    show_species_lines: bool = True,
    species_col: str = "Species",
    gene_col: str = "Gene",
    mutation_col: str = "Mut",
    value_col: str = "MutSpec",
    require_sum_to_one: bool = True,
    y_label: str = "Mean normalized spectrum weight",
    figure_title: str = "Mutation spectrum gradient across matched species",
) -> SpectrumPlotResult:
    """Plot selected mutation values along a numeric proxy from ``gene_metadata``"""

    info = validate_matched_spectra(
        data,
        genes=genes,
        mutation_order=mutation_order,
        species_col=species_col,
        gene_col=gene_col,
        mutation_col=mutation_col,
        value_col=value_col,
        require_sum_to_one=require_sum_to_one,
    )
    selected_mutations = tuple(mutations)
    if not selected_mutations or len(set(selected_mutations)) != len(selected_mutations):
        raise ValueError("mutations must contain at least one unique label")
    unknown_mutations = set(selected_mutations).difference(info.mutations)
    if unknown_mutations:
        raise ValueError(f"Unknown mutations: {sorted(unknown_mutations)}")

    metadata = _validate_gene_metadata(
        gene_metadata,
        info.genes,
        gene_col=gene_col,
        tsss_col=tsss_col,
        label_col=label_col,
    )
    ordered_genes = tuple(metadata[gene_col])
    summary = summarize_matched_spectra(
        data,
        genes=ordered_genes,
        mutation_order=info.mutations,
        confidence=confidence,
        n_boot=n_boot,
        random_state=random_state,
        species_col=species_col,
        gene_col=gene_col,
        mutation_col=mutation_col,
        value_col=value_col,
        require_sum_to_one=require_sum_to_one,
    ).merge(metadata, on=gene_col, validate="many_to_one")

    n_panels = len(selected_mutations)
    n_columns = min(2, n_panels)
    n_rows = ceil(n_panels / n_columns)
    fig, axes = plt.subplots(
        n_rows,
        n_columns,
        figsize=(6.3 * n_columns, 4.4 * n_rows),
        sharex=True,
        squeeze=False,
    )
    flat_axes = axes.ravel()
    x = metadata[tsss_col].to_numpy(dtype=float)
    display_labels = metadata[label_col].astype(str).to_list()
    colors = dict(
        zip(selected_mutations, sns.color_palette("colorblind", n_panels))
    )

    for panel_index, mutation in enumerate(selected_mutations):
        ax = flat_axes[panel_index]
        values = _mutation_matrix(
            data,
            mutation,
            info,
            species_col=species_col,
            gene_col=gene_col,
            mutation_col=mutation_col,
            value_col=value_col,
        )
        mutation_summary = (
            summary.loc[summary[mutation_col].eq(mutation)]
            .set_index(gene_col)
            .loc[list(ordered_genes)]
        )
        draw_tsss_panel(
            ax,
            x,
            values,
            mutation_summary,
            color=colors[mutation],
            confidence=confidence,
            show_species_lines=show_species_lines,
        )
        ax.set_title(mutation)
        ax.set_xticks(x, display_labels)
        ax.set_xlabel(proxy_label)
        ax.set_ylabel(y_label)

    for unused_axis in flat_axes[n_panels:]:
        unused_axis.set_visible(False)
    fig.suptitle(
        f"{figure_title} (N = {info.n_species})",
        y=1.01,
    )
    fig.tight_layout()
    return SpectrumPlotResult(
        fig,
        axes if n_panels > 1 else flat_axes[0],
        summary.loc[summary[mutation_col].isin(selected_mutations)].copy(),
        ordered_genes,
        info.n_species,
    )


def summarize_tsss_slopes(
    data: pd.DataFrame,
    gene_metadata: pd.DataFrame,
    *,
    genes: Sequence[str],
    mutations: Sequence[str] = ("C>T",),
    tsss_col: str = "dssh_proxy",
    label_col: str = "display_gene",
    confidence: float = 0.95,
    n_boot: int = 2_000,
    random_state: int | np.random.Generator = 0,
    mutation_order: Sequence[str] = SBS12_ORDER,
    species_col: str = "Species",
    gene_col: str = "Gene",
    mutation_col: str = "Mut",
    value_col: str = "MutSpec",
    require_sum_to_one: bool = True,
) -> pd.DataFrame:
    """Summarise descriptive within-species slopes along the supplied TSSS proxy"""

    info = validate_matched_spectra(
        data,
        genes=genes,
        mutation_order=mutation_order,
        species_col=species_col,
        gene_col=gene_col,
        mutation_col=mutation_col,
        value_col=value_col,
        require_sum_to_one=require_sum_to_one,
    )
    metadata = _validate_gene_metadata(
        gene_metadata,
        info.genes,
        gene_col=gene_col,
        tsss_col=tsss_col,
        label_col=label_col,
    )
    selected_mutations = tuple(mutations)
    unknown_mutations = set(selected_mutations).difference(info.mutations)
    if unknown_mutations:
        raise ValueError(f"Unknown mutations: {sorted(unknown_mutations)}")
    if not 0 < confidence < 1:
        raise ValueError("confidence must be between zero and one")
    if n_boot < 1:
        raise ValueError("n_boot must be at least one")

    x = metadata[tsss_col].to_numpy(dtype=float)
    centered_x = x - x.mean()
    denominator = float(np.sum(centered_x**2))
    if np.isclose(denominator, 0):
        raise ValueError(f"{tsss_col} must vary across genes")
    rng = np.random.default_rng(random_state)
    alpha = (1 - confidence) / 2
    records = []

    for mutation in selected_mutations:
        values = _mutation_matrix(
            data,
            mutation,
            info,
            species_col=species_col,
            gene_col=gene_col,
            mutation_col=mutation_col,
            value_col=value_col,
        )
        slopes = (values @ centered_x) / denominator
        bootstrap_means = bootstrap_estimates(slopes, n_boot=n_boot, random_state=rng)
        low, high = np.quantile(bootstrap_means, [alpha, 1 - alpha])
        records.append(
            {
                mutation_col: mutation,
                "n_species": info.n_species,
                "mean_slope_per_proxy_unit": float(slopes.mean()),
                "ci_low": float(low),
                "ci_high": float(high),
                "median_species_slope": float(np.median(slopes)),
                "fraction_species_positive": float(np.mean(slopes > 0)),
                "confidence": confidence,
            }
        )
    return pd.DataFrame.from_records(records)


def calculate_mutation_ratios(
    data: pd.DataFrame,
    *,
    genes: Sequence[str],
    ratios: Mapping[str, tuple[str, str]] = DEFAULT_MUTATION_RATIOS,
    mutation_order: Sequence[str] = SBS12_ORDER,
    value_col: str = "MutSpec",
    require_sum_to_one: bool = True,
    zero_denominator: str = "raise",
    species_col: str = "Species",
    class_col: str = "Class",
    gene_col: str = "Gene",
    mutation_col: str = "Mut",
) -> pd.DataFrame:
    """Calculate mutation ratios within every matched species/gene profile

    Zero denominators raise by default. ``zero_denominator='drop_species'``
    excludes the affected species from every gene and ratio to preserve pairing.
    """

    info = validate_matched_spectra(
        data,
        genes=genes,
        mutation_order=mutation_order,
        species_col=species_col,
        gene_col=gene_col,
        mutation_col=mutation_col,
        value_col=value_col,
        require_sum_to_one=require_sum_to_one,
    )
    if not ratios:
        raise ValueError("ratios must contain at least one definition")
    available = set(info.mutations)
    ratio_definitions: dict[str, tuple[str, str]] = {}
    for label, pair in ratios.items():
        if not str(label).strip() or len(pair) != 2:
            raise ValueError(f"Ratio {label!r} must have a label and two mutations")
        numerator, denominator = pair
        missing = {numerator, denominator}.difference(available)
        if missing:
            raise ValueError(
                f"Ratio {label!r} contains unknown mutations: {sorted(missing)}"
            )
        ratio_definitions[str(label)] = (numerator, denominator)
    if zero_denominator not in {"raise", "drop_species"}:
        raise ValueError(
            "zero_denominator must be either 'raise' or 'drop_species'"
        )

    index_columns = [species_col, gene_col]
    if class_col in data.columns:
        index_columns.insert(1, class_col)
    values = (
        data.pivot(
            index=index_columns,
            columns=mutation_col,
            values=value_col,
        )
        .reindex(columns=list(info.mutations))
        .sort_index()
    )

    invalid_species: set[object] = set()
    for _, (_, denominator_mutation) in ratio_definitions.items():
        invalid = values[denominator_mutation].le(0)
        if invalid.any():
            invalid_species.update(
                values.index.get_level_values(species_col)[invalid]
            )

    if invalid_species and zero_denominator == "raise":
        examples = sorted(invalid_species, key=str)[:5]
        raise ValueError(
            "Mutation-ratio denominators must be positive; affected species "
            f"include {examples}"
        )
    if invalid_species:
        keep = ~values.index.get_level_values(species_col).isin(invalid_species)
        values = values.loc[keep]
        if values.empty:
            raise ValueError("No matched species remain after denominator filtering")

    records: list[pd.DataFrame] = []
    for ratio_label, (numerator_mutation, denominator_mutation) in (
        ratio_definitions.items()
    ):
        ratio_table = values[[numerator_mutation, denominator_mutation]].reset_index()
        ratio_table = ratio_table.rename(
            columns={
                numerator_mutation: "NumeratorValue",
                denominator_mutation: "DenominatorValue",
            }
        )
        ratio_table["Ratio"] = ratio_label
        ratio_table["NumeratorMut"] = numerator_mutation
        ratio_table["DenominatorMut"] = denominator_mutation
        ratio_table["RatioValue"] = (
            ratio_table["NumeratorValue"] / ratio_table["DenominatorValue"]
        )
        records.append(ratio_table)

    result = pd.concat(records, ignore_index=True)
    if not np.isfinite(result["RatioValue"]).all():
        raise ValueError("Mutation ratios must be finite")
    output_columns = [species_col]
    if class_col in result.columns:
        output_columns.append(class_col)
    output_columns.extend(
        [
            gene_col,
            "Ratio",
            "NumeratorMut",
            "DenominatorMut",
            "NumeratorValue",
            "DenominatorValue",
            "RatioValue",
        ]
    )
    return result.loc[:, output_columns].sort_values(
        ["Ratio", species_col, gene_col]
    ).reset_index(drop=True)


def draw_tsss_panel(
    ax: Axes,
    proxy: np.ndarray,
    species_values: np.ndarray,
    summary: pd.DataFrame,
    *,
    color: object,
    confidence: float,
    show_species_lines: bool = True,
) -> None:
    """Draw matched trajectories and their bootstrap summary in proxy order"""

    if show_species_lines:
        for trajectory in species_values:
            ax.plot(proxy, trajectory, color="#64748B", alpha=0.09, linewidth=0.7)
    estimates = summary["estimate"].to_numpy(dtype=float)
    errors = np.vstack(
        [
            estimates - summary["ci_low"].to_numpy(dtype=float),
            summary["ci_high"].to_numpy(dtype=float) - estimates,
        ]
    )
    ax.errorbar(
        proxy,
        estimates,
        yerr=errors,
        color=color,
        marker="o",
        markersize=6,
        linewidth=2,
        capsize=4,
        label=f"Mean ({int(confidence * 100)}% bootstrap CI)",
    )
    ax.legend(frameon=False, fontsize=9)
    sns.despine(ax=ax)


def ratio_value_array(
    ratio_values: pd.DataFrame,
    species: Sequence[object],
    genes: Sequence[str],
    ratios: Sequence[str],
    *,
    species_col: str,
    gene_col: str,
) -> np.ndarray:
    """Arrange ratio values as a complete species-by-gene-by-ratio array"""

    columns = pd.MultiIndex.from_product(
        [genes, ratios], names=[gene_col, "Ratio"]
    )
    matrix = (
        ratio_values.pivot(
            index=species_col,
            columns=[gene_col, "Ratio"],
            values="RatioValue",
        )
        .reindex(index=list(species), columns=columns)
    )
    if matrix.isna().any().any():
        raise ValueError("Mutation-ratio table is not complete across species and genes")
    return matrix.to_numpy(dtype=float).reshape(
        len(species), len(genes), len(ratios)
    )


def summarize_ratio_values(
    values: np.ndarray,
    genes: Sequence[str],
    ratios: Mapping[str, tuple[str, str]],
    *,
    gene_col: str,
    confidence: float,
    n_boot: int,
    random_state: int | np.random.Generator,
) -> pd.DataFrame:
    """Get ratio means, medians and intervals from species resampling"""

    if not 0 < confidence < 1:
        raise ValueError("confidence must be between zero and one")
    if n_boot < 1:
        raise ValueError("n_boot must be at least one")

    estimates = values.mean(axis=0)
    medians = np.median(values, axis=0)
    bootstrap = bootstrap_estimates(
        values,
        estimate_function=np.mean,
        n_boot=n_boot,
        random_state=random_state,
    )
    alpha = (1 - confidence) / 2
    lows, highs = np.quantile(bootstrap, [alpha, 1 - alpha], axis=0)

    records = []
    for gene_index, gene in enumerate(genes):
        for ratio_index, (label, (numerator, denominator)) in enumerate(ratios.items()):
            records.append(
                {
                    gene_col: gene,
                    "Ratio": label,
                    "NumeratorMut": numerator,
                    "DenominatorMut": denominator,
                    "n_species": len(values),
                    "estimate": float(estimates[gene_index, ratio_index]),
                    "ci_low": float(lows[gene_index, ratio_index]),
                    "ci_high": float(highs[gene_index, ratio_index]),
                    "median": float(medians[gene_index, ratio_index]),
                    "confidence": confidence,
                }
            )
    return pd.DataFrame.from_records(records)


def paired_wilcoxon_tests(
    values: np.ndarray,
    genes: Sequence[str],
    *,
    comparison_label: str,
    comparison_col: str,
    alternative: str = "two-sided",
) -> pd.DataFrame:
    """Run paired Wilcoxon tests with direction defined as Gene2 vs Gene1

    Reverse the alternative for SciPy, which tests Gene1 minus Gene2.
    """

    if values.ndim != 2 or values.shape[1] != len(genes):
        raise ValueError("values must have one column per gene")
    if not np.isfinite(values).all():
        raise ValueError("Paired-test values must be finite")
    alternative = str(alternative).casefold().strip()
    if alternative not in {"two-sided", "greater", "less"}:
        raise ValueError(
            "pairwise_alternative must be 'two-sided', 'greater', or 'less'"
        )
    scipy_alternative = {
        "two-sided": "two-sided",
        "greater": "less",
        "less": "greater",
    }[alternative]

    records = []
    for first_index, second_index in combinations(range(len(genes)), 2):
        first_values = values[:, first_index]
        second_values = values[:, second_index]
        differences = second_values - first_values
        if np.all(differences == 0):
            statistic, p_value = 0.0, 1.0
            p_value_underflow = False
        else:
            test = wilcoxon(
                first_values,
                second_values,
                alternative=scipy_alternative,
                zero_method="wilcox",
                method="auto",
            )
            statistic = float(test.statistic)
            raw_p_value = float(test.pvalue)
            p_value_underflow = raw_p_value == 0.0
            p_value = (
                float(np.finfo(float).tiny) if p_value_underflow else raw_p_value
            )
        first_gene = genes[first_index]
        second_gene = genes[second_index]
        if alternative == "greater":
            hypothesis = f"{second_gene} > {first_gene}"
        elif alternative == "less":
            hypothesis = f"{second_gene} < {first_gene}"
        else:
            hypothesis = f"{second_gene} != {first_gene}"
        records.append(
            {
                comparison_col: comparison_label,
                "Gene1": first_gene,
                "Gene2": second_gene,
                "n_species": values.shape[0],
                "n_nonzero_pairs": int(np.count_nonzero(differences)),
                "statistic": statistic,
                "p_value": p_value,
                "p_value_underflow": p_value_underflow,
                "median_paired_difference": float(np.median(differences)),
                "difference_definition": "Gene2 - Gene1",
                "alternative": alternative,
                "alternative_hypothesis": hypothesis,
                "scipy_alternative_on_gene1_minus_gene2": scipy_alternative,
                "test": (
                    "Paired Wilcoxon signed-rank (two-sided)"
                    if alternative == "two-sided"
                    else "Paired Wilcoxon signed-rank (one-sided)"
                ),
            }
        )

    return pd.DataFrame.from_records(records)


def apply_holm_correction(tests: pd.DataFrame) -> pd.DataFrame:
    """Adjust the p-values in one test family and preserve row order"""

    return tests.assign(
        p_value_holm=holm_adjust(tests["p_value"]),
        p_value_holm_underflow=tests["p_value_underflow"],
    )


def annotate_pairwise_tests(
    ax: Axes,
    tests: pd.DataFrame,
    genes: Sequence[str],
    *,
    gene_labels: Mapping[str, str] | None = None,
    y_position: float = 0.97,
    stacked_single: bool = False,
) -> None:
    """Write the paired test and p-value in the upper-right"""

    if tests.empty:
        return
    # Preserve the drawing signature for existing callers
    _ = genes, gene_labels, stacked_single
    multiple_tests = len(tests) > 1
    alternatives = set(tests["alternative"])
    sidedness = "two-sided" if alternatives == {"two-sided"} else "one-sided"
    p_values = []
    for _, row in tests.iterrows():
        p_value = float(row["p_value_holm"])
        upper_bound = bool(row.get("p_value_holm_underflow", False))
        if not np.isfinite(p_value) or not 0 <= p_value <= 1:
            raise ValueError("p-value must be finite and lie between zero and one")
        if p_value == 0:
            upper_bound = True
            p_value = float(np.finfo(float).tiny)
        operator = "<" if upper_bound else "="
        number_format = ".2e" if p_value < 0.001 else ".3f"
        p_values.append(f"{operator} {p_value:{number_format}}")
    p_label = "Holm p-values" if multiple_tests else "p-value"
    lines = [
        f"Paired Wilcoxon, {sidedness}",
        f"{p_label} {', '.join(p_values)}",
    ]

    for line_number, line in enumerate(lines):
        ax.text(
            0.98,
            y_position - 0.055 * line_number,
            line,
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=8.0,
            color=_PLOT_TEXT,
            bbox={
                "boxstyle": "square,pad=0.04",
                "facecolor": "white",
                "edgecolor": "none",
                "alpha": 1.0,
            },
            zorder=10,
        )


def draw_paired_boxplot(
    ax: Axes,
    values: np.ndarray,
    genes: Sequence[str],
    gene_labels: Mapping[str, str],
    colors: Mapping[str, object],
    *,
    show_species_lines: bool,
) -> None:
    """Draw matched trajectories behind the boxplots"""

    x = np.arange(len(genes), dtype=float)
    if show_species_lines:
        for species_values in values:
            ax.plot(
                x,
                species_values,
                color=_PAIRED_LINE,
                alpha=0.075,
                linewidth=0.45,
                solid_capstyle="round",
                zorder=1,
            )
    boxplot = ax.boxplot(
        [values[:, index] for index in range(len(genes))],
        positions=x,
        widths=0.38,
        whis=1.5,
        patch_artist=True,
        showfliers=False,
        tick_labels=[gene_labels.get(gene, gene) for gene in genes],
        boxprops={"linewidth": 1.0},
        whiskerprops={"color": "#4B5563", "linewidth": 0.9},
        capprops={"color": "#4B5563", "linewidth": 0.9},
        medianprops={"color": _PLOT_TEXT, "linewidth": 1.5},
        zorder=3,
    )
    for patch, gene in zip(boxplot["boxes"], genes):
        patch.set_facecolor(to_rgba(colors[gene], 0.58))
        patch.set_edgecolor(colors[gene])
    ax.set_xlim(-0.52, len(genes) - 0.48)


def style_paired_axis(ax: Axes) -> None:
    ax.set_facecolor("white")
    ax.grid(False)
    sns.despine(ax=ax, top=True, right=True)
    for spine in ("left", "bottom"):
        ax.spines[spine].set_color("#31363C")
        ax.spines[spine].set_linewidth(0.8)
    ax.tick_params(axis="x", length=0, pad=6, labelsize=8.5, colors=_PLOT_TEXT)
    ax.tick_params(axis="y", length=3, width=0.8, labelsize=8, colors=_PLOT_TEXT)
    ax.yaxis.label.set_color(_PLOT_TEXT)
    ax.yaxis.label.set_size(9)



def spectrum_array(
    data: pd.DataFrame,
    info: MatchedSpectrumInfo,
    *,
    species_col: str,
    gene_col: str,
    mutation_col: str,
    value_col: str,
) -> np.ndarray:
    numeric_data = data.assign(
        _numeric_spectrum_value=pd.to_numeric(data[value_col], errors="raise")
    )
    matrix = numeric_data.pivot(
        index=species_col,
        columns=[gene_col, mutation_col],
        values="_numeric_spectrum_value",
    )
    columns = pd.MultiIndex.from_product(
        [info.genes, info.mutations], names=[gene_col, mutation_col]
    )
    matrix = matrix.reindex(index=list(info.species), columns=columns)
    return matrix.to_numpy(dtype=float).reshape(
        info.n_species, len(info.genes), len(info.mutations)
    )


def _mutation_matrix(
    data: pd.DataFrame,
    mutation: str,
    info: MatchedSpectrumInfo,
    *,
    species_col: str,
    gene_col: str,
    mutation_col: str,
    value_col: str,
) -> np.ndarray:
    matrix = (
        data.loc[data[mutation_col].eq(mutation)]
        .pivot(index=species_col, columns=gene_col, values=value_col)
        .reindex(index=list(info.species), columns=list(info.genes))
    )
    return matrix.to_numpy(dtype=float)




def resolve_palette(
    genes: Sequence[str],
    palette: Mapping[str, object] | Sequence[object] | None,
) -> dict[str, object]:
    if palette is None:
        resolved: dict[str, object] = {}
        fallback_index = 0
        for gene in genes:
            if gene in DEFAULT_GENE_COLORS:
                resolved[gene] = DEFAULT_GENE_COLORS[gene]
            else:
                resolved[gene] = _OKABE_ITO[fallback_index % len(_OKABE_ITO)]
                fallback_index += 1
        return resolved
    if isinstance(palette, Mapping):
        missing = [gene for gene in genes if gene not in palette]
        if missing:
            raise ValueError(f"Palette is missing colors for: {missing}")
        return {gene: palette[gene] for gene in genes}
    colors = list(palette)
    if len(colors) < len(genes):
        raise ValueError("Palette sequence has fewer colors than genes")
    return dict(zip(genes, colors))


def _validate_gene_metadata(
    gene_metadata: pd.DataFrame,
    genes: Sequence[str],
    *,
    gene_col: str,
    tsss_col: str,
    label_col: str,
) -> pd.DataFrame:
    required = {gene_col, tsss_col, label_col}
    missing = required.difference(gene_metadata.columns)
    if missing:
        raise ValueError(f"gene_metadata is missing columns: {sorted(missing)}")
    metadata = gene_metadata.loc[
        gene_metadata[gene_col].isin(genes), [gene_col, tsss_col, label_col]
    ].copy()
    if metadata[gene_col].duplicated().any():
        raise ValueError("gene_metadata must contain one row per gene")
    if set(metadata[gene_col]) != set(genes):
        missing_genes = sorted(set(genes) - set(metadata[gene_col]), key=str)
        raise ValueError(f"gene_metadata is missing genes: {missing_genes}")
    metadata[tsss_col] = pd.to_numeric(metadata[tsss_col], errors="coerce")
    if metadata[[tsss_col, label_col]].isna().any().any():
        raise ValueError("TSSS proxy values and display labels must be complete")
    if not np.isfinite(metadata[tsss_col]).all():
        raise ValueError("TSSS proxy values must be finite")
    if metadata[tsss_col].duplicated().any():
        raise ValueError("TSSS proxy values must be unique across genes")
    return metadata.sort_values(tsss_col).reset_index(drop=True)


__all__ = [
    "DEFAULT_GENE_COLORS",
    "DEFAULT_GENE_LABELS",
    "DEFAULT_MUTATION_RATIOS",
    "MatchedSpectrumInfo",
    "SBS12_ORDER",
    "SpectrumPlotResult",
    "calculate_mutation_ratios",
    "calculate_opportunity_adjusted_burden",
    "draw_tsss_panel",
    "orient_substitutions_to_heavy_strand",
    "plot_mutation_comparison",
    "plot_tsss_gradient",
    "ratio_value_array",
    "select_common_species",
    "summarize_matched_spectra",
    "summarize_ratio_values",
    "summarize_tsss_slopes",
    "validate_matched_spectra",
]
