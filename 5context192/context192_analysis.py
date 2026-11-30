"""Reusable analysis helpers for matched 192-component mutation spectra.

The source spectra use labels such as ``A[C>T]G``: the two outside bases are
the immediate neighbours and the substitution is inside brackets.  Functions
in this module keep the complete 192-component normalization explicit.  In
particular, summing the 16 context weights for a central substitution is a
useful *marginal of the 192-component model*, but it must not be presented as
the independently derived 12-component spectrum.

All bootstrap intervals resample whole species.  For complete matched spectra,
one species draw is shared by every gene and all 192 components in a replicate,
so profile covariance and mean-spectrum normalization are preserved.
``weighting='species'`` gives every species the same weight.
``weighting='equal_class'`` first estimates a quantity within each represented
vertebrate class and then averages those class estimates equally; this is a
sensitivity analysis, not a phylogenetic correction.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass
import re
from pathlib import Path
import sys

import numpy as np
import pandas as pd

_REPOSITORY_ROOT = Path(__file__).resolve().parent.parent
if str(_REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPOSITORY_ROOT))

from mtdna import canonical_order


BASE_ORDER = ("A", "C", "G", "T")

SBS12_ORDER = (
    "A>C",
    "A>G",
    "A>T",
    "C>A",
    "C>G",
    "C>T",
    "G>A",
    "G>C",
    "G>T",
    "T>A",
    "T>C",
    "T>G",
)

# PyMutSpec's ``ordered_sbs192_kp`` groups strand-complementary substitutions
# next to one another.  The paired order and colors below reproduce the visual
# grammar used by the reference mtdna-192component-mutspec-chordata project.
PAIRED_SBS12_ORDER = (
    "C>A",
    "G>T",
    "C>G",
    "G>C",
    "C>T",
    "G>A",
    "T>A",
    "A>T",
    "T>C",
    "A>G",
    "T>G",
    "A>C",
)

SBS12_COLOR_MAPPING = {
    "C>A": "deepskyblue",
    "G>T": "deepskyblue",
    "C>G": "black",
    "G>C": "black",
    "C>T": "red",
    "G>A": "red",
    "T>A": "silver",
    "A>T": "silver",
    "T>C": "yellowgreen",
    "A>G": "yellowgreen",
    "T>G": "pink",
    "A>C": "pink",
}

_COSMIC_SBS6 = frozenset(("C>A", "C>G", "C>T", "T>A", "T>C", "T>G"))
_COMPLEMENT = str.maketrans("ACGT", "TGCA")

# The second member of each pair is ordered by the reverse-complemented
# context, as in PyMutSpec.  This aligns mirrored contexts across paired
# substitution blocks instead of sorting every block independently.
PAIRED_CONTEXT192_ORDER = tuple(
    (
        f"{left}[{substitution}]{right}"
        if substitution in _COSMIC_SBS6
        else (
            f"{right.translate(_COMPLEMENT)}[{substitution}]"
            f"{left.translate(_COMPLEMENT)}"
        )
    )
    for substitution in PAIRED_SBS12_ORDER
    for left in BASE_ORDER
    for right in BASE_ORDER
)

CONTEXT192_ORDER = tuple(
    f"{left}[{substitution}]{right}"
    for substitution in SBS12_ORDER
    for left in BASE_ORDER
    for right in BASE_ORDER
)

QC_STATUS_ORDER = (
    "no_expected_opportunity",
    "opportunity_observed_zero",
    "opportunity_observed_positive",
    "no_expected_opportunity_but_observed_positive",
)

_CONTEXT_PATTERN = re.compile(
    r"^(?P<left>[ACGT])\[(?P<reference>[ACGT])>"
    r"(?P<alternate>[ACGT])\](?P<right>[ACGT])$"
)


@dataclass(frozen=True)
class ContextMutation:
    """Parsed representation of one ``L[REF>ALT]R`` component."""

    left: str
    reference: str
    alternate: str
    right: str

    @property
    def central_substitution(self) -> str:
        return f"{self.reference}>{self.alternate}"

    @property
    def flanking_context(self) -> str:
        return f"{self.left}_{self.right}"

    @property
    def reference_trinucleotide(self) -> str:
        return f"{self.left}{self.reference}{self.right}"


def parse_context_mutation(label: str) -> ContextMutation:
    """Parse and validate an exact ``L[REF>ALT]R`` mutation label."""

    match = _CONTEXT_PATTERN.fullmatch(str(label))
    if match is None:
        raise ValueError(
            f"Invalid context mutation label {label!r}; expected L[REF>ALT]R "
            "with A/C/G/T bases"
        )
    parsed = ContextMutation(**match.groupdict())
    if parsed.reference == parsed.alternate:
        raise ValueError(
            f"Invalid context mutation label {label!r}: reference and "
            "alternate bases must differ"
        )
    return parsed


def reverse_complement_context(context: ContextMutation) -> str:
    """Complement both alleles and swap the complemented flanks."""

    return (
        f"{context.right.translate(_COMPLEMENT)}"
        f"[{context.reference.translate(_COMPLEMENT)}>"
        f"{context.alternate.translate(_COMPLEMENT)}]"
        f"{context.left.translate(_COMPLEMENT)}"
    )


def annotate_context_qc(
    data: pd.DataFrame,
    *,
    expected_col: str = "Expected",
    observed_col: str = "Observed",
    status_col: str = "OpportunityStatus",
) -> pd.DataFrame:
    """Annotate expected-opportunity and observed-event states.

    Missing ``Observed`` values in the supplied spectra encode zero inferred
    events and are therefore grouped with explicit zeros.  They remain missing
    in the original column.  ``Expected == 0`` is labelled as no expected
    opportunity under this synonymous-site derivation; it is not evidence that
    the biochemical mutation itself is impossible.
    """

    missing = {expected_col, observed_col}.difference(data.columns)
    if missing:
        raise ValueError(f"Missing QC columns: {sorted(missing)}")

    expected = pd.to_numeric(data[expected_col], errors="coerce")
    if expected.isna().any() or not np.isfinite(expected).all():
        raise ValueError(f"{expected_col} must be numeric, complete, and finite")
    if expected.lt(0).any():
        raise ValueError(f"{expected_col} must be non-negative")

    observed_raw = data[observed_col]
    observed = pd.to_numeric(observed_raw, errors="coerce")
    invalid_observed = observed_raw.notna() & observed.isna()
    if invalid_observed.any():
        raise ValueError(f"Non-missing {observed_col} values must be numeric")
    finite_observed = observed.dropna()
    if not np.isfinite(finite_observed).all() or finite_observed.lt(0).any():
        raise ValueError(
            f"Non-missing {observed_col} values must be finite and non-negative"
        )

    no_opportunity = expected.eq(0)
    observed_positive = observed.fillna(0).gt(0)
    statuses = np.select(
        [
            no_opportunity & ~observed_positive,
            ~no_opportunity & ~observed_positive,
            ~no_opportunity & observed_positive,
            no_opportunity & observed_positive,
        ],
        list(QC_STATUS_ORDER),
        default="unclassified",
    )

    result = data.copy()
    result[status_col] = pd.Categorical(
        statuses, categories=list(QC_STATUS_ORDER), ordered=True
    )
    result["HasExpectedOpportunity"] = ~no_opportunity
    result["HasObservedMutation"] = observed_positive
    return result


def validate_matched_context192(
    data: pd.DataFrame,
    *,
    genes: Sequence[str],
    context_order: Sequence[str] = CONTEXT192_ORDER,
    species_col: str = "Species",
    class_col: str | None = "Class",
    gene_col: str = "Gene",
    mutation_col: str = "Mut",
    value_col: str = "MutSpec",
    expected_col: str = "Expected",
    observed_col: str = "Observed",
    require_sum_to_one: bool = True,
    atol: float = 1e-8,
) -> None:
    """Validate exact, normalized, all-gene matched 192-component profiles.

    Validation distinguishes rows with no expected synonymous opportunity from
    rows that have opportunity but no inferred observed event.  Both should
    have zero ``MutSpec``, but they have different interpretations.
    """

    ordered_genes = _normalise_genes(genes)
    contexts = _normalise_context_order(context_order)
    required = {
        species_col,
        gene_col,
        mutation_col,
        value_col,
        expected_col,
        observed_col,
    }
    if class_col is not None:
        required.add(class_col)
    missing = required.difference(data.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")
    if data.empty:
        raise ValueError("The matched 192-component table is empty")

    identifier_columns = [species_col, gene_col, mutation_col]
    if class_col is not None:
        identifier_columns.append(class_col)
    if data[identifier_columns].isna().any().any():
        raise ValueError("Required identifiers must not be missing")

    observed_genes = set(data[gene_col])
    requested_genes = set(ordered_genes)
    if observed_genes != requested_genes:
        missing_genes = sorted(requested_genes - observed_genes, key=str)
        extra_genes = sorted(observed_genes - requested_genes, key=str)
        raise ValueError(
            "Observed genes must exactly equal requested genes; "
            f"missing={missing_genes}, extra={extra_genes}"
        )

    duplicate = data.duplicated([species_col, gene_col, mutation_col])
    if duplicate.any():
        examples = data.loc[
            duplicate, [species_col, gene_col, mutation_col]
        ].head(3)
        raise ValueError(
            "Duplicate Species/Gene/Mut rows were found; examples: "
            f"{examples.to_dict('records')}"
        )

    values = pd.to_numeric(data[value_col], errors="coerce")
    if values.isna().any() or not np.isfinite(values).all():
        raise ValueError(f"{value_col} must be numeric, complete, and finite")
    if values.lt(0).any():
        raise ValueError(f"{value_col} must be non-negative")

    observed_contexts = set(data[mutation_col].astype(str))
    expected_contexts = set(contexts)
    if not observed_contexts.issubset(expected_contexts):
        invalid = sorted(observed_contexts - expected_contexts)[:5]
        raise ValueError(f"Unknown 192-component labels: {invalid}")
    profile_contexts = data.groupby(
        [species_col, gene_col], observed=True, sort=False
    )[mutation_col].agg(frozenset)
    expected_set = frozenset(contexts)
    invalid_profiles = profile_contexts[profile_contexts.ne(expected_set)]
    if not invalid_profiles.empty:
        examples = list(invalid_profiles.index[:3])
        raise ValueError(
            f"{len(invalid_profiles)} profiles do not contain the exact 192 "
            f"components; examples: {examples}"
        )

    species_by_gene = {
        gene: set(data.loc[data[gene_col].eq(gene), species_col])
        for gene in ordered_genes
    }
    reference_gene = ordered_genes[0]
    species = species_by_gene[reference_gene]
    mismatches = []
    for gene in ordered_genes[1:]:
        missing_species = species - species_by_gene[gene]
        extra_species = species_by_gene[gene] - species
        if missing_species or extra_species:
            mismatches.append(
                f"{gene}: missing={len(missing_species)}, "
                f"extra={len(extra_species)}"
            )
    if mismatches:
        raise ValueError(
            "Species sets differ across genes relative to "
            f"{reference_gene}: {'; '.join(mismatches)}"
        )
    if not species:
        raise ValueError("The common species set is empty")

    if require_sum_to_one:
        profile_sums = data.assign(_numeric_value=values).groupby(
            [species_col, gene_col], observed=True, sort=False
        )["_numeric_value"].sum()
        invalid_sum = ~np.isclose(
            profile_sums.to_numpy(dtype=float), 1.0, rtol=0, atol=atol
        )
        if invalid_sum.any():
            examples = profile_sums.iloc[np.flatnonzero(invalid_sum)[:3]]
            raise ValueError(
                f"{value_col} must sum to one in every species/gene "
                f"192-profile; examples: {examples.to_dict()}"
            )

    qc = annotate_context_qc(
        data, expected_col=expected_col, observed_col=observed_col
    )
    invalid_status = qc["OpportunityStatus"].eq(
        "no_expected_opportunity_but_observed_positive"
    )
    if invalid_status.any():
        raise ValueError(
            "Positive observed values were found where Expected == 0"
        )
    no_opportunity = qc["OpportunityStatus"].eq("no_expected_opportunity")
    observed_zero = qc["OpportunityStatus"].eq(
        "opportunity_observed_zero"
    )
    if values.loc[no_opportunity].gt(atol).any():
        raise ValueError(f"{value_col} must be zero where Expected == 0")
    if values.loc[observed_zero].gt(atol).any():
        raise ValueError(
            f"{value_col} must be zero where Expected > 0 but no event was observed"
        )

    if class_col is not None:
        species_classes = data[[species_col, class_col]].drop_duplicates()
        ambiguous = species_classes.groupby(species_col, observed=True)[
            class_col
        ].nunique()
        if ambiguous.gt(1).any():
            examples = list(ambiguous[ambiguous.gt(1)].index[:3])
            raise ValueError(
                f"Species map to multiple {class_col} values; examples: {examples}"
            )


def summarize_context_components(
    data: pd.DataFrame,
    *,
    genes: Sequence[str],
    central_substitutions: Sequence[str] | None = None,
    contexts: Sequence[str] | None = None,
    value_col: str = "MutSpec",
    estimator: str = "mean",
    weighting: str = "species",
    confidence: float = 0.95,
    n_boot: int = 2_000,
    random_state: int | np.random.Generator = 0,
    require_complete_profiles: bool = True,
    context_order: Sequence[str] = CONTEXT192_ORDER,
    species_col: str = "Species",
    class_col: str = "Class",
    gene_col: str = "Gene",
    mutation_col: str = "Mut",
    expected_col: str = "Expected",
    observed_col: str = "Observed",
) -> pd.DataFrame:
    """Summarize context components with species-bootstrap intervals.

    With ``require_complete_profiles=True`` (the default), the input must pass
    exact 192-profile validation.  One matched-species sample is then drawn per
    bootstrap replicate and reused for every selected gene and context.  This
    preserves covariance across the 192 components and across matched genes;
    for mean complete spectra, every bootstrap spectrum still sums to one.

    Set ``require_complete_profiles=False`` for a deliberate incomplete subset
    such as ``Expected > 0`` opportunity-normalized O/E rows.  Because the
    available species can then differ by component, each gene/context group is
    bootstrapped independently and its own ``n_species`` is reported.  Missing
    rows are never converted to zero.
    """

    ordered_genes = _normalise_genes(genes)
    ordered_contexts = _normalise_context_order(context_order)
    _validate_bootstrap_options(estimator, weighting, confidence, n_boot)
    if weighting == "equal_class" and class_col not in data.columns:
        raise ValueError(f"weighting='equal_class' requires {class_col!r}")

    if require_complete_profiles:
        validate_matched_context192(
            data,
            genes=ordered_genes,
            context_order=ordered_contexts,
            species_col=species_col,
            class_col=class_col,
            gene_col=gene_col,
            mutation_col=mutation_col,
            value_col=value_col,
            expected_col=expected_col,
            observed_col=observed_col,
        )
    prepared = _prepare_component_rows(
        data,
        genes=ordered_genes,
        value_col=value_col,
        allow_missing_values=not require_complete_profiles,
        species_col=species_col,
        class_col=class_col,
        gene_col=gene_col,
        mutation_col=mutation_col,
    )
    selected_contexts = _select_contexts(
        ordered_contexts,
        central_substitutions=central_substitutions,
        contexts=contexts,
    )
    prepared = prepared.loc[prepared[mutation_col].isin(selected_contexts)]
    if prepared.empty:
        raise ValueError("No rows remain for the selected contexts")

    estimate_function = np.mean if estimator == "mean" else np.median
    rng = _as_rng(random_state)
    alpha = (1 - confidence) / 2
    records: list[dict[str, object]] = []
    if require_complete_profiles:
        species = tuple(sorted(pd.unique(prepared[species_col]), key=str))
        if not species:
            raise ValueError("Cannot bootstrap an empty matched species cohort")

        species_class_rows = prepared[[species_col, class_col]].drop_duplicates()
        ambiguity = species_class_rows.groupby(species_col, observed=True)[
            class_col
        ].nunique()
        if ambiguity.gt(1).any():
            examples = list(ambiguity[ambiguity.gt(1)].index[:3])
            raise ValueError(
                f"Species map to multiple {class_col} values; examples: {examples}"
            )
        class_labels = (
            species_class_rows.drop_duplicates(species_col)
            .set_index(species_col)
            .reindex(species)[class_col]
        )
        if class_labels.isna().any():
            raise ValueError("Every matched species must have a class label")
        species_classes = class_labels.to_numpy()

        cube = np.empty(
            (len(species), len(ordered_genes), len(selected_contexts)),
            dtype=float,
        )
        for gene_index, gene in enumerate(ordered_genes):
            matrix = (
                prepared.loc[prepared[gene_col].eq(gene)]
                .pivot(index=species_col, columns=mutation_col, values=value_col)
                .reindex(index=species, columns=selected_contexts)
            )
            if matrix.isna().any().any():
                raise ValueError(
                    "Joint profile bootstrap requires every matched "
                    f"species/gene/context row; incomplete gene={gene!r}"
                )
            cube[:, gene_index, :] = matrix.to_numpy(dtype=float)

        joint_bootstrap = np.empty(
            (n_boot, len(ordered_genes), len(selected_contexts)), dtype=float
        )
        # Draw in batches to limit memory use while resampling complete species profiles.
        chunk_size = 50
        if weighting == "species":
            joint_estimate = estimate_function(cube, axis=0)
            for start in range(0, n_boot, chunk_size):
                stop = min(start + chunk_size, n_boot)
                draws = rng.integers(
                    0, len(species), size=(stop - start, len(species))
                )
                joint_bootstrap[start:stop] = estimate_function(cube[draws], axis=1)
        else:
            class_indices = [
                np.flatnonzero(species_classes == item)
                for item in sorted(pd.unique(species_classes), key=str)
            ]
            joint_estimate = np.mean(
                [estimate_function(cube[index], axis=0) for index in class_indices],
                axis=0,
            )
            for start in range(0, n_boot, chunk_size):
                stop = min(start + chunk_size, n_boot)
                class_bootstrap = []
                for index in class_indices:
                    draws = rng.integers(
                        0, len(index), size=(stop - start, len(index))
                    )
                    class_bootstrap.append(estimate_function(cube[index][draws], axis=1))
                joint_bootstrap[start:stop] = np.mean(class_bootstrap, axis=0)

        if (
            estimate_function is np.mean
            and len(selected_contexts) == 192
            and set(selected_contexts) == set(CONTEXT192_ORDER)
        ):
            if not np.allclose(joint_estimate.sum(axis=1), 1.0, rtol=0, atol=1e-8):
                raise ValueError("Mean matched profile estimates must sum to one")
            if not np.allclose(
                joint_bootstrap.sum(axis=2), 1.0, rtol=0, atol=1e-8
            ):
                raise ValueError(
                    "Every mean matched-profile bootstrap replicate must sum to one"
                )

        joint_low = np.quantile(joint_bootstrap, alpha, axis=0)
        joint_high = np.quantile(joint_bootstrap, 1 - alpha, axis=0)
        n_classes = int(pd.Series(species_classes).nunique())
        for gene_index, gene in enumerate(ordered_genes):
            for context_index, context in enumerate(selected_contexts):
                estimate = float(joint_estimate[gene_index, context_index])
                low = float(joint_low[gene_index, context_index])
                high = float(joint_high[gene_index, context_index])
                parsed = parse_context_mutation(context)
                records.append(
                    {
                        gene_col: gene,
                        mutation_col: context,
                        "Left": parsed.left,
                        "Reference": parsed.reference,
                        "Alternate": parsed.alternate,
                        "Right": parsed.right,
                        "CentralSubstitution": parsed.central_substitution,
                        "FlankingContext": parsed.flanking_context,
                        "ReferenceTrinucleotide": parsed.reference_trinucleotide,
                        "n_species": int(len(species)),
                        "n_classes": n_classes,
                        "estimate": estimate,
                        "ci_low": low,
                        "ci_high": high,
                        "estimator": estimator,
                        "weighting": weighting,
                        "confidence": confidence,
                        "n_boot": n_boot,
                        "bootstrap_unit": "matched_species_profile",
                        "joint_profile_bootstrap": True,
                        "value_col": value_col,
                    }
                )
        return pd.DataFrame.from_records(records)

    for gene in ordered_genes:
        gene_data = prepared.loc[prepared[gene_col].eq(gene)]
        for context in selected_contexts:
            component = gene_data.loc[gene_data[mutation_col].eq(context)]
            if component.empty:
                continue
            values = component[value_col].to_numpy(dtype=float)
            classes = component[class_col].to_numpy()
            estimate, bootstrap = _bootstrap_group_estimate(
                values,
                classes,
                estimator=estimate_function,
                weighting=weighting,
                n_boot=n_boot,
                rng=rng,
            )
            low, high = np.quantile(bootstrap, [alpha, 1 - alpha])
            parsed = parse_context_mutation(context)
            records.append(
                {
                    gene_col: gene,
                    mutation_col: context,
                    "Left": parsed.left,
                    "Reference": parsed.reference,
                    "Alternate": parsed.alternate,
                    "Right": parsed.right,
                    "CentralSubstitution": parsed.central_substitution,
                    "FlankingContext": parsed.flanking_context,
                    "ReferenceTrinucleotide": parsed.reference_trinucleotide,
                    "n_species": int(component[species_col].nunique()),
                    "n_classes": int(component[class_col].nunique()),
                    "estimate": float(estimate),
                    "ci_low": float(low),
                    "ci_high": float(high),
                    "estimator": estimator,
                    "weighting": weighting,
                    "confidence": confidence,
                    "n_boot": n_boot,
                    "bootstrap_unit": "species_within_gene_context",
                    "joint_profile_bootstrap": False,
                    "value_col": value_col,
                }
            )
    return pd.DataFrame.from_records(records)


def summarize_context_tsss_slopes(
    data: pd.DataFrame,
    gene_metadata: pd.DataFrame,
    *,
    genes: Sequence[str],
    central_substitutions: Sequence[str] | None = None,
    contexts: Sequence[str] | None = None,
    tsss_col: str = "dssh_proxy",
    label_col: str | None = "display_gene",
    value_col: str = "MutSpec",
    weighting: str = "species",
    confidence: float = 0.95,
    n_boot: int = 2_000,
    random_state: int | np.random.Generator = 0,
    require_complete_profiles: bool = True,
    minimum_species: int = 2,
    context_order: Sequence[str] = CONTEXT192_ORDER,
    species_col: str = "Species",
    class_col: str = "Class",
    gene_col: str = "Gene",
    mutation_col: str = "Mut",
    expected_col: str = "Expected",
    observed_col: str = "Observed",
) -> pd.DataFrame:
    """Summarize within-species context slopes along a numeric DssH proxy.

    A slope is first calculated within each species across the selected genes.
    Species are then bootstrapped either together or within class.  The
    centered-bootstrap p-value and BH q-value are descriptive screening tools;
    they do not account for phylogeny, linkage among contexts, or uncertainty in
    the fixed DssH proxy.
    """

    ordered_genes = _normalise_genes(genes)
    ordered_contexts = _normalise_context_order(context_order)
    _validate_bootstrap_options("mean", weighting, confidence, n_boot)
    if minimum_species < 2:
        raise ValueError("minimum_species must be at least two")
    if weighting == "equal_class" and class_col not in data.columns:
        raise ValueError(f"weighting='equal_class' requires {class_col!r}")

    if require_complete_profiles:
        validate_matched_context192(
            data,
            genes=ordered_genes,
            context_order=ordered_contexts,
            species_col=species_col,
            class_col=class_col,
            gene_col=gene_col,
            mutation_col=mutation_col,
            value_col=value_col,
            expected_col=expected_col,
            observed_col=observed_col,
        )
    prepared = _prepare_component_rows(
        data,
        genes=ordered_genes,
        value_col=value_col,
        allow_missing_values=not require_complete_profiles,
        species_col=species_col,
        class_col=class_col,
        gene_col=gene_col,
        mutation_col=mutation_col,
    )
    selected_contexts = _select_contexts(
        ordered_contexts,
        central_substitutions=central_substitutions,
        contexts=contexts,
    )
    prepared = prepared.loc[prepared[mutation_col].isin(selected_contexts)]
    if prepared.empty:
        raise ValueError("No rows remain for the selected contexts")

    # Validate the fixed gene positions before estimating slopes.
    required = {gene_col, tsss_col}
    if label_col is not None:
        required.add(label_col)
    missing = required.difference(gene_metadata.columns)
    if missing:
        raise ValueError(f"gene_metadata is missing columns: {sorted(missing)}")
    columns = [gene_col, tsss_col]
    if label_col is not None:
        columns.append(label_col)
    metadata = gene_metadata.loc[
        gene_metadata[gene_col].isin(ordered_genes), columns
    ].copy()
    if metadata[gene_col].duplicated().any():
        raise ValueError("gene_metadata must contain one row per gene")
    if set(metadata[gene_col]) != set(ordered_genes):
        absent = sorted(set(ordered_genes) - set(metadata[gene_col]), key=str)
        raise ValueError(f"gene_metadata is missing genes: {absent}")
    metadata[tsss_col] = pd.to_numeric(metadata[tsss_col], errors="coerce")
    if metadata[tsss_col].isna().any() or not np.isfinite(metadata[tsss_col]).all():
        raise ValueError(f"{tsss_col} values must be numeric, complete, and finite")
    if metadata[tsss_col].duplicated().any():
        raise ValueError(f"{tsss_col} values must be unique across genes")
    if label_col is not None and metadata[label_col].isna().any():
        raise ValueError(f"{label_col} values must be complete")
    metadata = metadata.sort_values(tsss_col).reset_index(drop=True)
    slope_genes = tuple(metadata[gene_col])
    x = metadata[tsss_col].to_numpy(dtype=float)
    centered_x = x - x.mean()
    denominator = float(np.sum(centered_x**2))
    if np.isclose(denominator, 0):
        raise ValueError(f"{tsss_col} must vary across genes")

    rng = _as_rng(random_state)
    alpha = (1 - confidence) / 2
    records: list[dict[str, object]] = []
    for context in selected_contexts:
        component = prepared.loc[prepared[mutation_col].eq(context)]
        if component.empty:
            continue
        matrix = component.pivot(
            index=species_col, columns=gene_col, values=value_col
        ).reindex(columns=list(slope_genes))
        matrix = matrix.dropna(axis=0, how="any")
        if len(matrix) < minimum_species:
            continue

        species_class_rows = component.loc[
            component[species_col].isin(matrix.index),
            [species_col, class_col],
        ].drop_duplicates()
        ambiguity = species_class_rows.groupby(species_col, observed=True)[
            class_col
        ].nunique()
        if ambiguity.gt(1).any():
            examples = list(ambiguity[ambiguity.gt(1)].index[:3])
            raise ValueError(
                f"Species map to multiple {class_col} values; examples: {examples}"
            )
        species_classes = (
            species_class_rows.drop_duplicates(species_col)
            .set_index(species_col)
            .reindex(matrix.index)[class_col]
            .to_numpy()
        )
        slopes = (matrix.to_numpy(dtype=float) @ centered_x) / denominator
        estimate, bootstrap = _bootstrap_group_estimate(
            slopes,
            species_classes,
            estimator=np.mean,
            weighting=weighting,
            n_boot=n_boot,
            rng=rng,
        )
        low, high = np.quantile(bootstrap, [alpha, 1 - alpha])
        centered_bootstrap = bootstrap - estimate
        p_value = (
            1
            + np.count_nonzero(
                np.abs(centered_bootstrap) >= abs(float(estimate))
            )
        ) / (n_boot + 1)
        parsed = parse_context_mutation(context)
        class_sizes = pd.Series(species_classes).value_counts()
        records.append(
            {
                mutation_col: context,
                "Left": parsed.left,
                "Reference": parsed.reference,
                "Alternate": parsed.alternate,
                "Right": parsed.right,
                "CentralSubstitution": parsed.central_substitution,
                "FlankingContext": parsed.flanking_context,
                "ReferenceTrinucleotide": parsed.reference_trinucleotide,
                "n_species": int(len(slopes)),
                "n_classes": int(len(class_sizes)),
                "min_species_per_class": int(class_sizes.min()),
                "max_species_per_class": int(class_sizes.max()),
                "mean_slope_per_proxy_unit": float(estimate),
                "ci_low": float(low),
                "ci_high": float(high),
                "median_species_slope": float(np.median(slopes)),
                "fraction_species_positive": float(np.mean(slopes > 0)),
                "bootstrap_p_two_sided": float(p_value),
                "confidence": confidence,
                "weighting": weighting,
                "value_col": value_col,
                "p_value_method": "centered_species_bootstrap",
            }
        )

    result = pd.DataFrame.from_records(records)
    if result.empty:
        raise ValueError(
            "No selected context has enough species with values for every gene"
        )
    # Benjamini-Hochberg adjustment across the selected contexts.
    p_values = result["bootstrap_p_two_sided"].to_numpy(dtype=float)
    if p_values.ndim != 1 or not np.isfinite(p_values).all():
        raise ValueError("p-values must be a finite one-dimensional array")
    if ((p_values < 0) | (p_values > 1)).any():
        raise ValueError("p-values must lie between zero and one")
    order = np.argsort(p_values)
    ranked = p_values[order]
    adjusted = ranked * len(ranked) / np.arange(1, len(ranked) + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    q_values = np.empty_like(adjusted)
    q_values[order] = np.clip(adjusted, 0, 1)
    result["fdr_bh_q"] = q_values
    return result


def _normalise_genes(genes: Sequence[str]) -> tuple[str, ...]:
    """Validate a gene selection and force it into canonical mtDNA order."""

    ordered = tuple(genes)
    if len(ordered) < 2:
        raise ValueError("genes must contain at least two entries")
    if len(set(ordered)) != len(ordered):
        raise ValueError("genes must contain unique entries")
    return canonical_order(ordered)


def _normalise_context_order(context_order: Sequence[str]) -> tuple[str, ...]:
    contexts = tuple(str(item) for item in context_order)
    if len(contexts) != 192 or len(set(contexts)) != 192:
        raise ValueError("context_order must contain exactly 192 unique labels")
    for context in contexts:
        parse_context_mutation(context)
    if set(contexts) != set(CONTEXT192_ORDER):
        missing = sorted(set(CONTEXT192_ORDER) - set(contexts))[:5]
        extra = sorted(set(contexts) - set(CONTEXT192_ORDER))[:5]
        raise ValueError(
            "context_order must contain the canonical 192 components; "
            f"missing={missing}, extra={extra}"
        )
    return contexts


def _select_contexts(
    context_order: Sequence[str],
    *,
    central_substitutions: Sequence[str] | None,
    contexts: Sequence[str] | None,
) -> tuple[str, ...]:
    selected = list(context_order)
    if central_substitutions is not None:
        substitutions = tuple(str(item) for item in central_substitutions)
        if not substitutions or len(set(substitutions)) != len(substitutions):
            raise ValueError(
                "central_substitutions must contain at least one unique label"
            )
        unknown = set(substitutions).difference(SBS12_ORDER)
        if unknown:
            raise ValueError(f"Unknown central substitutions: {sorted(unknown)}")
        substitution_set = set(substitutions)
        selected = [
            context
            for context in selected
            if parse_context_mutation(context).central_substitution
            in substitution_set
        ]
    if contexts is not None:
        requested = tuple(str(item) for item in contexts)
        if not requested or len(set(requested)) != len(requested):
            raise ValueError("contexts must contain at least one unique label")
        unknown = set(requested).difference(context_order)
        if unknown:
            raise ValueError(f"Unknown contexts: {sorted(unknown)[:5]}")
        requested_set = set(requested)
        selected = [item for item in selected if item in requested_set]
    if not selected:
        raise ValueError("No contexts satisfy the requested filters")
    return tuple(selected)


def _prepare_component_rows(
    data: pd.DataFrame,
    *,
    genes: Sequence[str],
    value_col: str,
    allow_missing_values: bool,
    species_col: str,
    class_col: str,
    gene_col: str,
    mutation_col: str,
) -> pd.DataFrame:
    required = {species_col, class_col, gene_col, mutation_col, value_col}
    missing = required.difference(data.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")
    subset = data.loc[data[gene_col].isin(genes)].copy()
    absent = [gene for gene in genes if gene not in set(subset[gene_col])]
    if absent:
        raise ValueError(f"Genes absent from the analysis rows: {absent}")
    if subset[[species_col, class_col, gene_col, mutation_col]].isna().any().any():
        raise ValueError("Required component identifiers must not be missing")
    duplicate = subset.duplicated([species_col, gene_col, mutation_col])
    if duplicate.any():
        examples = subset.loc[
            duplicate, [species_col, gene_col, mutation_col]
        ].head(3)
        raise ValueError(
            "Duplicate Species/Gene/Mut rows were found; examples: "
            f"{examples.to_dict('records')}"
        )

    numeric = pd.to_numeric(subset[value_col], errors="coerce")
    invalid_nonmissing = subset[value_col].notna() & numeric.isna()
    if invalid_nonmissing.any():
        raise ValueError(f"Non-missing {value_col} values must be numeric")
    if not np.isfinite(numeric.dropna()).all():
        raise ValueError(f"Non-missing {value_col} values must be finite")
    if numeric.dropna().lt(0).any():
        raise ValueError(f"Non-missing {value_col} values must be non-negative")
    if numeric.isna().any():
        if not allow_missing_values:
            raise ValueError(f"{value_col} must be complete")
        subset = subset.loc[numeric.notna()].copy()
        numeric = numeric.loc[numeric.notna()]
    subset[value_col] = numeric.to_numpy(dtype=float)

    for label in pd.unique(subset[mutation_col]):
        parse_context_mutation(str(label))
    species_classes = subset[[species_col, class_col]].drop_duplicates()
    ambiguity = species_classes.groupby(species_col, observed=True)[
        class_col
    ].nunique()
    if ambiguity.gt(1).any():
        examples = list(ambiguity[ambiguity.gt(1)].index[:3])
        raise ValueError(
            f"Species map to multiple {class_col} values; examples: {examples}"
        )
    return subset


def _validate_bootstrap_options(
    estimator: str,
    weighting: str,
    confidence: float,
    n_boot: int,
) -> None:
    if estimator not in {"mean", "median"}:
        raise ValueError("estimator must be 'mean' or 'median'")
    if weighting not in {"species", "equal_class"}:
        raise ValueError("weighting must be 'species' or 'equal_class'")
    if not 0 < confidence < 1:
        raise ValueError("confidence must be between zero and one")
    if n_boot < 1:
        raise ValueError("n_boot must be at least one")


def _bootstrap_group_estimate(
    values: np.ndarray,
    classes: np.ndarray,
    *,
    estimator,
    weighting: str,
    n_boot: int,
    rng: np.random.Generator,
    chunk_size: int = 250,
) -> tuple[float, np.ndarray]:
    values = np.asarray(values, dtype=float)
    classes = np.asarray(classes)
    if len(values) == 0:
        raise ValueError("Cannot bootstrap an empty group")
    bootstrap = np.empty(n_boot, dtype=float)

    if weighting == "species":
        estimate = float(estimator(values))
        for start in range(0, n_boot, chunk_size):
            stop = min(start + chunk_size, n_boot)
            draws = rng.integers(
                0, len(values), size=(stop - start, len(values))
            )
            bootstrap[start:stop] = estimator(values[draws], axis=1)
        return estimate, bootstrap

    class_values = [
        values[classes == item] for item in sorted(pd.unique(classes), key=str)
    ]
    if not class_values:
        raise ValueError("Equal-class weighting requires at least one class")
    estimate = float(np.mean([estimator(group) for group in class_values]))
    for start in range(0, n_boot, chunk_size):
        stop = min(start + chunk_size, n_boot)
        class_bootstrap = np.empty(
            (stop - start, len(class_values)), dtype=float
        )
        for class_index, group in enumerate(class_values):
            draws = rng.integers(
                0, len(group), size=(stop - start, len(group))
            )
            class_bootstrap[:, class_index] = estimator(
                group[draws], axis=1
            )
        bootstrap[start:stop] = class_bootstrap.mean(axis=1)
    return estimate, bootstrap


def _as_rng(
    random_state: int | np.random.Generator,
) -> np.random.Generator:
    if isinstance(random_state, np.random.Generator):
        return random_state
    return np.random.default_rng(random_state)


__all__ = [
    "BASE_ORDER",
    "CONTEXT192_ORDER",
    "PAIRED_CONTEXT192_ORDER",
    "PAIRED_SBS12_ORDER",
    "SBS12_COLOR_MAPPING",
    "ContextMutation",
    "QC_STATUS_ORDER",
    "SBS12_ORDER",
    "annotate_context_qc",
    "parse_context_mutation",
    "reverse_complement_context",
    "summarize_context_components",
    "summarize_context_tsss_slopes",
    "validate_matched_context192",
]
