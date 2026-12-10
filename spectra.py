"""Shared definitions and validation for mitochondrial substitution spectra"""

from collections.abc import Iterable, Mapping, Sequence

import numpy as np
import pandas as pd

from mtdna import canonical_order


BASE_ORDER = tuple("ACGT")
COMPLEMENT = str.maketrans("ACGT", "TGCA")
SBS12_ORDER = tuple(f"{ref}>{alt}" for ref in BASE_ORDER for alt in BASE_ORDER if ref != alt)


def orient_substitutions_to_heavy_strand(
    data: pd.DataFrame,
    *,
    mutation_col: str = "Mut",
    keep_original: bool = True,
    original_col: str = "Mut_raw",
) -> pd.DataFrame:
    """Complement raw L-coding substitution labels once to obtain H-strand notation"""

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


def species_per_gene(
    data: pd.DataFrame, *, gene_col: str = "Gene", species_col: str = "Species"
) -> dict[str, set]:
    """List the species represented by each gene"""

    return data.groupby(gene_col, observed=True)[species_col].agg(set).to_dict()


def common_species_count(species_by_gene: Mapping[str, set], *genes: str) -> int | None:
    """Count the all-gene intersection when every requested gene is present"""

    if not set(genes).issubset(species_by_gene):
        return None
    return len(set.intersection(*(species_by_gene[gene] for gene in genes)))


def select_common_species(
    data: pd.DataFrame,
    genes: Sequence[str],
    *,
    species_col: str = "Species",
    gene_col: str = "Gene",
    max_genes: int | None = 5,
) -> tuple[pd.DataFrame, tuple[object, ...]]:
    """Return the selected rows and species shared by every requested gene"""

    ordered = canonical_order(genes, min_genes=2, max_genes=max_genes)
    missing_columns = {species_col, gene_col}.difference(data.columns)
    if missing_columns:
        raise ValueError(f"Missing required columns: {sorted(missing_columns)}")
    species_by_gene = species_per_gene(
        data.dropna(subset=[species_col]), gene_col=gene_col, species_col=species_col
    )
    present = set(data[gene_col].dropna())
    absent = [gene for gene in ordered if gene not in present]
    if absent:
        raise ValueError(f"Genes absent from the input table: {absent}")
    common = set.intersection(*(species_by_gene.get(gene, set()) for gene in ordered))
    if not common:
        raise ValueError(f"No species are shared by all genes: {ordered}")
    matched = data.loc[data[gene_col].isin(ordered) & data[species_col].isin(common)]
    return matched.copy(), tuple(sorted(common, key=str))


def matched_species(
    data: pd.DataFrame, genes: Sequence[str], *, gene_col: str, species_col: str
) -> tuple[object, ...]:
    """Require the same species for precisely the requested genes"""

    species_by_gene = species_per_gene(data, gene_col=gene_col, species_col=species_col)
    observed, requested = set(species_by_gene), set(genes)
    if observed != requested:
        raise ValueError(
            "Observed genes must exactly equal the requested genes. "
            f"Missing: {sorted(requested - observed, key=str)}. "
            f"Extra: {sorted(observed - requested, key=str)}"
        )
    reference = species_by_gene[genes[0]]
    mismatches = [gene for gene in genes[1:] if species_by_gene[gene] != reference]
    if mismatches:
        raise ValueError(f"Species sets differ from {genes[0]} for genes: {mismatches}")
    return tuple(sorted(reference, key=str))


def validate_spectrum_profiles(
    data: pd.DataFrame,
    components: Iterable[str],
    *,
    species_col: str = "Species",
    gene_col: str = "Gene",
    mutation_col: str = "Mut",
    value_col: str = "MutSpec",
    require_sum_to_one: bool = True,
    atol: float = 1e-8,
) -> pd.Series:
    """Require complete species/gene spectra and return their numeric weights"""

    identifiers = [species_col, gene_col, mutation_col]
    missing = set([*identifiers, value_col]).difference(data.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")
    if data.empty:
        raise ValueError("The spectrum table is empty")
    if data[identifiers].isna().any().any():
        raise ValueError("Species, gene and substitution labels must be complete")
    if data.duplicated(identifiers).any():
        raise ValueError("Duplicate species/gene/substitution rows were found")

    expected = frozenset(components)
    observed = data.groupby([species_col, gene_col], observed=True)[mutation_col].agg(frozenset)
    invalid = observed[observed.ne(expected)]
    if not invalid.empty:
        raise ValueError(
            f"Expected exactly {len(expected)} components per profile. "
            f"Invalid species/gene examples: {list(invalid.index[:3])}"
        )
    values = pd.to_numeric(data[value_col], errors="coerce")
    if values.isna().any() or not np.isfinite(values).all() or values.lt(0).any():
        raise ValueError(f"{value_col} must be finite, complete and non-negative")
    if require_sum_to_one:
        totals = values.groupby([data[species_col], data[gene_col]], observed=True).sum()
        if not np.allclose(totals.to_numpy(), 1, rtol=0, atol=atol):
            raise ValueError(f"{value_col} must sum to one per species/gene profile")
    return values
