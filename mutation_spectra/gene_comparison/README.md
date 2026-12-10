# Compare mutation spectra between genes

## Question

This analysis compares context-free 12-component mutation spectra across
mitochondrial genes in a matched mammalian cohort. The notebook example uses
`CO1` and `Cytb`, with 104 species common to both genes.

## Inputs

- [SBS12 source spectra](../inputs_and_coverage/source_data/MutSpecVertebrates12.csv.gz)
- [Coverage tables](../inputs_and_coverage/results/) document which gene
  combinations have usable matched cohorts. The notebook matches species
  directly from the source spectra

`CompareTGenes.ipynb` currently selects the exact common species directly from
the primary table and saves that cohort alongside the results.

## Run

The notebook selects `Mammalia`, forms the all-gene intersection, orients
substitution labels to heavy-strand notation, validates
every matched profile, and then draws:

- the complete 12-component spectrum comparison;
- within-species differences of all 12 components **without the 100%
  normalization** for a two-gene selection;
- detailed paired comparisons for `C>T` and `G>A`; and
- paired boxplots for the within-profile ratios `C>T/G>A` and `A>G/T>C`.

As in the [positional analysis](../positional_analysis/README.md), the ratios
are calculated separately within every
species/gene profile, without a pseudocount, rather than as ratios of
cross-species means. Because profile normalization cancels in a ratio, the
values are identical for normalized and pre-normalization spectrum components.

The boxplots use a clean, colorblind-safe journal style. Every faint trajectory
is retained and represents one matched species. Ratio panels use a logarithmic
y-axis, with a reference line at ratio 1, so their long right tails do not
compress the boxes. Exact zero numerators are kept at zero in a short linear
segment attached to the logarithmic scale; no plotting pseudocount is added.

## Differences without normalization

`MutSpec` sums to one within every species/gene profile, so its 12 components
are compositional: a rise in `C>T` forces a fall elsewhere even when nothing
about the other components changed. The within-species difference figure
therefore differences the pre-normalization quantity

```text
OpportunityAdjusted = Observed.fillna(0) / Expected
```

which is the same intermediate used in the positional analysis. It is an opportunity-adjusted
reconstructed substitution burden, not an absolute mutation frequency or rate.
Each species still contributes one paired difference `CytB - COX1` per
substitution; only the closure is removed. The figure has two panels with the
same numbers: the full range, and a zoom scaled to the ten smaller components
with `C>T` and `A>G` marked off scale.

Removing the normalization changes the reading of the weaker components. Under
`MutSpec` the mean paired differences of `G>A` and `T>C` are negative
(-0.061 and -0.036), which is partly forced by the closure; on
`Observed / Expected` both are positive (+0.084 and +0.046). CytB carries more
of every component than COX1, but disproportionately more `C>T` and `A>G`.

The difference table reports two-sided paired Wilcoxon signed-rank tests.
Holm correction covers the family of 12 substitution tests for the selected
gene pair, including the substitutions outside the zoomed panel.

The ratio and single-substitution boxplots use prespecified directions.
The notebook tests `CytB > COX1` for both ratios and `C>T`, and `CytB < COX1`
for `G>A`. With more than two genes, Holm correction covers all gene pairs
within each plotted quantity. A numerical underflow is shown as an upper bound.

Means and uncertainty intervals are calculated by resampling whole species, so
the matched relationship between genes and mutation components is preserved.

To analyse another combination, change `GENES` in `CompareTGenes.ipynb` to a
selection of two or more available genes (`CO1`, `CO3`, `Cytb`, `ND2`). The
list is passed through `canonical_order` from
[`mtdna.py`](../../mtdna.py), so the genes are always plotted and tested in
canonical rCRS order and an unknown gene key raises immediately. The notebook
will regenerate filenames from that selection. `CLASS_FILTER` remains fixed to `"Mammalia"` for the current project.

## Reusable functions

[`CompareTGenes.ipynb`](CompareTGenes.ipynb) contains the figures for the full
spectrum, within-species differences and complementary-substitution ratios.
[`mutation_comparison.py`](mutation_comparison.py) provides heavy-strand
orientation, summaries, paired tests and the single-substitution boxplot
used for both `C>T` and `G>A`. The positional analysis uses the same ratio
calculation before estimating per-species slopes. The default ratios are
`C>T/G>A` and `A>G/T>C`, and a zero denominator raises an error.

The paired test helper uses the two-sided alternative by default. It records
`"greater"` as Gene2 > Gene1 and `"less"` as Gene2 < Gene1, along with SciPy's
reversed alternative on Gene1 - Gene2.

The summary and TSSS-gradient helpers accept `require_sum_to_one=False` for a
non-compositional value column. The positional analysis uses this explicitly for
`Observed.fillna(0) / Expected`; callers must supply an honest axis label because
that quantity is an opportunity-adjusted reconstructed burden, not an absolute
mutation rate.

The plotting functions expect a DataFrame already restricted to exactly the
same species for every selected gene. They validate that cohort but do not
silently intersect or drop species. From the repository root, add
`mutation_spectra/gene_comparison/` to `sys.path` before importing `mutation_comparison`.

## Results

Current reproducible tables are in [results/](results/).

- `common_species_<genes>.csv`: identifiers and source classes in the matched
  cohort;
- `matched_spectra_<genes>.csv`: row-level matched spectra;
- `matched_12_component_summary_<genes>.csv`: estimates and bootstrap
  confidence intervals;
- `matched_mutation_ratios_<genes>.csv`: per-species, per-gene ratio values;
- `matched_mutation_ratio_summary_<genes>.csv`: ratio means, medians, and
  species-bootstrap confidence intervals;
- `matched_CT_pairwise_tests_<genes>.csv`: paired test for the detailed `C>T`
  boxplot;
- `matched_GA_pairwise_tests_<genes>.csv`: paired test for the detailed `G>A`
  boxplot;
- `matched_mutation_ratio_pairwise_tests_<genes>.csv`: paired tests for the
  ratio boxplots;
- `matched_opportunity_adjusted_difference_summary_<genes>.csv`: per-substitution
  mean paired difference of `Observed / Expected` with species-bootstrap
  intervals, medians, and the fraction of species with an increase;
- `matched_opportunity_adjusted_difference_tests_<genes>.csv`: per-substitution
  paired Wilcoxon tests with raw p-values and Holm adjustment over all 12
  substitutions;
- `candidate_pair_counts.csv`: availability of the requested candidate pairs
  in the current taxonomic scope.

Current figures in `figures/` are `matched_12_component_<genes>.png` plus PNG
and vector PDF versions of `matched_opportunity_adjusted_differences_<genes>`,
`matched_CT_<genes>`, `matched_GA_<genes>`, and
`matched_mutation_ratios_<genes>`. Earlier mammal-only files with `paired_` or
`mean_` prefixes are preserved under `legacy_mammalia/` for provenance and are
not regenerated by the current notebook.

## Caveats

- `ND6` is absent from the supplied 12-component table and is not substituted
  with `ND2`.
- Heavy-strand complementation must be applied exactly once; applying it to an
  already oriented table reverses the intended notation.
- Bootstrap intervals describe variation across the matched species. They do
  not correct for phylogenetic non-independence.
- `Observed / Expected` removes the compositional closure but does not become
  an absolute mutation frequency: it is a reconstructed burden adjusted for
  synonymous opportunity, and its species-level values are unweighted by how
  many substitutions each species contributed.
- Ratios can be skewed and sensitive to small denominators; the saved
  species-level values should be inspected together with means and medians.
- The Wilcoxon tests use species as paired observations but do not account for
  phylogenetic non-independence; p-values should therefore be interpreted as
  descriptive evidence for this supplied cohort.
- The 104-species cohort is mammalian but remains taxonomically and
  phylogenetically non-independent.
