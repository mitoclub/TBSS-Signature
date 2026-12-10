# MIDORI2 amino-acid ratios between genes

## Question

This analysis compares two amino-acid count ratios across ten mammalian
mitochondrial H-template genes with L-coding CDS, in Major Arc order:

`COX1 → COX2 → ATP8 → ATP6 → COX3 → ND3 → ND4L → ND4 → ND5 → CytB`.

The analysis takes this order, the display names, and the gene colours from
the shared rCRS gene table in [`mtdna.py`](../../mtdna.py).

The ratios are:

- `(Asn + Lys) / Gly`;
- `Pro / (Phe + Leu[TTA/TTG])`, where only leucines encoded by `TTA` or `TTG`
  enter the denominator.

The less specific `Pro/Phe` ratio is no longer calculated. ND1 and ND2 are
outside the Major Arc definition used by the project. ND6 lies physically in
the arc and is excluded because it has an L template and H-coding CDS.
MIDORI names ATP6 and ATP8 `A6` and `A8`; the notebook uses their familiar
display names.

Species are discovered directly in MIDORI2. There is no MutSpec intersection,
mutation-spectrum weighting, or GenBank retrieval code.

## Input and run

Open [AminoAcidShift.ipynb](AminoAcidShift.ipynb) and select **Run All**.
The notebook reads the tracked [paired MIDORI2 cohort](../cohort/data/midori_gene_sequences.csv.gz)
with 1,932 mammalian taxa and all ten Major Arc genes. The
[cohort workflow](../cohort/README.md) explains the inputs and how to rebuild the table.

## Counts, zeros, and ratios

P, F, N, K, and G are counted in the validated protein. `Leu[TTA/TTG]` is
counted from the matched CDS because synonymous codons cannot be reconstructed
from a protein sequence. Dividing numerator and denominator by the same gene
length would cancel, so no additional length normalization is used.

Short genes make zero counts important: 1,819 of 1,932 ATP8 records contain no
glycine, and seven ND4L records contain no proline. Raw counts and raw ratios
where defined remain available in notebook memory. Tests, fold changes, and
figures use the explicitly documented continuity correction

```text
corrected ratio = (numerator + 0.5) / (denominator + 0.5)
```

This keeps zero-count observations instead of silently deleting most ATP8
measurements. Section 6 of the notebook repeats the tests separately without
any correction, on the genes that never need it. No analytical CSV tables are
generated.

## Statistical comparison

All ten gene measurements are linked within species. For each ratio the
notebook therefore uses:

1. a Friedman repeated-measures test for any difference among the ten genes;
2. Kendall's `W` as the omnibus effect size;
3. a one-sided Page trend test for an overall increase along the predefined
   Major Arc order;
4. all 45 forward pairwise comparisons, tested as `later > earlier` with
   one-sided paired Wilcoxon signed-rank tests on log2 corrected ratios;
5. Holm correction across the 45 post-hoc tests within each ratio.

The nine adjacent pairs and the `CytB / COX1` endpoint are marked as planned,
but all 45 comparisons are calculated. Nothing is selected post hoc because it
looks especially strong. ATP8/ATP6 and ND4L/ND4 overlap in physical coordinates,
so the ordered test describes a broad positional trend rather than ten equally
spaced independent exposure steps.

## Separate check on genes that need no pseudocount

Only two genes make the continuity correction necessary here: ATP8 for
`(Asn+Lys)/Gly` and ND4L for `Pro/(Phe+Leu[TTA/TTG])`. Notebook section 6
therefore repeats the whole pipeline on raw, uncorrected ratios after dropping,
for each ratio, the genes whose numerator or denominator is zero in at least one
species. The exclusion follows the count structure and is decided before the
tests; all 1,932 species are kept, so the comparison stays paired.

- `(Asn+Lys)/Gly` keeps `COX1 → COX2 → ATP6 → COX3 → ND3 → ND4L → ND4 → ND5 →
  CytB`;
- `Pro/(Phe+Leu[TTA/TTG])` keeps `COX1 → COX2 → ATP8 → ATP6 → COX3 → ND3 → ND4 →
  ND5 → CytB`.

Adjacency is redefined inside each reduced order, and Holm correction runs
across its 36 forward pairs, so this family differs from the 45-pair family of
the main analysis. The corrected ten-gene results stay primary; the reduced sets
answer only whether the correction drives them. Results live in
`sensitivity_omnibus`, `sensitivity_pairwise`, and `correction_comparison`;
no figure or CSV is produced.

## Figures

The notebook produces two figures as PNG and editable PDF:

1. `figures/amino_acid_ratios_by_gene.*` — two vertically aligned
   violin/boxplot panels across all ten genes. Faint lines retain every
   within-species trajectory; dots and the dark line show medians. The y-axis is
   logarithmic. Each panel shows the one-sided paired
   Wilcoxon p-value for the pre-specified `CytB > COX1` endpoint.
2. `figures/paired_ratio_fold_changes.*` — two upper-triangular matrices showing
   the median within-species fold change for every one of the 45 forward gene
   pairs. Adjacent comparisons are outlined, and `CytB / COX1` has a gold
   outline. This avoids both an unreadable 90-row forest plot and post-hoc
   selection of only the largest effects. P-values are not drawn in this figure.

There are no plots of species counts, availability, or attrition.

## Current result

Both ratios differ strongly among genes (`Friedman p < 10^-300`), with
Kendall's `W = 0.927` for `(Asn+Lys)/Gly` and `W = 0.830` for the
proline-based ratio.

The broad ordered Page trend is supported for `(Asn+Lys)/Gly`
(`Holm p = 2.13 × 10^-87`) but not for `Pro/(Phe+Leu[TTA/TTG])` (`p = 1`).
Neither ratio follows a strict step-by-step increase because several adjacent
contrasts decrease. Nevertheless, the pre-specified CytB endpoint is above
COX1 for both ratios:

| Ratio | Median CytB/COX1 fold change | Species with increase |
|---|---:|---:|
| `(Asn+Lys)/Gly` | 1.863× | 100.0% |
| `Pro/(Phe+Leu[TTA/TTG])` | 1.249× | 95.4% |

These are sample-level paired results, not phylogenetically corrected inference.

Without the correction, on the pseudocount-free genes only, both ratios still
differ among genes (`Friedman p < 10^-300`), with `W = 0.903` for
`(Asn+Lys)/Gly` on nine genes and `W = 0.772` for the proline-based ratio. The
ordered Page trend becomes stronger for `(Asn+Lys)/Gly` once ATP8 is removed
(`p < 10^-300`, against `2.13 × 10^-87` with ten corrected genes) and stays
unsupported for the proline ratio (`p = 1`). The endpoint is unchanged:

| Ratio | Median CytB/COX1, corrected | Median CytB/COX1, uncorrected |
|---|---:|---:|
| `(Asn+Lys)/Gly` | 1.863× | 1.880× |
| `Pro/(Phe+Leu[TTA/TTG])` | 1.249× | 1.249× |

Of the 36 gene pairs shared by both versions of each ratio, all 36 keep their
direction for `(Asn+Lys)/Gly` (one has a tied uncorrected median) and all 36
keep the same Holm decision at 0.05. For `Pro/(Phe+Leu[TTA/TTG])` 35 of 36 agree
on both; the exception is `ND3 / COX1`, a near-null contrast whose median fold
change moves from 1.022 to 0.989. The 0.5 correction therefore does not create
the reported gene differences.

## Outputs

Counts, ratios, omnibus tests, all 90 ratio-specific post-hoc rows and effect
matrices are displayed or available as DataFrames in the notebook. The two
figures are saved in [`figures/`](figures/). The [cohort verifier](../cohort/verify_midori.py)
checks the input, ratio calculations and figures.

## Interpretation limit

The sample is uneven across mammalian clades, and species are not
phylogenetically independent. Effect sizes and consistency across paired species
are therefore emphasized over extremely small p-values. A phylogenetic or
genus-balanced sensitivity analysis would be a separate extension.
