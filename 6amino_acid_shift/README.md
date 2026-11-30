# 6. MIDORI2 amino-acid ratios along the Major Arc

## Purpose

This stage compares two amino-acid count ratios across ten mammalian
mitochondrial protein-coding genes in Major Arc order:

`COX1 → COX2 → ATP8 → ATP6 → COX3 → ND3 → ND4L → ND4 → ND5 → CytB`.

The analysis takes this order, the display names, and the gene colours from
the shared rCRS gene table in [`../mtdna.py`](../mtdna.py).

The ratios are:

- `(Asn + Lys) / Gly`;
- `Pro / (Phe + Leu[TTA/TTG])`, where only leucines encoded by `TTA` or `TTG`
  enter the denominator.

The less specific `Pro/Phe` ratio is no longer calculated. ND1 and ND2 are
outside the Major Arc definition used by the project. ND6 lies physically in
the arc but is excluded because it is encoded on the opposite, light strand.
MIDORI names ATP6 and ATP8 `A6` and `A8`; the notebook uses their familiar
display names.

Species are discovered directly in MIDORI2. There is no MutSpec intersection,
mutation-spectrum weighting, or GenBank retrieval code.

## MIDORI2 input and cohort

The cache uses MIDORI2 `GenBank272_2026-06-07` (`GB272`) and contains one
`UNIQ_NUC` plus one `TOTAL_AA` archive for each of the ten genes: 20 archives in
total. The large archives live in `data/midori/`, are excluded from Git, and are
not replaced automatically. Their official URLs, sizes, SHA-256 hashes, and
scan counts are stored in `data/derived_midori/midori_file_manifest.csv`.

The backend scans only records annotated as `Mammalia` (TaxID 40674). TaxID is
the taxon key; species names are labels. A protein is paired with a CDS only
when accession and coordinates match exactly. Candidate selection is
deterministic and is completed before any ratio is calculated.

A selected record must be full-length, in frame, nearly unambiguous, free of
internal stops, and reproduce its paired protein under vertebrate mitochondrial
translation table 2. The final analytical cohort requires a QC-passing record
for every target gene, retaining a strictly paired comparison:

- 1,932 mammalian species;
- 19,320 `species × gene` sequence records.

The MIDORI `UNIQ_NUC` representatives are not a strict RefSeq-only collection.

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
   logarithmic. As requested, each panel contains only the one-sided paired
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

## Minimal outputs

The extraction backend writes only:

- `data/derived_midori/midori_file_manifest.csv`;
- `data/derived_midori/midori_gene_sequences.csv.gz`.

Counts, ratios, omnibus tests, all 90 ratio-specific post-hoc rows, and effect
matrices exist as in-memory DataFrames inside `AminoAcidShift.ipynb`.

## Execution and verification

Run `AminoAcidShift.ipynb` from the repository root or stage directory to
reproduce the analyses and figures using the tracked QC table. For a full
rebuild, place the 20 FASTA archives from the manifest in `data/midori/` and
run this command from the repository root.

```bash
python 6amino_acid_shift/run_analysis.py
```

With the cached archives available and the notebook executed, run the
verifier to check the archive checksums, QC table, ratios, and figures.

```bash
python 6amino_acid_shift/verify_midori.py
```

## Interpretation limit

The sample is uneven across mammalian clades, and species are not
phylogenetically independent. Effect sizes and consistency across paired species
are therefore emphasized over extremely small p-values. A phylogenetic or
genus-balanced sensitivity analysis would be a separate extension.
