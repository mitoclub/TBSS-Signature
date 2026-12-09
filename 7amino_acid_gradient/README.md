# 7. Within-protein positional gradients of six amino-acid categories

## Purpose

Stage 6 compares amino-acid count ratios **between** the ten heavy-strand Major
Arc genes. This stage asks a different question of the same validated
sequences. Does the representation of six amino-acid categories change from the
N-terminus to the C-terminus **inside** each protein? And how consistent is the
direction of that change across genes and taxa?

The separate [topology notebook](topology/TopologyGradients.ipynb) compares
gradients in and outside transmembrane helices, with an intermembrane-only
comparison for COX1, COX2, and COX3. [Methods and outputs](topology/README.md)

| Category | Event `y = 1` | Prespecified expected sign |
|---|---|---|
| Asn | residue N | positive |
| Lys | residue K | positive |
| Gly | residue G | negative |
| Pro | residue P | positive |
| Phe | residue F | negative |
| Leu(TTA/TTG) | residue L encoded by TTA or TTG | negative |

Every other valid residue is `y = 0`. Leucines encoded by CTN are also 0, so
Leu(TTA/TTG) is the unconditional share of TTA/TTG leucines among all valid
positions, not their share among leucines. No amino-acid ratio is calculated,
and the 0.5 continuity correction of stage 6 is not used. The expected signs are
used only in the final comparison. They never select data, orient sequences,
filter estimates, or choose examples.

The stage answers a within-protein question and does not replace the
between-gene results of stage 6. It uses no MutSpec data or weights and needs
no rerun of stages 1-5.

## Input

The only input is the tracked stage-6 QC table
`../6amino_acid_shift/data/derived_midori/midori_gene_sequences.csv.gz`, with
`midori_file_manifest.csv` next to it for provenance (MIDORI2
`GenBank272_2026-06-07`; archive URLs and SHA-256 hashes). A fresh checkout
can run directly from the tracked table. If the table is missing, the notebook
attempts to rebuild it from local archives using the stage-6 backend. See the
[stage-6 instructions](../6amino_acid_shift/README.md#execution-and-verification)
for the archive layout.

The current input holds 1,932 mammalian taxa × 10 genes = 19,320 records.
`TaxID`, read as a string, identifies a taxon. `Species` and the MIDORI organism
name are labels only. Genes, their order, display names, and colours come from
[`../mtdna.py`](../mtdna.py) (`MAJOR_ARC_HEAVY_STRAND`, `canonical_order`,
`DISPLAY_NAMES`, `MAJOR_ARC_GENE_COLORS`). The data keys are `CO1`, `CO2`, `A8`,
`A6`, `CO3`, `ND3`, `ND4L`, `ND4`, `ND5`, and `Cytb`; the figures use the labels
COX1 … CytB. ND1, ND2, and ND6 are not in the stage-6 input.

## Positions

`amino_acid_gradient.py` maps the `L` residues of `computed_translation` to the
first `L` codons of `coding_cds_sequence`. That sequence already starts at the
selected frame, so `codon_start` is not applied again; it is only used to
confirm that the coding sequence equals the raw CDS read from that frame. The
first `L` codons must reproduce the protein under stage 6's `translate_table2`
with the record's `apply_start_rule`, and the paired MIDORI protein must agree.
The genetic code is imported from stage 6, not repeated.

What follows the last sense codon must be one of:

- nothing;
- a complete stop codon (TAA, TAG, AGA, AGG), found in 13,644 records;
- the incomplete stop `T` (4,819 records) or `TA` (857).

The stop codon and the incomplete fragment are never positions. Anything else
makes the record unusable, and so do an internal stop, codons that do not
reproduce the protein, and a mismatch with the paired protein. Such a record
stays in `sequence_qc` with its reason, and its models stay in `model_results`
as not estimable. In the current input every record is usable.

Residues `X` and codons with a non-ACGT base are masked: 118 positions in 83
records. All six categories share the same mask. A masked residue keeps its
index, and nothing is renumbered.

The coordinate of residue `i` (from 1) is `x = (i - 1) / (L - 1)`, where `L` is
the length of the validated protein without the stop, before masking. It runs
from the N-terminus (0) to the C-terminus (1). It is not the DssH proxy of
`mtdna.py` and not a measured single-stranded time.

## Model

For every planned `TaxID × Gene × amino_acid` (1,932 × 10 × 6 = 115,920 models),
the notebook fits

```text
logit P(y = 1 | x) = intercept + beta * x
```

The fit is a `statsmodels` GLM with a Binomial family and logit link. The
design matrix has an explicit column of ones, and the estimate is ordinary
maximum likelihood (IRLS, `maxiter = 100`, `tol = 1e-8`, no penalty or bias
reduction). `beta` is the change in log-odds from the first to the last residue.
A positive value means a rising modelled probability towards the C-terminus.
`expit(intercept + beta * x)` redraws the fitted curve.

`model_results` has one row per planned model, including failed ones, with
these columns: `TaxID`, `Species`, `Gene`, `amino_acid`, `protein_length`,
`n_positions`, `n_excluded_positions`, `n_target`, `n_non_target`, `intercept`,
`beta`, `standard_error`, `p_value`, `ci_low`, `ci_high`, `fit_method`,
`converged`, `n_iterations`, `separation`, `fit_status`, `fit_reason`,
`fit_warnings`, and `eligible_for_aggregation`. `p_value` and the 95 %
interval are ordinary two-sided Wald quantities. They are stored for
diagnostics and never decide inclusion.

## Diagnostic rules and missing values

The rules were fixed before any slope was inspected and do not depend on its
sign or p-value:

| `fit_status` | Rule | Coefficients |
|---|---|---|
| `not_estimable` | fewer than two distinct positions, no target event, no non-target position; or complete / quasi-complete separation along `x`, detected exactly from the data | NaN |
| `fit_failed` | exception, no convergence, non-finite coefficient or covariance, any statsmodels or numerical warning captured during the fit, or a fitted probability numerically 0 or 1 (< 10 machine epsilons) | NaN |
| `rare_events` | a valid MLE from fewer than 5 target (or non-target) positions | kept, not aggregated |
| `estimable` | everything else | kept and aggregated |

With one covariate, the MLE exists only when the target and non-target position
ranges overlap, so separation is checked from the data. `converged == True` is
not enough. statsmodels reports convergence for separated data, for example a
single event at the last residue, while the slope runs to thousands. Missing
estimates are never replaced by zero or by artificial events. In particular,
ATP8 has no glycine in 1,819 of 1,932 records. That means no ordinary slope can
be estimated, not that the gradient is zero.

Current status counts:

| Status | Models |
|---|---:|
| estimable | 91,433 (78.9 %) |
| rare events | 20,876 |
| no target event | 3,547 |
| fitted probability 0 or 1 | 62 |
| complete separation | 2 |

The losses fall on short proteins and rare categories. ATP8 Gly and ND4L Lys
have no eligible slope, and ND4L Pro has one.

## Aggregation

Only eligible slopes are aggregated, whatever their sign or p-value. Positions
of different taxa and genes are never pooled into one regression, and no mean is
weighted by length, event count, or inverse variance.

1. **Individual sequences:** all eligible slopes per category and per
   category × gene.
2. **Within taxon:** `species_summary` holds the unweighted mean and median over
   the taxon's eligible genes, with `n_genes_planned`, `n_genes_estimable`,
   `genes_used`, and `complete_panel`. Gene sets differ between taxa, so these
   are descriptive values over the available genes.
3. **Between taxa:** the distribution of taxon means and, separately, of taxon
   medians, each taxon weighted once.
4. **By gene:** `gene_summary` for every `Gene × amino_acid` across taxa, with
   its actual sample size.

Each summary gives the mean, median, SD, Q1, Q3, IQR, `n_eligible`, and the
shares of `beta > 0`, `< 0`, and `== 0`. Sign shares are over eligible values.
`share_not_eligible` is over the planned combinations of the same level (models,
or taxa for the taxon level). Empty groups keep `n_eligible = 0` and NaN
statistics.

`complete_panel_sensitivity` keeps only taxa with ten eligible models in a
category and repeats the taxon- and gene-level summaries on that subset, so
that genes are compared on the same taxa. A separate table shows what the
five-event rule does by adding the rare-event fits.

## Outputs

The seven result tables live in notebook memory:

- `sequence_qc`
- `model_results`
- `fit_diagnostics`
- `species_summary`
- `gene_summary`
- `amino_acid_summary`
- `complete_panel_sensitivity`

`EXPORT_TABLES = False` in the settings cell. Set it to `True` to write them to
`data/` (`model_results.csv.gz` and six CSV files); `data/` is ignored by Git.
No per-residue table is ever written: positions are built per sequence in
memory.

The figures are saved as 400-dpi PNG and editable PDF in `figures/`:

1. `taxon_slope_distributions`: taxon means (A) and taxon medians (B) per
   category;
2. `slope_summary`: medians with Q1–Q3 (a spread, not a confidence interval) at
   three levels, and the shares of negative and positive slopes;
3. `gene_slope_heatmap`: the mean slope per gene × category on a diverging scale
   centred at 0. Cells without an eligible slope are hatched, and the medians
   are in the table under the figure;
4. `example_taxon_profiles`: per-gene slopes of four reference taxa fixed before
   fitting: *Homo sapiens* 9606, *Mus musculus* 10090, *Bos taurus* 9913, and
   *Monodelphis domestica* 13616;
5. `example_logistic_fits`: fitted curves with binned observed shares and event
   positions for *Homo sapiens* COX1 and CytB, the first and last Major Arc
   genes.

## Current result

- **Direction.** Lys rises towards the C-terminus: median per-sequence slope
  +1.07, and taxon means are positive in 98.9 % of taxa. Asn and Phe fall: −0.53
  and −0.36, with taxon means negative in 94.6 % and 95.2 %. Leu(TTA/TTG) falls
  weakly: −0.19, and the taxon-level IQR includes zero. Gly is near zero per
  sequence (+0.08) and per taxon median (+0.05), although all its taxon means
  are positive. Pro has no stable direction: its taxon means are −0.06 and its
  taxon medians +0.11.
- **Spread.** Per-sequence interquartile ranges are 1.1–1.6 log-odds in every
  category, so both signs are common.
- **Consistency across genes and taxa.** Direction is mostly a property of the
  protein. Within a gene, the median share of taxa that have the gene's
  majority sign is 0.95–1.00 for five categories and 0.67 for Leu(TTA/TTG).
  Between genes, the sign changes for every category. For example, Lys is
  negative in ATP6 and ND4, and Phe is positive in COX1 and COX3.
- **Complete panels.** No taxon has ten eligible Gly or Lys models, and one has
  them for Pro. For Asn, Phe, and Leu(TTA/TTG) the panels hold 46, 173, and 188
  taxa. They keep the signs, but they are small, compositionally selected
  subsets.
- **Expected signs.** Lys, Phe, and Leu(TTA/TTG) match their expected
  direction, Leu(TTA/TTG) only weakly. Asn is opposite. Gly is opposite only
  through its taxon means. Pro is unresolved.

All figures are descriptive summaries of the sampled cohort, not
phylogenetically corrected inference.

## Execution and verification

The stage needs `statsmodels==0.14.6`, pinned in `../requirements.txt`. It was
run with Python 3.14.2 and 3.12.8, with identical output. Run
`AminoAcidGradient.ipynb` once from the repository root or from this
directory, in a fresh kernel with all cells in order. The run takes about two
minutes. Then check it:

```bash
python 7amino_acid_gradient/verify_gradient.py
```

The verifier has no test framework and needs no network or MIDORI2 archives. It
checks:

- the codon rules: TTA/TTG versus other leucine codons, stops, `T`/`TA`, masking
  that keeps coordinates, and frame errors;
- the fit contracts on synthetic data: the explicit intercept and the curve
  rebuilt from two coefficients, known positive and negative slopes, the sign
  flip under `x → 1 - x`, and statuses for no events, separation, and rare
  events;
- every record of the real input, residue by residue, against the stage-6
  counting rule;
- the notebook's own QC and model-table functions on a real subset, and its
  aggregation functions on synthetic slopes with known denominators, equal
  taxon weights, and gene coverage;
- the saved notebook (executed in order, no error or stderr output, contract
  lines matching the current input, the pinned statsmodels version) and the
  five figures as PNG and PDF.

It does not test whether any slope has the expected sign.

## Interpretation limits

- Taxa share ancestry and the cohort covers mammalian orders unevenly.
- The ten genes of one taxon are dependent.
- ATP8/ATP6 and ND4L/ND4 overlap, so the same nucleotides sit at opposite ends
  of `x` in two proteins.
- Rare events remove most slopes of short proteins for some categories.
- Neighbouring residues are not independent, so the GLM standard errors,
  p-values, and intervals assume a working independence that probably
  understates the uncertainty.
- Sign agreement and shares of taxa are descriptive, not counts of independent
  evolutionary confirmations.
- Composition inside a protein also follows its structure and function, and a
  gradient along `x` does not by itself show an effect of the single-stranded
  state of mtDNA.

Notebook section 7 proposes the next step without implementing it. That step is
a joint residue-level model with phylogenetic and gene-level random effects,
propagated slope uncertainty, aligned positions and structural covariates, and
one multiplicity rule for the six hypotheses. The section also lists the data
it needs.
