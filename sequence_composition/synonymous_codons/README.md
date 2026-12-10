# Synonymous codon endings within genes

Run all cells in [SynonymousCodonEndings.ipynb](SynonymousCodonEndings.ipynb)
from this directory or the repository root. The input is the shared
[MIDORI2 cohort](../cohort/data/midori_gene_sequences.csv.gz) of 1,932
mammalian taxa and ten Major Arc genes.

The notebook counts **A/(A+G)** and **C/(C+T)** in L-coding CDS orientation.
These shares track the targets of L-strand G→A and T→C, corresponding to
H-strand C→T and A→G. Each comparison uses the same first two bases and
the same amino acid under [vertebrate mitochondrial code 2](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi#SG2).
Leu CT and TT are separate, as are Ser AG and TC. The fourfold subset
contains ACN, CCN, CGN, CTN, GCN, GGN, GTN and TCN.

## Comparisons

- **First and last thirds.** Validate the CDS against its paired protein,
  keep the boundaries defined by full coding length and exclude the initiation
  codon. Require at least three eligible codons in each third for a taxon.
  Compare the paired shares in percentage points with a two-sided t-test
  across at least 30 matched taxa with variable differences.
- **Continuous position at fourfold sites.** Fit a binomial logistic model
  per taxon, gene, fourfold family and ending comparison. The target ending A or C is coded
  as 1, and its alternative as 0. Scale the original codon index so that
  initiation is 0 and the terminal codon slot is 1, including incomplete
  genomic stops. Keep these coordinates after masking start, stop and other
  ineligible codons.
  Require at least five of each ending and use the same fitting and numerical
  criteria as the [within-protein analysis](../within_proteins/README.md).
  Separated or unreliable fits are excluded and counted by reason. Average
  slopes with equal taxon weights. Use a two-sided t-test across at least 30
  eligible taxa with variable slopes. OR is exp(mean slope), the geometric
  mean of taxon odds ratios from position 0 to 1. Confidence intervals are
  95% and unadjusted.
- **Pooled fourfold estimates.** Calculate each family's effect separately,
  then average available effects within each taxon for a given gene and
  ending comparison. The all-genes estimate averages eligible gene–family
  effects within each taxon. Taxa receive equal weight in both summaries.
  Eligibility can differ across taxa, genes and methods.

For the thirds analysis, Holm corrects all eligible gene–family–ending tests
jointly and the fourfold table reuses the corresponding adjusted p-values.
For the continuous analysis, Holm covers the eligible fourfold family tests.
Pooled fourfold rows have their own Holm family, across genes and endings,
including the two all-genes estimates. Positive effects indicate a higher
share of the target ending toward the end of the CDS.

## Outputs

| Output | Contents |
| --- | --- |
| [Counts by third](results/counts_by_third.csv) | Raw ending counts by gene and family before matched-taxon filtering |
| [Paired thirds](results/paired_composition.csv) · [Fourfold thirds](results/fourfold_composition.csv) | Endpoint shares, paired changes, confidence intervals and tests |
| [Fourfold logistic estimates](results/fourfold_logistic_gradients.csv) | Mean slopes, OR, confidence intervals and tests |
| [Model diagnostics](results/logistic_diagnostics.csv) · [Profiles](results/logistic_profiles.csv) | Taxon counts by fit outcome and mean predicted composition |
| [Thirds heatmap](figures/codon_ending_changes.png) · [Fourfold thirds heatmap](figures/fourfold_ending_changes.png) | Last minus first, in percentage points |
| [Fourfold slope heatmap](figures/fourfold_logistic_gradients.png) | Mean log odds ratio for a full CDS |
| [A/G curves](figures/logistic_profiles_a.png) · [C/T curves](figures/logistic_profiles_c.png) | Mean taxon predictions at fourfold sites across normalized positions |

Figures are available as PNG and PDF. Curve endpoints can extend beyond
the observed positions for a given family. The curves describe mean
probabilities, while the slope heatmaps summarize taxon log odds ratios.

## Main results

- **Splitting families changes some conclusions.** In CytB, the former
  pooled Ser C/T share rose by 3.03 pp. The TC family now shows a 4.16 pp
  decrease, and the AG family has no taxon meeting the threshold in both
  thirds. The former ATP8 Leu A/G decrease is no longer testable in either
  family under the same inclusion rule.
- **The fourfold thirds analysis supports both expected directions on
  average.** The all-genes estimates are +0.71 pp for A/G and +0.70 pp
  for C/T. COX1 Gly GGN has a +16.46 pp C/T difference. ATP8 Thr ACN
  shows a −27.83 pp A/G difference among 66 matched taxa.
- **The continuous fourfold gradient is clearer for A/G.** The all-genes
  OR is 1.27 for A/G (95% CI 1.18–1.36, Holm p = 1.8 × 10⁻⁹) and
  1.00 for C/T (95% CI 0.98–1.03, Holm p = 1.00). C/T still rises in
  COX1 Gly GGN (OR 3.38) and falls in COX3 Thr ACN (OR 0.31).
  Restricting Holm to the 61 fourfold family tests changes one classification.
  CytB Gly GGN A/G now meets the 0.05 cutoff (Holm p = 0.039).

## Interpretation limits

The data describe extant sequence composition. An increase can agree with
the direction predicted by the strand hypothesis. Estimating mutation
frequencies requires reconstructed or observed events and denominators for
the mutable sites. The models treat taxa as independent even though they
share ancestry. Sparse endings and short genes can leave few eligible fits.
Within-gene position can also reflect sequence context, functional constraints
and codon use. The primary analysis retains overlapping CDS sites.

Of 309,120 planned fourfold fits, 141,098 (45.6%) had both endings but
fewer than five of one ending. Another 125,723 (40.7%) had one or no
ending. A conditional logistic model stratified by taxon could estimate
a common within-taxon slope for each gene, family and ending comparison.
It would use strata with both endings even when one has fewer than five
observations. Its common slope would have a different interpretation from
the current mean of individual slopes.
[Conditional logistic regression](https://pmc.ncbi.nlm.nih.gov/articles/PMC4416185/)
