# Synonymous codon endings within genes

For each mitochondrial gene and amino acid, test whether the share of T among
synonymous C/T codons or G among synonymous A/G codons changes from the first
to the last third. Run all cells in [SynonymousCodonEndings.ipynb](SynonymousCodonEndings.ipynb).
It uses the ten Major Arc genes in the tracked [MIDORI2 CDS/protein cohort](../cohort/data/midori_gene_sequences.csv.gz).

## Comparison

The pair must share its first two bases and encode the same amino acid under
vertebrate mitochondrial translation table 2. This includes twofold pairs,
such as `TTC/TTT` for Phe and `AAA/AAG` for Lys. The rule yields 15 amino
acids for C/T and 13 for A/G. Leu A/G combines the `CT` and `TT` pairs, and
Ser C/T combines the `AG` and `TC` pairs. Their shares can vary with the mix
of these prefixes. [NCBI translation table 2](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi#SG2)

Count codons in CDS coding orientation using thirds defined by the full
protein length. Exclude the first codon because initiation constrains its
identity. Each matched taxon has at least three codons from the
indicated pair in each third. Average the within-taxon change in `T/(C+T)` or
`G/(A+G)` in percentage points, weighting taxa equally. The exploratory
two-sided paired t-test requires at least 30 matched taxa and variable
differences. Holm correction covers all eligible tests. The table reports
unadjusted 95% intervals and Holm-adjusted p-values. The tests treat taxa as
independent. The two windows represent sequence composition at different
positions. Reconstructed substitutions are analyzed separately in the
[within-gene substitution pilot](../../mutation_spectra/positional_analysis/README.md#within-gene-pilot).

## Results

| Ending | Comparisons tested | Increase | Decrease |
| --- | ---: | ---: | ---: |
| T among C/T | 90 | 16 | 29 |
| G among A/G | 79 | 14 | 18 |

Increases and decreases have Holm-adjusted p < 0.05. In COX1, mean T share
rose from 43.84% to 46.41% for Phe and fell from 53.61% to 37.15% for Gly.
Excluding the start codon reversed the Met A/G result in CytB, from
−11.58 to +3.05 percentage points. The updated G shares are 9.56% and 12.62%
in the first and last thirds across 1,772 matched taxa. Met also switched
from decrease to increase in COX2 and ATP6. C/T effect estimates and
classifications stayed the same after the joint Holm correction.

## Overlap sensitivity

In a separate check, keep starts excluded in both runs. Restrict to 1,704
taxa with a single accession version for the ten genes. Mask positions
whose third base overlaps ATP8/ATP6 or ND4L/ND4 in the same accession.

| Comparison | Before masking | After masking |
| --- | ---: | ---: |
| ATP8 Leu A/G | +16.16 pp, 407 taxa | 0 eligible taxa |
| ATP6 Thr C/T | +3.62 pp, 625 taxa | −1.83 pp, same 625 taxa |
| ATP6 Ser C/T | −15.69 pp, 603 taxa | −7.67 pp, same 603 taxa |

The ATP6 Thr change is descriptive. Both estimates have Holm-adjusted
p > 0.05 in this sensitivity check.

## Outputs

| Output | Contents |
| --- | --- |
| [Counts by third](results/counts_by_third.csv) | Source and target codon counts summed over all taxa, before filtering for matched comparisons |
| [Paired composition](results/paired_composition.csv) | Eligible codon pairs, matched taxon counts, median denominators, endpoint shares, changes, intervals and tests |
| [Codon-ending changes](figures/codon_ending_changes.png) | T- and G-ending changes by gene and amino acid, with the matched sample size and a marker for adjusted p < 0.05 |
