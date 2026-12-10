# Synonymous codon endings within genes

For each mitochondrial gene and amino acid, test whether A among synonymous
A/G endings or C among synonymous C/T endings increases from the first to
the last third of the L-coding CDS. Run [SynonymousCodonEndings.ipynb](SynonymousCodonEndings.ipynb).
It uses the ten Major Arc genes in the tracked [MIDORI2 CDS/protein cohort](../cohort/data/midori_gene_sequences.csv.gz).

## Comparison

The pair must share its first two bases and encode the same amino acid under
vertebrate mitochondrial translation table 2. This includes twofold pairs,
such as `TTC/TTT` for Phe and `AAA/AAG` for Lys. The rule yields 15 amino
acids for C/T and 13 for A/G. Leu A/G combines the `CT` and `TT` pairs, and
Ser C/T combines the `AG` and `TC` pairs. Their shares can vary with the mix
of these prefixes. [NCBI translation table 2](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi#SG2)

Count codons in L-coding CDS orientation using thirds defined by the full
protein length. Exclude the first codon because initiation constrains its
identity. Each matched taxon has at least three codons from the
indicated pair in each third. Average the within-taxon change in `A/(A+G)` or
`C/(C+T)` in percentage points, weighting taxa equally. A and C are the
target bases for L-strand G→A and T→C, corresponding to H-strand C→T and
A→G, respectively. The exploratory two-sided paired t-test requires at
least 30 matched taxa and variable
differences. Holm correction covers all eligible tests. The table reports
unadjusted 95% intervals and Holm-adjusted p-values. The tests treat taxa as
independent. The two windows represent sequence composition at different
positions. Reconstructed substitutions are analyzed separately in the
[within-gene substitution pilot](../../mutation_spectra/positional_analysis/README.md#within-gene-pilot).

## Results

| Ending | Comparisons tested | Increase | Decrease |
| --- | ---: | ---: | ---: |
| A among A/G | 79 | 18 | 14 |
| C among C/T | 90 | 29 | 16 |

Increases and decreases have Holm-adjusted p < 0.05. In COX1, mean C share
fell by 2.56 pp for Phe and rose by 16.46 pp for Gly. In CytB, mean A share
rose by 2.37 pp for Gly and fell by 3.05 pp for Met. Both panels show
amino-acid-specific shifts, including changes in either direction.

Earlier outputs used the complementary fractions G/(A+G) and T/(C+T).
The new scale reverses the sign of each change and maps its confidence
interval from `[lower, upper]` to `[−upper, −lower]`. Two-sided p-values and
Holm adjustment are preserved.

## Overlap sensitivity

In a separate check, keep starts excluded in both runs. Restrict to 1,704
taxa with a single accession version for the ten genes. Mask positions
whose third base overlaps ATP8/ATP6 or ND4L/ND4 in the same accession.
The previous estimates are expressed on the current A and C scales below.

| Comparison | Before masking | After masking |
| --- | ---: | ---: |
| ATP8 Leu A/G | −16.16 pp, 407 taxa | 0 eligible taxa |
| ATP6 Thr C/T | −3.62 pp, 625 taxa | +1.83 pp, same 625 taxa |
| ATP6 Ser C/T | +15.69 pp, 603 taxa | +7.67 pp, same 603 taxa |

The ATP6 Thr change is descriptive. Both estimates have Holm-adjusted
p > 0.05 in this sensitivity check.

## Outputs

| Output | Contents |
| --- | --- |
| [Counts by third](results/counts_by_third.csv) | Target and other ending counts summed over all taxa before filtering for matched comparisons |
| [Paired composition](results/paired_composition.csv) | Target CDS base, corresponding H-strand hypothesis, paired sample sizes, endpoint shares, changes, intervals and tests |
| [Codon-ending changes](figures/codon_ending_changes.png) | A- and C-ending changes with matched sample sizes and a marker for adjusted p < 0.05 |
