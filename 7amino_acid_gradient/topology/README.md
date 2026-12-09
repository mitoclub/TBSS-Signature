# Amino-acid gradients by membrane topology

Do residues inside transmembrane helices show a different N-to-C gradient
from residues outside helices of the same protein?

## Reproduce

Open [TopologyGradients.ipynb](TopologyGradients.ipynb) and select **Run All**
with the [project dependencies](../../requirements.txt). The saved outputs are
visible when opening the notebook. A full run uses the two inputs below and
regenerates the files in `results/`.

## Data sources

| Input | Source | Used for |
|---|---|---|
| [Mammalian CDS and protein pairs](../../6amino_acid_shift/data/derived_midori/midori_gene_sequences.csv.gz) | MIDORI2 `GenBank272_2026-06-07`. [Archive URLs and hashes](../../6amino_acid_shift/data/derived_midori/midori_file_manifest.csv). [Cohort extraction code and QC](../../6amino_acid_shift/README.md#midori2-input-and-cohort) | Residue positions and amino-acid occurrences in 1,932 taxa × 10 genes |
| [Human topologies](reference.json) | Reviewed UniProtKB records, release `2026_04`. The notebook includes the public API download and feature extraction code | Helix boundaries for ten genes and membrane-side annotations for COX1, COX2 and COX3 |

The saved inputs support offline runs. Set `REFRESH_UNIPROT = True` in the
[optional download cell](TopologyGradients.ipynb#optional-download-and-compare-uniprotkb-records)
to compare the current UniProtKB records with the saved snapshot.
The comparison reports changes in downloaded fields and leaves the saved
input in place for reproducing this analysis.

## Topology and models

- The reference records contain reviewed human UniProtKB sequences and
  inclusive, 1-based intervals from release `2026_04`. Each record lists its
  accession, entry version and feature evidence. UniProtKB data are available
  under [CC BY 4.0](https://www.uniprot.org/help/license).
- The main comparison uses annotated transmembrane helices and all aligned
  residues outside them. The narrower comparison uses helices versus explicitly
  annotated intermembrane-space (IMS) segments in COX1, COX2 and COX3. These
  three records also annotate the matrix-facing segments, which are excluded
  from the IMS comparison. [Human complex IV structure](https://www.nature.com/articles/s41422-018-0071-1)
- A global protein alignment transfers the labels (BLOSUM62, gap opening −11,
  extension −1, first optimal alignment). The pilot requires ≥80% of each
  sequence aligned to the other and ≥50% identity among those aligned pairs.
  Insertions without a paired reference residue and ambiguous codons are
  excluded. The original protein coordinates are kept.
- For each taxon, gene, amino-acid category and region, the stage-7 logistic
  model fits occurrence against `x = (i − 1) / (L − 1)`. It requires at least
  five target and five other residues. Positive β means increasing log-odds
  towards the C-terminus. Each region can span several helices or loops.
- A paired difference `β_TM − β_other` uses only taxa with both slopes for
  the same gene and category. The figure shows medians across matched taxa.
  Tables also report the marginal medians using all eligible fits and the
  interquartile range of the within-taxon differences.

## Outputs

| File | Contents |
|---|---|
| [topology_gradients.png](results/topology_gradients.png) and [PDF](results/topology_gradients.pdf) | Matched medians and pair counts for the ten-gene comparison |
| [intermembrane_gradients.png](results/intermembrane_gradients.png) and [PDF](results/intermembrane_gradients.pdf) | The same summaries for transmembrane helices versus IMS in COX1, COX2 and COX3 |
| [gradient_summary.csv](results/gradient_summary.csv) | Both comparisons, including marginal and matched counts, by gene and amino acid |
| [sequence_coverage.csv](results/sequence_coverage.csv) | Alignment minima and unmapped residue counts before filtering, and median residue counts and `x` spans after filtering |
| [fit_counts.csv](results/fit_counts.csv) | Counts by gene, amino acid, region and fit outcome |

## Pilot result

- **TM vs outside.** Both slopes were available for 36,622 of 115,920 planned
  pairs across 30 of 60 gene–category groups. In COX1, phenylalanine had median
  slopes of +1.12 in helices and −1.62 outside them (1,932 paired taxa).
- **TM vs IMS.** Both slopes were available for 4,505 of 34,776 planned pairs.
  In COX1, glycine had medians of −0.05 in helices and −2.99 in IMS (1,932
  paired taxa). COX1 proline also had 1,932 pairs. COX3 had just 14 pairs
  across all six categories, and lysine had zero IMS pairs across all three
  genes.
- The identity filter retained 470 of 1,932 ATP8 sequences. ATP8 yielded zero
  eligible paired slopes at both the main identity cutoff and an ATP8-only
  check with the identity cutoff removed. Most missing slopes across genes
  followed from too few target residues in one of the classes.

A slope is scaled to one full-protein unit of `x`. The regions can cover
different parts of that axis, and results reflect positions across segments
of a given class. Inference is descriptive. Species share ancestry and the
paired estimates represent sequences where the target is common enough in
both regions.
