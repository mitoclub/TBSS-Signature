# MIDORI2 mammalian mitochondrial cohort

Build a shared, paired CDS and protein table for the ten Major Arc genes.
These are H-template genes with L-coding CDS.
The tracked table is the input to the [between-gene analysis](../between_genes/README.md),
[within-protein gradients](../within_proteins/README.md) and
[synonymous codon analysis](../synonymous_codons/README.md).

## Sources and cohort

The cache uses MIDORI2 `GenBank272_2026-06-07` (`GB272`) and contains one
`UNIQ_NUC` plus one `TOTAL_AA` archive for each of the ten genes: 20 archives in
total. The large archives live in `cache/`, are excluded from Git, and are
not replaced automatically. Their official URLs, sizes, SHA-256 hashes, and
scan counts are stored in [`data/midori_file_manifest.csv`](data/midori_file_manifest.csv).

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

The project sets `coding_strand = 1` during export to mark sequences stored
in forward 5′→3′ CDS orientation. The value also applies to records whose
source coordinates descend. For genomic mapping, use the accession and
feature coordinates to resolve assembly orientation. The H/L designation
identifies the physical mitochondrial strands.

## Build and verify

The tracked table supports offline analysis. To rebuild it, place the 20 FASTA
archives listed in the manifest in `cache/` and run from the repository root.

```bash
python sequence_composition/cohort/run_analysis.py
python sequence_composition/cohort/verify_midori.py
```

The verifier checks the table, ratios and saved between-gene figures. It also checks
archive sizes and SHA-256 hashes when the local cache is present.

## Outputs

- [Paired CDS/protein cohort](data/midori_gene_sequences.csv.gz)
- [Archive manifest](data/midori_file_manifest.csv)
