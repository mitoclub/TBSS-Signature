# TBSS-Signature

This repository studies how mammalian mitochondrial mutation spectra and
sequence composition vary across genes and positions. It has two workflows
with independent inputs.

```text
mutation_spectra/           # Reconstructed substitutions from NeMu
├── inputs_and_coverage/    # Source tables and overlap of sampled species
├── gene_comparison/        # Paired SBS12 comparison of COX1 and CytB
├── positional_analysis/    # Major Arc contrasts and a within-gene pilot
└── sequence_context/       # Trinucleotide contexts (SBS192)
    └── signatures/         # Optional COSMIC assignment

sequence_composition/      # Modern mitochondrial CDS and proteins from MIDORI2
├── cohort/                 # Shared, validated CDS and protein pairs
├── between_genes/          # Amino-acid ratios across genes
├── within_proteins/        # Amino-acid gradients along proteins
│   └── topology/           # Optional comparison by membrane region
└── synonymous_codons/      # Codon endings in the first and last gene thirds
```

## Start from a fresh checkout

From the repository root, create a Python 3.12 environment with
`python -m venv .venv`. Activate it with `source .venv/bin/activate` on macOS
or Linux, or `.\.venv\Scripts\Activate.ps1` in Windows PowerShell. Then run:

```bash
python -m pip install -r requirements.txt jupyterlab
python -m jupyterlab
```

Open the notebook for your question and select **Run All**. Each workflow
lists its saved results and any separate commands for rebuilding an input.

## Reconstructed mutation spectra

The tracked [NeMu source tables](mutation_spectra/inputs_and_coverage/source_data/)
contain the SBS12 and SBS192 profiles and the event and opportunity tables.
The gene comparison, positional analysis and context analysis each match
species from their own source profiles. The coverage notebook describes
which species can be compared.

| Analysis | Data and entry point | Saved results |
| --- | --- | --- |
| [Inputs and species coverage](mutation_spectra/inputs_and_coverage/README.md) | Source tables → [InspectSBS12.ipynb](mutation_spectra/inputs_and_coverage/InspectSBS12.ipynb), [CommonSpeciesStatistics.ipynb](mutation_spectra/inputs_and_coverage/CommonSpeciesStatistics.ipynb) and `python mutation_spectra/inputs_and_coverage/count_common_species.py` | [Cohort tables](mutation_spectra/inputs_and_coverage/results/) and [overlap figure](mutation_spectra/inputs_and_coverage/figures/) |
| [Gene comparison](mutation_spectra/gene_comparison/README.md) | SBS12 → [CompareTGenes.ipynb](mutation_spectra/gene_comparison/CompareTGenes.ipynb) | [Tables](mutation_spectra/gene_comparison/results/) and [figures](mutation_spectra/gene_comparison/figures/) |
| [Positional analysis](mutation_spectra/positional_analysis/README.md) | SBS12 → [TSSSMutationGradient.ipynb](mutation_spectra/positional_analysis/TSSSMutationGradient.ipynb) | [Tables](mutation_spectra/positional_analysis/results/) and [figures](mutation_spectra/positional_analysis/figures/) |
| [Within-gene pilot](mutation_spectra/positional_analysis/README.md#within-gene-pilot) | Saved positional cohort and NeMu event weights → `python mutation_spectra/positional_analysis/within_gene_pilot.py` | [Window and effect tables](mutation_spectra/positional_analysis/results/) and [pilot figure](mutation_spectra/positional_analysis/figures/within_gene_pilot.png) |
| [Sequence context](mutation_spectra/sequence_context/README.md) | SBS192 → [Context192MatchedGenes.ipynb](mutation_spectra/sequence_context/Context192MatchedGenes.ipynb) | [Tables](mutation_spectra/sequence_context/results/) and [figures](mutation_spectra/sequence_context/figures/) |
| [COSMIC assignment](mutation_spectra/sequence_context/signatures/README.md) | Saved fits → [SignatureAnalysis.ipynb](mutation_spectra/sequence_context/signatures/SignatureAnalysis.ipynb). Refit from the matched SBS192 export with the documented Python and R workflow | [Tables](mutation_spectra/sequence_context/signatures/results/) and [figures](mutation_spectra/sequence_context/signatures/figures/) |

From the root, run `python verify_cohorts.py` to check the saved matched
cohorts, profile sizes and position metadata. Earlier gene-comparison
results are preserved in [legacy_mammalia](mutation_spectra/gene_comparison/legacy_mammalia/README.md).

## Mitochondrial sequence composition

All three main notebooks read the same tracked
[QC-passing CDS and protein pairs](sequence_composition/cohort/data/midori_gene_sequences.csv.gz)
from MIDORI2 `GenBank272_2026-06-07` (GB272). Each notebook runs directly from
this table. The [cohort guide](sequence_composition/cohort/README.md) explains
how to obtain the archives and rebuild the table.

| Analysis | Entry point | Saved results |
| --- | --- | --- |
| [Amino-acid ratios between genes](sequence_composition/between_genes/README.md) | [AminoAcidShift.ipynb](sequence_composition/between_genes/AminoAcidShift.ipynb) | Notebook tables and [figures](sequence_composition/between_genes/figures/) |
| [Amino-acid gradients within proteins](sequence_composition/within_proteins/README.md) | [AminoAcidGradient.ipynb](sequence_composition/within_proteins/AminoAcidGradient.ipynb) | Notebook tables, [figures](sequence_composition/within_proteins/figures/) and optional table export |
| [Membrane topology](sequence_composition/within_proteins/topology/README.md) | [TopologyGradients.ipynb](sequence_composition/within_proteins/topology/TopologyGradients.ipynb), using the saved human reference and shared model code | [Tables](sequence_composition/within_proteins/topology/results/) and [figures](sequence_composition/within_proteins/topology/figures/) |
| [Synonymous codon endings](sequence_composition/synonymous_codons/README.md) | [SynonymousCodonEndings.ipynb](sequence_composition/synonymous_codons/SynonymousCodonEndings.ipynb) | [Tables](sequence_composition/synonymous_codons/results/) and [figures](sequence_composition/synonymous_codons/figures/) |

Run `python sequence_composition/within_proteins/verify_gradient.py` from the
root to check residue coordinates, model diagnostics and summaries.

## Strand conventions and coordinate scales

H and L denote the physical heavy and light strands. In the genes analysed
here, H is the transcription template (**H-template**) and the CDS is written
5′→3′ in the **L-coding** orientation. The NeMu source labels follow the CDS.
The spectrum analyses convert those labels once to **H-strand notation**.
COSMIC uses C/T-centred SBS96 labels after selecting components in H-strand
notation. The MIDORI2 analyses count codons in L-coding CDS orientation.

H-strand C→T corresponds to L-strand G→A and the CDS target share A/(A+G).
H-strand A→G corresponds to L-strand T→C and the CDS target share C/(C+T).
Both shares describe codon composition. [NeMu methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11223800/) ·
[Strand correspondence](https://pmc.ncbi.nlm.nih.gov/articles/PMC8565317/)

The positional and context analyses use
`2 × (gene midpoint − 5730) / 16569` as a reference-based proxy for the time
the H-strand spends single-stranded. The coordinates come from the human
rCRS (NC_012920.1). The linear scale applies downstream of OriL and can exceed
one. Protein positions use `(i − 1) / (L − 1)`, where `L` is the validated
protein length before masking.

Pairing gives each comparison the same set of species across genes. Species
share ancestry, and different genes also differ in composition, selection
and structure. See each analysis guide for its interpretation and limits.

Shared definitions and functions are in [mtdna.py](mtdna.py),
[spectra.py](spectra.py), [analysis_stats.py](analysis_stats.py) and
[analysis_plots.py](analysis_plots.py).
