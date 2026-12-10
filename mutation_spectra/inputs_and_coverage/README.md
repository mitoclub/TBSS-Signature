# Mutation-spectrum inputs and species coverage

## Question

Which mammalian species have usable NeMu mutation spectra for the same
mitochondrial genes? The current input gives 104 common species for
`CO1 + Cytb` and 52 for `CO1 + CO3 + Cytb`.

## Inputs

The supplied [source tables](source_data/) are read-only inputs for the
mutation-spectrum branch.

NeMu writes substitution labels in L-coding orientation for these H-template
genes. The inspection notebook converts the raw labels once to H-strand
notation. Coverage uses the source labels to check profile completeness.

- [SBS12](source_data/MutSpecVertebrates12.csv.gz) provides the 12-component
  spectra for coverage, [gene comparison](../gene_comparison/README.md) and
  [positional analysis](../positional_analysis/README.md)
- [SBS192](source_data/MutSpecVertebrates192.csv.gz) provides the
  192-component spectra for [sequence context](../sequence_context/README.md)
- [Observed mutations](source_data/obs_muts.csv), [expected opportunities](source_data/expected.csv),
  [expected context frequencies](source_data/exp_cxt_freqs.csv) and
  [sample metadata](source_data/info.csv) support analyses in this branch

The source `Class` values are `Actinopteri`, `Amphibia`, `Aves`,
`Lepidosauria` and `Mammalia`. The current analyses select `Mammalia`.
A usable SBS12 profile has one row for each of the 12 substitution
categories, finite non-negative weights and a profile sum of one. Matching
uses the source gene and species labels without taxonomic synonym resolution.

## Run

Open [InspectSBS12.ipynb](InspectSBS12.ipynb) for exploratory input checks or
[CommonSpeciesStatistics.ipynb](CommonSpeciesStatistics.ipynb) for counts and
the coverage figure. Both notebooks work from this folder or the
repository root. Run the exporter and verifier from the root to regenerate
and check the saved tables.

```bash
python mutation_spectra/inputs_and_coverage/count_common_species.py
python verify_cohorts.py
```

The exporter defaults to `Mammalia`. Use `--taxonomic-class` to select
another source class. Use `--max-combination-size`, `--input` and
`--output-dir` to set the largest combination and the input or output paths.

## Results

- [Per-gene counts](results/gene_species_counts.csv) report usable species profiles
- [Combination counts](results/species_intersection_counts.csv) report
  intersections, unions and Jaccard indices
- [Intersection members](results/species_intersection_members.csv) identify
  each species and its source class
- [Coverage figure](figures/pairwise_common_species_counts.png) shows pairwise
  intersection sizes

Intersections are inclusive. A species shared by four genes contributes to
each corresponding pair and triple. Counts describe data availability, and
the genes may have additional sequences without usable mutation spectra.
The [gene comparison](../gene_comparison/README.md),
[positional analysis](../positional_analysis/README.md) and
[sequence-context analysis](../sequence_context/README.md) each construct
their matched cohorts from the respective source table.
