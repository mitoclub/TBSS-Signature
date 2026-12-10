# COSMIC signature assignment

This analysis fits COSMIC v3.3 SBS96 signatures to three mean mitochondrial
gene spectra from the [context analysis](../README.md). The input is the
[matched SBS192 table](../results/matched_192_spectra_CO1_CO3_Cytb.csv.gz),
which contains spectra in H-strand notation for COX1, COX3, and CytB in
the same 52 mammalian species.

Branches select substitutions in H-strand notation before conversion to
C/T-centred SBS96 labels. The SBS96 channels use this canonical notation.

## Inspect the saved results

Run [SignatureAnalysis.ipynb](SignatureAnalysis.ipynb) in the main repository
Python environment. It reads the tracked activity tables in [`results/`](results/),
converts activities to within-sample fractions, and compares tools using
cosine similarity and total variation distance. It saves
`tool_activity_fractions.csv`, `tool_concordance.csv`, and the PNG and PDF
versions of `signature_activities_by_gene` under [`figures/`](figures/).
The notebook prefers the `uniform_top6` mSigAct fit when available.

## Refit both tools

Start in `mutation_spectra/sequence_context/signatures/`. Use a separate Python 3.12 environment
for the [SigProfilerAssignment dependencies](requirements.txt). Create it
with `python -m venv .venv`, then activate it with `source .venv/bin/activate`
on Linux or macOS, or `.\.venv\Scripts\Activate.ps1` in Windows PowerShell.
Install R and put `Rscript` on `PATH` before running the following commands.

```bash
python -m pip install -r requirements.txt
Rscript install_r_dependencies.R
python run_all.py --force
```

The R installer uses a stage-local `.Rlib/` and installs mSigAct from
`v3.0.1-branch`. The runner calls the two scripts in order. To run them
separately, use `python 1_run_sigprofiler.py` followed by
`python 2_run_msigact.py --force`. The first step only needs Python.
`--force` recomputes mSigAct even when the checkout already contains its
result files. After refitting, rerun the report notebook.

To assemble the mSigAct input from the three prepared branch matrices,
run `Rscript run_msigact.R --prepare-only`. This uses base R and writes
`input/samples_mSigAct.txt`. The Python runner uses the same preparation
step when it reuses saved mSigAct fits.

## How the inputs and fits are constructed

1. Average the 192-component profiles for each gene with equal weight per
   species. Combine complementary contexts in the C/T-centred SBS96
   convention. Keep the high-transition (`C>T`, `A>G`), low-transition
   (`G>A`, `T>C`), and positive high-minus-low components in separate variants.
2. Build each variant with and without transversions. Rescale the weights
   using the [GRCh37 triplet counts](reference/triplet_counts_GRCh37_upper.json)
   and the coefficient `6.6 × 10⁻⁵`, then round to integer inputs. Three genes,
   three variants, and two spectrum types give 18 samples per tool.
3. Run SigProfilerAssignment on the three variant matrices and save
   activities, fit quality, and signature-presence priors. mSigAct consumes
   the same prepared spectra and fits three modes. `uniform` uses uniform
   priors over the allowed signatures, `sigprofiler_priors` takes priors from
   the first tool, and `uniform_top6` uses empirical priors estimated from
   the uniform fit and restricts the candidate set to up to six signatures.

The [SigProfiler metadata](results/sigprofiler_run_metadata.json) records the
version, fit settings, and excluded signature groups. See
[`run_msigact.R`](run_msigact.R) for its signature exclusion list and
[mSigAct metadata](results/msigact_run_metadata.csv) for package versions.
The scripts rebuild `input/` and `work/`. The fitted activities, quality
tables, and figures are tracked for review.

The assignments compare mitochondrial spectra to a human cancer reference
on the GRCh37 scale. Treat them as descriptive matches to reference
signatures. Agreement between tools also depends on the priors, allowed
signatures, and spectrum transformations.
