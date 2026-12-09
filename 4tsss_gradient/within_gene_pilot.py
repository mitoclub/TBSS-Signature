"""Compare transition shares across windows of matched mammalian alignments"""

from pathlib import Path
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

STAGE = Path(__file__).resolve().parent
ROOT = STAGE.parent
SOURCE = ROOT / "1init_data/data"
for directory in (ROOT, ROOT / "3compare_t_genes", ROOT / "6amino_acid_shift"):
    sys.path.insert(0, str(directory))

from amino_acid_shift import TABLE2
from analysis_plots import AMINO_ACID_PLOT_STYLE
from analysis_stats import bootstrap_estimates
from mtdna import DISPLAY_NAMES, canonical_order
from mutation_comparison import SBS12_ORDER, orient_substitutions_to_heavy_strand


GENES = canonical_order(("CO1", "CO3", "Cytb"))
COMPLEMENTARY_PAIRS = {"C>T": ("G>A",), "A>G": ("T>C",)}
SAME_BASE_COMPARISONS = {"C>T": ("C>A", "C>G"), "A>G": ("A>C", "A>T")}
COHORT_KEYS = ["Species", "Gene"]
PROFILE_KEYS = [*COHORT_KEYS, "Window"]
N_BOOTSTRAP = 5_000
RANDOM_SEED = 20261130


if __name__ == "__main__":
    cohort = pd.read_csv(STAGE / "data/matched_species_CO1_CO3_Cytb.csv")
    if set(cohort["Class"]) != {"Mammalia"} or cohort["Species"].duplicated().any():
        raise ValueError("Expected one row per matched mammalian species")
    species = sorted(cohort["Species"])
    cohort_index = pd.MultiIndex.from_product([species, GENES], names=COHORT_KEYS)

    lengths = pd.read_csv(
        SOURCE / "expected.csv", usecols=["species", "gene", "class", "msa_ncols"]
    ).rename(columns={"species": "Species", "gene": "Gene"})
    lengths = lengths.loc[
        lengths["class"].eq("Mammalia") & lengths["Gene"].isin(GENES)
        & lengths["Species"].isin(species)
    ].set_index(COHORT_KEYS)["msa_ncols"]
    if not lengths.index.is_unique or set(lengths.index) != set(cohort_index):
        raise ValueError("Expected one alignment length per cohort species and gene")
    if lengths.isna().any() or lengths.le(0).any() or lengths.mod(3).ne(0).any():
        raise ValueError("Alignment lengths must be positive multiples of three")

    metadata = pd.read_csv(SOURCE / "info.csv", usecols=["species", "gene", "taxa"])
    metadata["Species"] = metadata["species"].str.replace(" ", "_", regex=False)
    metadata = metadata.loc[
        metadata["Species"].isin(species) & metadata["gene"].isin(GENES)
    ].copy()
    metadata["Order"] = metadata["taxa"].str.extract(r";Mammalia_\d+;([^;]+)_\d+;")
    orders = metadata[["Species", "Order"]].drop_duplicates().set_index("Species")["Order"]
    if not orders.index.is_unique or orders.reindex(species).isna().any():
        raise ValueError("Expected one taxonomic order per cohort species")

    events = pd.read_csv(
        SOURCE / "obs_muts.csv",
        usecols=[
            "class", "species", "gene", "Mut", "ProbaMut", "Site", "PosInCodon",
            "RefCodon", "AltCodon", "RefAa", "AltAa",
        ],
    ).rename(columns={"species": "Species", "gene": "Gene"})
    events = events.loc[
        events["class"].eq("Mammalia") & events["Gene"].isin(GENES)
        & events["Species"].isin(species)
    ].merge(lengths, left_on=COHORT_KEYS, right_index=True, validate="many_to_one")
    if not events["RefAa"].eq(events["AltAa"]).all():
        raise ValueError("Expected only synonymous substitutions")
    if not events["ProbaMut"].between(0, 1).all():
        raise ValueError("Invalid reconstructed event weights")
    valid_site = (
        events["Site"].between(1, events["msa_ncols"])
        & events["Site"].mod(1).eq(0)
        & (events["Site"] - 1).mod(3).add(1).eq(events["PosInCodon"])
    )
    if not valid_site.all():
        raise ValueError("An event falls outside its aligned codon position")

    events["Mut"] = events["Mut"].str.extract(r"^[ACGT]\[([ACGT]>[ACGT])\][ACGT]$")
    if not (events["RefCodon"].isin(TABLE2) & events["AltCodon"].isin(TABLE2)).all():
        raise ValueError("Expected unambiguous mitochondrial codons")
    for position, rows in events.groupby("PosInCodon"):
        offset = int(position) - 1
        parent, child = rows["RefCodon"], rows["AltCodon"]
        expected_label = parent.str[offset] + ">" + child.str[offset]
        unchanged_flanks = (
            parent.str[:offset].eq(child.str[:offset])
            & parent.str[offset + 1:].eq(child.str[offset + 1:])
        )
        if not (rows["Mut"].eq(expected_label) & unchanged_flanks).all():
            raise ValueError("A source substitution does not agree with its codon change")

    # Match the original whole-gene numerator before assigning windows
    spectra = pd.read_csv(
        SOURCE / "MutSpecVertebrates12.csv.gz",
        usecols=["Species", "Gene", "Class", "Mut", "Observed"],
    )
    spectra = spectra.loc[
        spectra["Class"].eq("Mammalia") & spectra["Gene"].isin(GENES)
        & spectra["Species"].isin(species)
    ].set_index([*COHORT_KEYS, "Mut"])["Observed"].fillna(0)
    counts = events.groupby([*COHORT_KEYS, "Mut"])["ProbaMut"].sum()
    spectrum_index = pd.MultiIndex.from_product(
        [species, GENES, SBS12_ORDER], names=[*COHORT_KEYS, "Mut"]
    )
    if (
        not spectra.index.is_unique or set(spectra.index) != set(spectrum_index)
        or len(counts.index.difference(spectra.index)) > 0
        or not np.allclose(counts.reindex(spectra.index, fill_value=0), spectra, atol=1e-10, rtol=0)
    ):
        raise ValueError("Event weights do not reproduce the stage-4 Observed spectrum")

    events = orient_substitutions_to_heavy_strand(events, keep_original=False)
    codon_families = pd.Series(TABLE2).groupby(lambda codon: codon[:2]).agg(set)
    fourfold_prefixes = {
        prefix for prefix, amino_acids in codon_families.items()
        if len(amino_acids) == 1 and "*" not in amino_acids
    }
    ref_prefix = events["RefCodon"].str[:2]
    events["Fourfold"] = (
        events["PosInCodon"].eq(3) & ref_prefix.isin(fourfold_prefixes)
        & ref_prefix.eq(events["AltCodon"].str[:2])
    )
    # Bin whole codons by alignment position because gap-aware mtDNA coordinates are unavailable
    codon_index = (events["Site"] - 1) // 3
    n_codons = events["msa_ncols"] // 3
    window_profiles = []
    for n_windows in (3, 2):
        events["Window"] = (n_windows * codon_index // n_codons + 1).astype(int)
        window_index = pd.MultiIndex.from_product(
            [species, GENES, range(1, n_windows + 1)], names=PROFILE_KEYS
        )
        for scope, positions in (
            ("All synonymous", events),
            ("Fourfold", events.loc[events["Fourfold"]]),
        ):
            weights = (
                positions.groupby([*PROFILE_KEYS, "Mut"])["ProbaMut"].sum()
                .unstack(fill_value=0)
                .reindex(index=window_index, columns=SBS12_ORDER, fill_value=0)
            )
            comparisons = [("Complementary", COMPLEMENTARY_PAIRS)]
            if scope == "Fourfold":
                comparisons.append(("Same ancestral base", SAME_BASE_COMPARISONS))
            for comparison, contrasts in comparisons:
                for target, alternatives in contrasts.items():
                    profile = weights[target].rename("TargetWeight").to_frame()
                    profile["AlternativeWeight"] = weights[list(alternatives)].sum(axis=1)
                    profile["TotalWeight"] = profile["TargetWeight"] + profile["AlternativeWeight"]
                    # Keep single-direction zeros and leave empty windows undefined
                    profile["Share"] = profile["TargetWeight"].div(
                        profile["TotalWeight"].where(profile["TotalWeight"].gt(0))
                    )
                    profile = profile.reset_index()
                    profile["Order"] = profile["Species"].map(orders)
                    profile["NWindows"] = n_windows
                    profile["SiteSet"] = scope
                    profile["Comparison"] = comparison
                    profile["Target"] = target
                    profile["Alternatives"] = ", ".join(alternatives)
                    window_profiles.append(profile)

    profiles = pd.concat(window_profiles, ignore_index=True)
    group_keys = ["NWindows", "SiteSet", "Comparison", "Target", "Alternatives", "Gene"]
    rng = np.random.default_rng(RANDOM_SEED)
    estimates = []
    for key, group in profiles.groupby(group_keys, sort=False):
        n_windows = key[0]
        for min_weight in (0, 2):
            valid = group.loc[group["TotalWeight"].ge(min_weight) & group["Share"].notna()]
            paired = valid.pivot(index="Species", columns="Window", values="Share")
            paired = paired.reindex(columns=[1, n_windows]).dropna()
            early = paired[1] * 100
            late = paired[n_windows] * 100
            delta = late - early
            n = len(delta)
            paired_orders = orders.reindex(delta.index)
            if n:
                boot_means = bootstrap_estimates(
                    delta.to_numpy(), n_boot=N_BOOTSTRAP, random_state=rng
                )
                low, high = np.quantile(boot_means, [0.025, 0.975])
            else:
                low = high = np.nan
            # Delete one order at a time to check whether the trend depends on that order
            leave_one_out = [
                delta.loc[paired_orders.ne(order)].mean()
                for order in paired_orders.unique()
                if paired_orders.ne(order).any()
            ]
            estimates.append({
                **dict(zip(group_keys, key)),
                "MinEndpointWeight": min_weight,
                "NPaired": n,
                "NOrders": paired_orders.nunique(),
                "EarlySharePct": early.mean(),
                "LateSharePct": late.mean(),
                "MeanChangePP": delta.mean(),
                "MedianChangePP": delta.median(),
                "CI95LowPP": low,
                "CI95HighPP": high,
                "LeaveOneOrderOutMinPP": min(leave_one_out, default=np.nan),
                "LeaveOneOrderOutMaxPP": max(leave_one_out, default=np.nan),
            })
    summary = pd.DataFrame(estimates)
    profiles.to_csv(STAGE / "data/within_gene_pilot_windows.csv", index=False)
    summary.to_csv(STAGE / "data/within_gene_pilot_summary.csv", index=False)

    main = summary.loc[
        summary["NWindows"].eq(3) & summary["MinEndpointWeight"].eq(0)
        & summary["Comparison"].eq("Complementary")
    ]
    mpl.rcParams.update(AMINO_ACID_PLOT_STYLE)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4), sharex=True, sharey=True)
    marks = (("All synonymous", -0.14, "o", "#2A78D6"), ("Fourfold", 0.14, "^", "#EB6834"))
    positions = np.arange(len(GENES))
    for ax, (target, (other,)) in zip(axes, COMPLEMENTARY_PAIRS.items()):
        ax.axvline(0, color="#8C949D", linewidth=1, linestyle="--")
        for scope, shift, marker, color in marks:
            selected = main.loc[
                main["Target"].eq(target) & main["SiteSet"].eq(scope)
            ].set_index("Gene").reindex(GENES)
            mean = selected["MeanChangePP"]
            ax.errorbar(
                mean, positions + shift,
                xerr=np.stack((mean - selected["CI95LowPP"], selected["CI95HighPP"] - mean)),
                fmt=marker, color=color, markersize=6, capsize=3, label=scope,
            )
        ax.set_title(f"{target} share of {target} + {other}", loc="left", fontsize=10, fontweight="semibold")
        ax.set_yticks(positions, [DISPLAY_NAMES[gene] for gene in GENES])
        ax.set_ylim(len(GENES) - 0.5, -0.5)
        ax.grid(axis="x", color="#DDE2E7", linewidth=0.6)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.set_xlabel("Last minus first third (percentage points)")
    fig.suptitle("Within-gene shift in reconstructed transition shares", x=0.1, ha="left",
                 fontsize=14, fontweight="bold")
    fig.text(0.1, 0.88, "Paired species means and 95% species-bootstrap intervals", fontsize=9, color="#5F6872")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncols=2, frameon=False)
    fig.subplots_adjust(left=0.1, right=0.98, top=0.78, bottom=0.24, wspace=0.15)
    fig.savefig(STAGE / "figures/within_gene_pilot.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Validated {len(events):,} events against {len(spectra):,} whole-gene values")
    print(main[["SiteSet", "Target", "Gene", "NPaired", "MeanChangePP", "CI95LowPP", "CI95HighPP"]]
          .round(2).to_string(index=False))
