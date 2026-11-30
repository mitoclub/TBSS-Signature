"""Run mSigAct signature assignment for all gene spectra.

mSigAct is an R package, so this script prepares the input data and calls the R script.

Usage:
  python 2_run_msigact.py [--force]
"""

import argparse
from pathlib import Path
import subprocess
import sys
import pandas as pd

from signature_analysis import BRANCHES

HERE = Path(__file__).resolve().parent
INPUT_DIR = HERE / "input"
RESULTS_DIR = HERE / "results"


def verify_results() -> bool:
    """Verify that mSigAct results were created."""
    results = [
        RESULTS_DIR / "msigact_activities.csv",
        RESULTS_DIR / "msigact_quality.csv",
        RESULTS_DIR / "msigact_empirical_priors.csv",
    ]

    all_exist = all(r.is_file() for r in results)
    if all_exist:
        print("\nmSigAct results found:")
        for result in results:
            size = result.stat().st_size
            print(f"  - {result.name} ({size:,} bytes)")
        return True

    return False


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run mSigAct signature assignment.")
    parser.add_argument(
        "--force", action="store_true", help="Recompute the published mSigAct results."
    )
    args = parser.parse_args()

    print("mSigAct Signature Assignment")
    print("=" * 60)

    print("\nStep 1: Preparing input...")
    try:
        branch_tables = []
        mutation_types = None
        for branch in BRANCHES:
            path = INPUT_DIR / f"{branch}_samples.txt"
            if not path.is_file():
                raise FileNotFoundError(f"Missing {path}; run 1_run_sigprofiler.py first")

            table = pd.read_csv(path, sep="\t", index_col=0)
            if mutation_types is None:
                mutation_types = table.index.tolist()
            elif mutation_types != table.index.tolist():
                raise ValueError("Branch matrices use different SBS96 row orders")

            table = table.add_prefix(f"{branch}__")
            branch_tables.append(table)

        combined = pd.concat(branch_tables, axis=1)
        combined.index.name = "MutationType"
        output_path = INPUT_DIR / "samples_mSigAct.txt"
        combined.to_csv(output_path, sep="\t")
        print(f"Prepared mSigAct input: {output_path}")
        print(f"  Dimensions: {combined.shape[0]} contexts, {combined.shape[1]} samples")
    except Exception as error:
        print(f"Failed to prepare input: {error}")
        sys.exit(1)

    if not args.force and verify_results():
        print("\nResults already exist. Skipping R script execution.")
        print("Recompute with: python 2_run_msigact.py --force")
        sys.exit(0)

    print("\nStep 3: Running mSigAct (R)...")
    r_script = HERE / "run_msigact.R"
    if not r_script.is_file():
        print(f"R script not found: {r_script}")
        sys.exit(1)

    try:
        result = subprocess.run(
            ["Rscript", str(r_script)],
            capture_output=True,
            text=True,
            timeout=3600,
        )
    except FileNotFoundError:
        print("Rscript not found. Install R and add it to PATH.")
        sys.exit(1)
    except subprocess.TimeoutExpired:
        print("R script timed out after one hour.")
        sys.exit(1)
    except (OSError, UnicodeError) as error:
        print(f"Error running R script: {error}")
        sys.exit(1)

    print(result.stdout)
    if result.returncode != 0:
        print(f"R script failed with code {result.returncode}")
        print(result.stderr)
        sys.exit(1)

    print("\nStep 4: Verifying results...")
    if verify_results():
        print("\nmSigAct analysis complete.")
    else:
        print("\nResults were not created properly.")
        sys.exit(1)
