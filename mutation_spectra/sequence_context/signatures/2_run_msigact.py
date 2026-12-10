"""Prepare or refit the mSigAct analysis via Rscript"""

import argparse
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
RESULTS_DIR = HERE / "results"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run mSigAct signature assignment.")
    parser.add_argument(
        "--force", action="store_true", help="Recompute the published mSigAct results."
    )
    args = parser.parse_args()

    print("mSigAct Signature Assignment")
    print("=" * 60)

    r_script = HERE / "run_msigact.R"
    if not r_script.is_file():
        print(f"R script not found: {r_script}")
        sys.exit(1)
    expected_results = (
        RESULTS_DIR / "msigact_activities.csv",
        RESULTS_DIR / "msigact_quality.csv",
        RESULTS_DIR / "msigact_empirical_priors.csv",
    )
    command = ["Rscript", str(r_script)]
    cached = not args.force and all(path.is_file() for path in expected_results)
    if cached:
        command.append("--prepare-only")

    try:
        result = subprocess.run(
            command,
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

    missing_results = [path.name for path in expected_results if not path.is_file()]
    if missing_results:
        print(f"Missing mSigAct results: {', '.join(missing_results)}")
        sys.exit(1)

    if cached:
        print("Using saved mSigAct results. Recompute with: python 2_run_msigact.py --force")
    else:
        print("mSigAct analysis complete.")
