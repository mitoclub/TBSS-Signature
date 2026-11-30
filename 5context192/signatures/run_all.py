"""Run the whole COSMIC signature substage on any platform.

    python run_all.py [--force]

Steps, in order:

1. ``1_run_sigprofiler.py`` prepares the SBS96 inputs and runs
   SigProfilerAssignment;
2. ``2_run_msigact.py`` builds the mSigAct input and calls ``run_msigact.R``
   through ``Rscript``.

Both steps run with the interpreter that started this script, so activating the
substage virtual environment first is enough.  ``Rscript`` must be on PATH;
install the R packages once with ``Rscript install_r_dependencies.R``.
"""

from __future__ import annotations

import argparse
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
STEPS = ("1_run_sigprofiler.py", "2_run_msigact.py")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Run both COSMIC signature assignments.")
    parser.add_argument(
        "--force", action="store_true", help="Recompute the published mSigAct results."
    )
    args = parser.parse_args()

    if shutil.which("Rscript") is None:
        print(
            "Rscript was not found on PATH. Install R, then run "
            "`Rscript install_r_dependencies.R` before this script.",
            file=sys.stderr,
        )
        sys.exit(1)

    for step in STEPS:
        script = HERE / step
        if not script.is_file():
            print(f"Missing step script: {script}", file=sys.stderr)
            sys.exit(1)
        print(f"\n=== {step} ===", flush=True)
        command = [sys.executable, str(script)]
        if args.force and step == "2_run_msigact.py":
            command.append("--force")
        result = subprocess.run(command, cwd=HERE)
        if result.returncode != 0:
            print(f"{step} failed with exit code {result.returncode}", file=sys.stderr)
            sys.exit(result.returncode)

    print("\nSignature substage finished. Results are in results/.")
    print("Open SignatureAnalysis.ipynb for the report and figures.")
