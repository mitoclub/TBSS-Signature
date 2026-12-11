#!/usr/bin/env bash
set -euo pipefail

stage=$(cd "$(dirname "$0")" && pwd)
cd "$stage"
release=${1:-GB272}
case "$release" in
    GB272|GB273) ;;
    *) echo "Use GB272 or GB273" >&2; exit 2 ;;
esac
db="$stage/local/$release/CO1/midori"
inputs="$stage/local/smoke_$release"
run="$inputs/nemu"
mkdir -p "$run"

nextflow run "$stage/local/nemu-pipeline-nf/main.nf" \
    -c "$stage/iliushchenko2025.config" \
    -work-dir "$run/work" -output-dir "$run/outputs" -resume \
    -with-trace "$run/trace.tsv" -with-report "$run/report.html" \
    --input "$inputs/cox1_smoke.fasta" --db "$db" --taxdump "$stage/local/taxdump"

python - "$inputs" <<'PY'
import csv
from pathlib import Path
import sys

pilot = Path(sys.argv[1])
run = pilot / 'nemu'
fields = ['msa.fasta', 'msa_filtered.fasta', 'tree.nwk', 'iqtree_anc.state',
          'rates.tsv', 'encoded_headers.txt', 'observed_mutations.tsv',
          'expected_freqs.tsv', 'expected_mutations.tsv.gz']
with (pilot / 'samples.csv').open(encoding='utf-8', newline='') as stream:
    taxa = [row['TaxID'] for row in csv.DictReader(stream)]
completed, status = [], []
for taxid in taxa:
    dirs = sorted((run / 'outputs').glob(f'*__{taxid}'))
    folder = dirs[0] if len(dirs) == 1 else None
    missing = [name for name in fields if folder is None or not (folder / name).is_file()]
    status.append((taxid, 'Complete' if not missing else 'Incomplete', '; '.join(missing)))
    if not missing:
        completed.append(('CO1', taxid, folder / 'msa.fasta', folder / 'observed_mutations.tsv'))
for name, header, rows in [
    ('artifact_status.csv', ['TaxID', 'Status', 'Missing'], status),
    ('manifest.csv', ['Gene', 'TaxID', 'MSA', 'Events'], completed),
]:
    with (run / name).open('w', encoding='utf-8', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)
if not completed:
    raise SystemExit('No samples retained the full NeMu artifact set')
PY

python "$stage/collect_spectra.py" "$run/manifest.csv" "$run/article_style"
