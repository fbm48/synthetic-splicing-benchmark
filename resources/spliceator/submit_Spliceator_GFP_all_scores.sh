#!/usr/bin/env bash
# Run with bash from the Spliceator directory (containing Models/).
# Requires qsub, Python 3, and the existing SPLICEATOR conda environment.
set -eo pipefail

: "${SPLICEATOR_CHUNK_SIZE:=30}"
: "${SPLICEATOR_MAX_CONCURRENT:=4}"

FASTA="${SPLICEATOR_FASTA:-BC_GFP.fasta}"
PROGRAM="Spliceator_full_precision.py"
for input in "$FASTA" "$PROGRAM" Models/donor_200.h5 Models/acceptor_200.h5; do
    if [[ ! -s "$input" ]]; then
        echo "Missing or empty input: $input" >&2
        exit 1
    fi
done
command -v qsub >/dev/null || { echo 'qsub is not available in this shell.' >&2; exit 1; }
# Capture the working interpreter from the already activated SPLICEATOR environment.
spliceator_python="${SPLICEATOR_PYTHON:-$(command -v python)}"
"$spliceator_python" -c 'import tensorflow as tf; import Bio, numpy, tqdm; print("Using TensorFlow", tf.__version__)'

run_dir="OUT_GFP_ALL_SCORES_$(date +%Y%m%d_%H%M%S)_$$"
mkdir "$run_dir"

python3 - "$FASTA" "$PROGRAM" "$run_dir" "$SPLICEATOR_CHUNK_SIZE" <<'PY'
import hashlib
import json
import sys
from pathlib import Path

fasta, program, destination, chunk_size = sys.argv[1:]
chunk_size = int(chunk_size)
if chunk_size < 1:
    raise ValueError('Chunk size must be positive')
run = Path(destination)
records = {}
current = None
for line in Path(fasta).read_text().splitlines():
    line = line.strip()
    if not line:
        continue
    if line.startswith('>'):
        current = line[1:].split()[0]
        if current in records:
            raise ValueError(f'Duplicate FASTA ID: {current}')
        records[current] = ''
    else:
        if current is None:
            raise ValueError('Sequence before FASTA header')
        records[current] += ''.join(line.split()).upper()
for name, seq in records.items():
    if not seq or set(seq) - set('ACGT'):
        raise ValueError(f'{name}: expected nonempty A/C/G/T sequence')
if not records:
    raise ValueError('Empty FASTA')
source = Path(program).read_text()
if 'round(float(v[0][1]),3)' in source:
    raise ValueError('Program still rounds exported scores to three decimal places')
for directory in ['chunks', 'scores', 'logs']:
    (run / directory).mkdir()
# Keep the exact program used for this run. Its Models/ path uses the qsub cwd.
(run / 'Spliceator_full_precision.py').write_text(source)
items = list(records.items())
manifest = []
for i, first in enumerate(range(0, len(items), chunk_size), 1):
    chunk = items[first:first+chunk_size]
    input_path = run / 'chunks' / f'chunk_{i:03d}.fasta'
    output_path = run / 'scores' / f'chunk_{i:03d}.csv'
    input_path.write_text(''.join(f'>{name}\n{seq}\n' for name, seq in chunk))
    manifest.append(f'{input_path}\t{output_path}\n')
(run / 'array_data.tsv').write_text(''.join(manifest))
(run / 'task_count.txt').write_text(str(len(manifest))+'\n')
metadata = {
    'Sequences': len(records), 'Total_reference_bases': sum(map(len,records.values())),
    'Tasks': len(manifest), 'Sequences_per_chunk': chunk_size,
    'Expected_data_rows': 2*sum(map(len,records.values())),
    'Donor_model_size': 200, 'Acceptor_model_size': 200,
    'All_scores': True, 'Export_rounding_removed': True,
    'FASTA_sha256': hashlib.sha256(Path(fasta).read_bytes()).hexdigest(),
    'Program_sha256': hashlib.sha256(source.encode()).hexdigest(),
    'Coordinates': 'original Spliceator Position; experimental merge pending',
}
(run / 'run_config.json').write_text(json.dumps(metadata,indent=2)+'\n')
print(json.dumps(metadata,indent=2))
PY

cat > "$run_dir/arraySpliceator_all_scores.sh" <<'JOB'
#!/usr/bin/env bash
#$ -cwd
#$ -l h_vmem=8g
#$ -N Spliceator_GFP_ALL
#$ -l h_rt=24:00:00
set -eo pipefail

# Use the tested interpreter captured at submission; no shell conda initialization.
: "${SPLICEATOR_PYTHON:?Missing Python interpreter path}"

# Each task runs on one CPU; avoid TensorFlow creating many worker threads.
export OMP_NUM_THREADS=1
export TF_NUM_INTRAOP_THREADS=1
export TF_NUM_INTEROP_THREADS=1

run_dir="$SPLICEATOR_RUN_DIR"
row=$(sed -n "${SGE_TASK_ID}p" "$run_dir/array_data.tsv")
IFS=$'\t' read -r input_path output_path <<< "$row"
[[ -s "$input_path" && -n "$output_path" ]] || { echo 'Invalid array row' >&2; exit 1; }
[[ ! -e "$output_path" ]] || { echo "Completed output already exists: $output_path" >&2; exit 1; }
partial="${output_path}.partial.${JOB_ID}.${SGE_TASK_ID}"
[[ ! -e "$partial" ]] || { echo "Partial output already exists: $partial" >&2; exit 1; }

"$SPLICEATOR_PYTHON" -u "$run_dir/Spliceator_full_precision.py" \
    -f "$input_path" \
    --model_donor 200 \
    --model_acceptor 200 \
    --all True \
    --output "$partial"

# Validate both channels for every reference position, including padded ends.
"$SPLICEATOR_PYTHON" - "$input_path" "$partial" <<'PY'
import csv
import math
import sys
from collections import Counter
from pathlib import Path

fasta, output = map(Path,sys.argv[1:])
lengths = {}
current = None
for line in fasta.read_text().splitlines():
    if line.startswith('>'):
        current = line[1:].split()[0]
        lengths[current] = 0
    else:
        lengths[current] += len(line.strip())
seen = set()
counts = Counter()
with output.open(newline='') as handle:
    reader = csv.DictReader(handle,delimiter=';')
    if reader.fieldnames != ['ID','#','SS_type','Sequence','Position','Score']:
        raise ValueError('Unexpected output header')
    for row in reader:
        name, site = row['ID'],row['SS_type']
        pos, score = int(row['Position']),float(row['Score'])
        if name not in lengths or site not in ['Donor','Acceptor']:
            raise ValueError('Unexpected ID or site type')
        if not 1 <= pos <= lengths[name] or not math.isfinite(score) or not 0 <= score <= 1:
            raise ValueError('Invalid position or score')
        key = (name,site,pos)
        if key in seen:
            raise ValueError(f'Duplicate score: {key}')
        seen.add(key)
        counts[name,site] += 1
for name,length in lengths.items():
    for site in ['Donor','Acceptor']:
        if counts[name,site] != length:
            raise ValueError(f'Incomplete coverage: {name} {site}')
print(f'VALIDATED: {len(lengths)} sequences, {len(seen)} data rows',flush=True)
PY

mv "$partial" "$output_path"
printf 'COMPLETE task %s: %s\n' "$SGE_TASK_ID" "$output_path"
JOB

tasks=$(cat "$run_dir/task_count.txt")
qsub -t "1-$tasks" -tc "$SPLICEATOR_MAX_CONCURRENT" \
    -v "SPLICEATOR_RUN_DIR=$run_dir,SPLICEATOR_PYTHON=$spliceator_python" \
    -o "$run_dir/logs" -e "$run_dir/logs" \
    "$run_dir/arraySpliceator_all_scores.sh"
printf 'Run directory: %s\n' "$run_dir"
printf 'Expected completed CSV files: %s\n' "$tasks"
