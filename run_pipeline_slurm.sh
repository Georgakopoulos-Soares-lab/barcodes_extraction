#!/bin/bash
#SBATCH -J barcodes
#SBATCH -o slurm-%x-%j.out
#SBATCH -e slurm-%x-%j.err

set -euo pipefail

ROOT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$ROOT_DIR"

usage() {
  cat >&2 <<'EOF'
Runs the barcodes pipeline inside a Slurm allocation:
  1) compile barcodes + merge_bitarrays via Makefile
  2) run PARTS tasks (usually == nodes) via srun
  3) merge the per-part bitarrays into merged_k<K>.bitarray

Required args:
  --k K
  --output-dir DIR
  --scheduler-json PATH

Optional:
  --parts N               (default: SLURM_NNODES or 1)
  --threads N             (default: SLURM_CPUS_PER_TASK or 1)
  --progress-minutes N    (default: 5)

Example submission (edit to your site):
  sbatch -A <project> -p <partition> -N 2 -n 2 --ntasks-per-node=1 --cpus-per-task=144 -t 48:00:00 \
    barcodes/run_pipeline_slurm.sh --k 18 --scheduler-json /path/to/scheduler.json --output-dir /scratch/$USER/barcodes_k18

Parallelism model:
  - This script launches exactly 1 Slurm task per node (srun --ntasks-per-node=1).
  - Each task writes one output array: bitarray_part<LABEL>_k<K>.bitarray
  - PARTS = number of tasks. If you allocate 2 nodes and leave --parts default, you get 2 arrays.
  - THREADS = CPU threads used inside each task (barcodes uses a thread pool; not 1-thread-per-key).
EOF
}

K=""
OUTPUT_DIR=""
PARTS="${SLURM_NNODES:-1}"
THREADS="${SLURM_CPUS_PER_TASK:-1}"
PROGRESS_MINUTES=5
SCHEDULER_JSON=""

while [[ $# -gt 0 ]]; do
  case "$1" in
    --k) K="$2"; shift 2;;
    --output-dir) OUTPUT_DIR="$2"; shift 2;;
    --parts) PARTS="$2"; shift 2;;
    --threads) THREADS="$2"; shift 2;;
    --progress-minutes) PROGRESS_MINUTES="$2"; shift 2;;
    --scheduler-json) SCHEDULER_JSON="$2"; shift 2;;
    -h|--help) usage; exit 0;;
    *) echo "Unknown arg: $1" >&2; usage; exit 2;;
  esac
done

if [[ -z "$K" || -z "$OUTPUT_DIR" || -z "$SCHEDULER_JSON" ]]; then
  usage
  exit 2
fi

mkdir -p "$OUTPUT_DIR" "$ROOT_DIR/bin"

# Optional module loads (safe on clusters without Lmod)
if command -v module >/dev/null 2>&1; then
  module load gcc >/dev/null 2>&1 || true
  module load zlib >/dev/null 2>&1 || true
fi

if [[ ! -f "$SCHEDULER_JSON" ]]; then
  echo "Scheduler JSON not found: $SCHEDULER_JSON" >&2
  exit 3
fi

if [[ -n "${SLURM_NNODES:-}" && "$PARTS" -ne "${SLURM_NNODES}" ]]; then
  echo "[warn] SLURM_NNODES=${SLURM_NNODES} but --parts=$PARTS. This script is simplest when --parts == nodes (1 task/node)." >&2
fi

echo "[build] compiling barcodes + merge_bitarrays" >&2
make -C "$ROOT_DIR" -j

echo "[run] k=$K parts=$PARTS threads=$THREADS outdir=$OUTPUT_DIR" >&2
echo "[run] slurm_jobid=${SLURM_JOB_ID:-none} nodes=${SLURM_NNODES:-unknown} cpus_per_task=${SLURM_CPUS_PER_TASK:-unknown}" >&2

# One task per part. Each task processes keys where (key % PARTS)==part_index.
srun --ntasks="$PARTS" --ntasks-per-node=1 --cpus-per-task="$THREADS" bash -c '
  set -euo pipefail
  PART_INDEX=$SLURM_PROCID
  LABEL=$(( PART_INDEX + 1 ))
  OUT_PREFIX='"$OUTPUT_DIR"'/bitarray_part${LABEL}_k'"$K"'
  echo "[launch][part_${LABEL}] modulus='"$PARTS"' remainder=${PART_INDEX} -> ${OUT_PREFIX}.bitarray" >&2
  '"$ROOT_DIR"'/bin/barcodes -k '"$K"' -j '"$SCHEDULER_JSON"' -o "$OUT_PREFIX" -t '"$THREADS"' --part-index $PART_INDEX --part-count '"$PARTS"' --progress-minutes '"$PROGRESS_MINUTES"'
'

MERGED="$OUTPUT_DIR/merged_k${K}.bitarray"
INPUTS=()
for LABEL in $(seq 1 "$PARTS"); do
  PART_PATH="$OUTPUT_DIR/bitarray_part${LABEL}_k${K}.bitarray"
  if [[ ! -f "$PART_PATH" ]]; then
    echo "Missing part output: $PART_PATH" >&2
    exit 4
  fi
  INPUTS+=("$PART_PATH")
done

echo "[merge] parts=${#INPUTS[@]} -> $MERGED" >&2
"$ROOT_DIR/bin/merge_bitarrays" -k "$K" -o "$MERGED" "${INPUTS[@]}"

echo "[done] merged_bitarray=$MERGED" >&2
