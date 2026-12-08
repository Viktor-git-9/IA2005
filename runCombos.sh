#!/bin/bash
#SBATCH --job-name=sim_combo
#SBATCH --partition=geo4dgpu
#SBATCH --gres=gpu:1
#SBATCH --mem=12G
#SBATCH --time=72:00:00
#SBATCH --output=logs/slurm_%A_%a.out

if command -v module >/dev/null 2>&1; then
  module purge
  module load nvhpc-hpcx-cuda12/25.3
  module load cuda/12.8.1
  module load python/3.12.8
fi
source ~/venvs/ia2005/bin/activate

if [ -z "${SLURM_ARRAY_TASK_ID}" ]; then
  echo "ERROR: SLURM_ARRAY_TASK_ID is required" >&2
  exit 2
fi

python3 - <<'PY' || exit 1
import numpy
print("numpy ok")
PY

mkdir -p logs output state cases
EXEC="${EXEC:-./executable}"
C="$SLURM_ARRAY_TASK_ID"
MAXITER=$(python3 -c "import json; print(json.load(open('config.json'))['maxiter'])") || exit 1
HARD_CAP=$((MAXITER + 2))

echo "nvidia-smi -L:" >> "logs/${C}_nvidia.log"
nvidia-smi -L >> "logs/${C}_nvidia.log" 2>&1 || true

for pass in $(seq 1 "$HARD_CAP"); do
  rc=0
  it=$(python3 scripts/generate.py --combo "$C")
  if [ "$it" = "done" ]; then
    exit 0
  fi
  if ! [[ "$it" =~ ^[0-9]+$ ]]; then
    echo "ERROR: generate.py returned invalid iteration '$it'" >&2
    exit 1
  fi
  tag=$(printf "%03d" "$it")
  in="cases/$C/iter_$tag"
  out="output/$C/iter_$tag"
  mkdir -p "$out"
  if [ ! -f "$out/DONE" ]; then
    "$EXEC" "$in" "$out" > "logs/${C}_iter${tag}.log" 2>&1
    rc=$?
    if [ "$rc" -eq 0 ]; then
      touch "$out/DONE"
    fi
  fi
  python3 scripts/analyse.py --combo "$C" --iter "$it"
  if [ "$rc" -ne 0 ] && [ -n "${rc:-}" ]; then
    echo "ERROR: executable failed for combo $C iteration $it; see logs/${C}_iter${tag}.log" >&2
    break
  fi
done
