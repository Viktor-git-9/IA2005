#!/bin/bash
set -e
if command -v module >/dev/null 2>&1; then
  module purge
  module load python/3.12.8
fi
source ~/venvs/ia2005/bin/activate

python3 scripts/check_maps.py
LIST=$(python3 scripts/list_active.py)
if [ -z "$LIST" ]; then
  echo "all combinations finished"
  exit 0
fi
THROTTLE="${THROTTLE:-6}"
mkdir -p logs
if [ ! -w logs ]; then
  echo "ERROR: Slurm log directory is not writable: logs" >&2
  exit 1
fi
sbatch --array="${LIST}%${THROTTLE}" runCombos.sh
