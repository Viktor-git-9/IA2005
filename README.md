# Iterative parameter-study workflow

This repository supports batch-by-batch parameter studies over crack-density
maps and uniform stress values while preserving the old small-map executable
workflow.

## Cluster setup

1. Put the big maps and asperity lists in
   `heterogeneity/map_density_K/`.
2. Complete discovery fields in `config.json` and document every file convention.
3. Run `python3 scripts/check_maps.py`.
4. Upload with `CLUSTER_HOST=... CLUSTER_DIR=... ./upload.sh`.
5. Submit:
   `sbatch --array=$(python3 scripts/list_active.py)%6 runCombos.sh`
   or use `./submit_all.sh`.

`submit_all.sh` creates the `logs/` directory before calling `sbatch`, because
Slurm opens `logs/slurm_%A_%a.out` before the job script can create directories.
The real map folders are never read-write: scripts only stat and read them.

## Resuming

`generate.py --combo C` writes one pending iteration and returns only `K`.
Running it again while pending returns the same `K` and does not create another
batch. `analyse.py` clears pending after counting the valid output prefix.
The next batch is therefore new asperities. No state is shared by combinations.

If the executable crashes, the first `L` sequential output lines are counted.
Entries `L..n_expected-1` become `n_failed`; the loop continues with a later
batch, so a crashing asperity cannot block the study.

## State meanings

- `n_run`: valid events counted
- `n_failed`: missing/crashed events
- `n_both`: magnitude >= threshold and runaway check == 1
- `n_mag_only`: magnitude-only discrepancy
- `n_check_only`: runaway-check-only discrepancy
- `status`: `active`, `converged`, `max_iter`, or `exhausted`

## Download and merge

```sh
CLUSTER_HOST=... CLUSTER_DIR=... ./download.sh
python3 scripts/merge_table.py
python3 plot_table.py
```

Use `./download.sh --outputs` to additionally download result fields.

## Local mock test

```sh
python3 scripts/mock_executable.py cases/0/iter_001 output/0/iter_001
SLURM_ARRAY_TASK_ID=0 EXEC="python3 scripts/mock_executable.py" bash runCombos.sh
```
