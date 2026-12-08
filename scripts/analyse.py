#!/usr/bin/env python3
import argparse
import csv
import os
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from common import ROOT, atomic_json_write, load_config


def load_values(path):
    if not path.is_file():
        return np.array([], dtype=np.float64)
    try:
        values = np.loadtxt(path, dtype=np.float64)
    except Exception:
        return np.array([], dtype=np.float64)
    values = np.asarray(values, dtype=np.float64)
    if values.ndim == 0:
        return values.reshape(1)
    return values.reshape(-1)


def append_history(path, row):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(row)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--combo", type=int, required=True)
    parser.add_argument("--iter", type=int, required=True)
    args = parser.parse_args()
    cfg = load_config()
    c = args.combo
    k = args.iter
    tag = f"{k:03d}"
    case_dir = ROOT / "cases" / str(c) / f"iter_{tag}"
    out_dir = ROOT / "output" / str(c) / f"iter_{tag}"
    state_path = ROOT / "state" / f"{c}.json"
    if not state_path.is_file():
        raise RuntimeError(f"Missing state file: {state_path}")
    import json
    with state_path.open("r", encoding="utf-8") as f:
        state = json.load(f)
    count_path = case_dir / "asperity_count.txt"
    if not count_path.is_file():
        raise RuntimeError(f"Missing {count_path}")
    n_expected = int(count_path.read_text(encoding="utf-8").strip())
    ids_path = case_dir / "asperity_ids.txt"
    if not ids_path.is_file():
        raise RuntimeError(f"Missing {ids_path}")
    ids = np.array([int(x) for x in ids_path.read_text(encoding="utf-8").split()], dtype=np.int64)
    mag = load_values(out_dir / "eventMagnitudes.txt")
    chk = load_values(out_dir / "runawayChecks.txt")
    L = int(min(len(mag), len(chk), n_expected))
    if len(mag) != n_expected or len(chk) != n_expected:
        print(
            f"WARNING: combo {c} iter {k}: expected {n_expected}, got "
            f"{len(mag)} magnitudes and {len(chk)} checks; valid prefix={L}",
            file=sys.stderr,
        )
    mag = mag[:L]
    chk = chk[:L]
    hi = mag >= float(cfg["mag_threshold"])
    both = hi & (chk == 1)
    mag_only = hi & (chk == 0)
    check_only = (~hi) & (chk == 1)
    n_failed = n_expected - L
    state["n_run"] = int(state["n_run"]) + L
    state["n_failed"] = int(state["n_failed"]) + n_failed
    state["n_both"] = int(state["n_both"]) + int(both.sum())
    state["n_mag_only"] = int(state["n_mag_only"]) + int(mag_only.sum())
    state["n_check_only"] = int(state["n_check_only"]) + int(check_only.sum())
    disagreement = mag_only | check_only
    disc_path = ROOT / "state" / f"{c}_discrepancies.csv"
    if disagreement.any():
        disc_path.parent.mkdir(parents=True, exist_ok=True)
        new = not disc_path.is_file() or disc_path.stat().st_size == 0
        with disc_path.open("a", encoding="utf-8", newline="") as f:
            writer = csv.writer(f)
            if new:
                writer.writerow(["iteration", "asperity_id", "magnitude", "runaway_check", "kind"])
            for pos in np.flatnonzero(disagreement):
                kind = "mag_only" if mag_only[pos] else "check_only"
                writer.writerow([k, int(ids[pos]), f"{mag[pos]:.16e}", int(chk[pos]), kind])
        print(
            f"WARNING: combo {c} iter {k}: mag_only={int(mag_only.sum())}, "
            f"check_only={int(check_only.sum())}",
            file=sys.stderr,
        )
    if int(state["n_both"]) >= int(cfg["n_required"]):
        state["status"] = "converged"
    elif int(state["iteration"]) >= int(cfg["maxiter"]):
        state["status"] = "max_iter"
    else:
        state["status"] = "active"
    state["pending"] = None
    atomic_json_write(state_path, state)
    history = ROOT / "state" / f"{c}_history.csv"
    if not history.is_file() or history.stat().st_size == 0:
        append_history(history, ["timestamp", "combo", "iteration", "valid", "failed",
                                 "both", "mag_only", "check_only", "status"])
    append_history(history, [
        datetime.now(timezone.utc).isoformat(), c, k, L, n_failed,
        int(both.sum()), int(mag_only.sum()), int(check_only.sum()), state["status"],
    ])


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("ERROR: " + str(exc), file=sys.stderr)
        raise
