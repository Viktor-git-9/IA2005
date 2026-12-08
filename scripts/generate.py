#!/usr/bin/env python3
import argparse
import json
import os
from pathlib import Path

import numpy as np

from common import ROOT, atomic_json_write, load_config, load_order, map_dir, rini_magnitude


def default_state(c):
    return {
        "combo": c, "iteration": 0, "pending": None, "next_idx": 0,
        "n_run": 0, "n_both": 0, "n_mag_only": 0, "n_check_only": 0,
        "n_failed": 0, "status": "active",
    }


def write_case(case_dir, cfg, dens_idx, str_idx, ids, ix, iy, rini):
    case_dir.mkdir(parents=True, exist_ok=True)
    ix.astype(np.int32).tofile(case_dir / "asperity_x.bin")
    iy.astype(np.int32).tofile(case_dir / "asperity_y.bin")
    rini.astype(np.float64).tofile(case_dir / "asperity_r.bin")
    (case_dir / "asperity_count.txt").write_text(str(len(ids)) + "\n", encoding="utf-8")
    (case_dir / "asperity_ids.txt").write_text(
        "".join(str(int(i)) + "\n" for i in ids), encoding="utf-8"
    )
    stress = float(cfg["stress_values"][str_idx])
    mags = rini_magnitude(rini, stress)
    np.savetxt(case_dir / "magnitudes.txt", mags, fmt="%.16e")
    map_path = map_dir(dens_idx, cfg) / cfg["map_files"]["Dc"]
    if cfg["n"] > cfg["m"]:
        raise RuntimeError("n must not exceed m")
    crack_density = float(cfg["dens_values"][dens_idx])
    def dreal(value):
        mantissa, exponent = f"{float(value):.8E}".split("E")
        exp = int(exponent)
        return mantissa + ("d%+.2d" % exp)

    with (case_dir / "case.nml").open("w", encoding="utf-8") as f:
        f.write("&case\n")
        f.write(f"  map_path      = '{map_path.resolve()}'\n")
        f.write(f"  m             = {cfg['m']}\n")
        f.write(f"  n             = {cfg['n']}\n")
        f.write(f"  n_asp         = {len(ids)}\n")
        f.write(f"  stress_mode   = '{cfg['stress_mode']}'\n")
        f.write(f"  stress_value  = {dreal(stress)}\n")
        f.write(f"  crack_density = {dreal(crack_density)}\n")
        f.write("  early_stop    = .false.\n")
        f.write("/\n")
    params = {
        "combo": None, "dens_idx": dens_idx, "str_idx": str_idx,
        "dens_value": crack_density, "stress_value": stress,
        "iteration": None, "ids": [int(i) for i in ids],
    }
    params_path = case_dir / "params.json"
    with params_path.open("w", encoding="utf-8") as f:
        json.dump(params, f, indent=2)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--combo", type=int, required=True)
    args = parser.parse_parser_args() if False else parser.parse_args()
    cfg = load_config()
    c = args.combo
    n_dens = int(cfg["n_dens"])
    n_str = int(cfg["n_str"])
    if c < 0 or c >= n_dens * n_str:
        raise SystemExit("combo is outside 0 .. n_dens*n_str-1")
    dens_idx, str_idx = divmod(c, n_str)
    state_path = ROOT / "state" / f"{c}.json"
    if state_path.is_file():
        with state_path.open("r", encoding="utf-8") as f:
            state = json.load(f)
    else:
        state = default_state(c)
    if state["pending"] is not None:
        print(state["pending"])
        return
    if state["status"] != "active":
        print("done")
        return
    ids, ix, iy, rini = load_order(dens_idx, cfg)
    if state["next_idx"] >= len(ids):
        state["status"] = "exhausted"
        atomic_json_write(state_path, state)
        print("done")
        return
    if state["iteration"] >= int(cfg["maxiter"]):
        state["status"] = "max_iter"
        atomic_json_write(state_path, state)
        print("done")
        return
    k = int(state["iteration"]) + 1
    tag = f"{k:03d}"
    begin = int(state["next_idx"])
    end = min(begin + int(cfg["batch"]), len(ids))
    case_dir = ROOT / "cases" / str(c) / f"iter_{tag}"
    write_case(case_dir, cfg, dens_idx, str_idx,
               ids[begin:end], ix[begin:end], iy[begin:end], rini[begin:end])
    params_path = case_dir / "params.json"
    params = json.loads(params_path.read_text(encoding="utf-8"))
    params["combo"] = c
    params["iteration"] = k
    atomic_json_write(params_path, params)
    state["iteration"] = k
    state["pending"] = k
    state["next_idx"] = end
    atomic_json_write(state_path, state)
    print(k)


if __name__ == "__main__":
    try:
        main()
    except Exception as exc:
        print("ERROR: " + str(exc), file=__import__("sys").stderr)
        raise
