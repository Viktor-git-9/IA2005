#!/usr/bin/env python3
import glob
from pathlib import Path

import numpy as np

from common import load_config, load_order


def main():
    cfg = load_config()
    m = int(cfg["m"])
    n = int(cfg["n"])
    hard = []
    rows = []
    print(cfg["map_dir_template"])
    folders = sorted((Path(__file__).resolve().parents[1] / cfg["map_dir_template"]).glob("map_density_*"))
    found = len(folders)
    if found != int(cfg["n_dens"]):
        hard.append(f"Found {found} map folders but config n_dens={cfg['n_dens']}")
    if n > m:
        hard.append("n exceeds m")
    print("density\tvalid\tmin_x\tmax_x\tmin_y\tmax_y\tmin_rini\tmax_rini\tmaxiter_capacity")
    for dens_idx in range(found):
        folder = folders[dens_idx]
        try:
            ids, ix, iy, rini = load_order(dens_idx, cfg)
            capacity = len(ids) >= int(cfg["maxiter"]) * int(cfg["batch"])
            rows.append((dens_idx + 1, len(ids), ix.min(), ix.max(), iy.min(), iy.max(),
                         rini.min(), rini.max(), capacity))
            print(f"{dens_idx+1}\t{len(ids)}\t{ix.min()}\t{ix.max()}\t{iy.min()}\t"
                  f"{iy.max()}\t{rini.min():.8e}\t{rini.max():.8e}\t{capacity}")
        except Exception as exc:
            hard.append(str(exc))
            print(f"{dens_idx+1}\tERROR\t{exc}")
    if len(cfg["dens_values"]) != found:
        hard.append("dens_values does not match discovered folder count")
    if hard:
        print("MAP CHECK FAILED:")
        for problem in hard:
            print(" - " + problem)
        raise SystemExit(1)
    print("MAP CHECK OK")


if __name__ == "__main__":
    main()
