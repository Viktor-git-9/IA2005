#!/usr/bin/env python3
from pathlib import Path

from common import load_config, load_order


def main():
    cfg = load_config()
    m = int(cfg["m"])
    n = int(cfg["n"])
    hard = []
    root = Path(__file__).resolve().parents[1]
    template = cfg["map_dir_template"]
    if "{k}" not in template:
        raise SystemExit("ERROR: map_dir_template must contain the {k} density placeholder")
    pattern = template.format(k="*")
    folders = sorted(path for path in root.glob(pattern) if path.is_dir())
    expected_count = int(cfg["n_dens"])
    expected_folders = [
        root / template.format(k=k)
        for k in range(1, expected_count + 1)
    ]
    if len(folders) != expected_count:
        hard.append(
            f"Found {len(folders)} map folders matching {pattern!r} "
            f"but config n_dens={expected_count}"
        )
    if n > m:
        hard.append("n exceeds m")
    print("density\tvalid\tmin_x\tmax_x\tmin_y\tmax_y\tmin_rini\tmax_rini\tmaxiter_capacity")
    for dens_idx, folder in enumerate(expected_folders):
        if not folder.is_dir():
            hard.append(f"Missing configured map folder: {folder}")
            print(f"{dens_idx+1}\tERROR\tmissing folder: {folder}")
            continue
        try:
            ids, ix, iy, rini = load_order(dens_idx, cfg)
            if len(ids) == 0:
                hard.append(f"No valid asperities found in {folder}")
                print(f"{dens_idx+1}\t0\t-\t-\t-\t-\t-\t-\tFalse")
                continue
            capacity = len(ids) >= int(cfg["maxiter"]) * int(cfg["batch"])
            print(f"{dens_idx+1}\t{len(ids)}\t{ix.min()}\t{ix.max()}\t{iy.min()}\t"
                  f"{iy.max()}\t{rini.min():.8e}\t{rini.max():.8e}\t{capacity}")
        except Exception as exc:
            hard.append(str(exc))
            print(f"{dens_idx+1}\tERROR\t{exc}")
    if len(cfg["dens_values"]) != expected_count:
        hard.append(
            f"dens_values has {len(cfg['dens_values'])} entries but "
            f"n_dens={expected_count}"
        )
    if hard:
        print("MAP CHECK FAILED:")
        for problem in hard:
            print(" - " + problem)
        raise SystemExit(1)
    print("MAP CHECK OK")


if __name__ == "__main__":
    main()
