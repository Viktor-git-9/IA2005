import json
import os
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]


def load_config():
    path = ROOT / "config.json"
    if not path.is_file():
        raise RuntimeError("Missing required config.json")
    with path.open("r", encoding="utf-8") as f:
        cfg = json.load(f)
    required = [
        "m", "n", "grid_spacing", "map_dir_template", "map_files", "map_dtype",
        "map_order", "coord_mode", "coord_dtype", "rini_dtype", "n_dens",
        "n_str", "dens_values", "stress_values", "batch", "n_required",
        "maxiter", "mag_threshold", "shuffle", "shuffle_seed", "stress_mode",
    ]
    missing = [key for key in required if key not in cfg or cfg[key] is None or cfg[key] == []]
    if missing:
        raise RuntimeError("config.json has missing/null keys: " + ", ".join(missing))
    if len(cfg["dens_values"]) != cfg["n_dens"]:
        raise RuntimeError("dens_values length must equal n_dens")
    if len(cfg["stress_values"]) != cfg["n_str"]:
        raise RuntimeError("stress_values length must equal n_str")
    return cfg


def map_dir(dens_idx, cfg):
    return ROOT / cfg["map_dir_template"].format(k=dens_idx + 1)


def _read_vector(path, dtype):
    return np.fromfile(path, dtype=dtype)


def convert_coordinates(raw_x, raw_y, cfg):
    mode = cfg["coord_mode"]
    x = np.asarray(raw_x, dtype=np.float64)
    y = np.asarray(raw_y, dtype=np.float64)
    dx = float(cfg["grid_spacing"])
    if mode in ("grid_index", "grid_index_0"):
        x = x + 1.0
        y = y + 1.0
    elif mode == "grid_index_1based":
        pass
    elif mode == "physical":
        x = x / dx
        y = y / dx
    else:
        raise RuntimeError("Unsupported coord_mode: " + str(mode))
    # Grid coordinates are rounded to nearest integer (ties to nearest even),
    # converted to 1-based indices, and wrapped periodically.
    x = np.rint(x)
    y = np.rint(y)
    m = int(cfg["m"])
    ix = ((np.rint(x).astype(np.int64) - 1) % m + 1).astype(np.int32)
    iy = ((np.rint(y).astype(np.int64) - 1) % m + 1).astype(np.int32)
    return ix, iy


def load_order(dens_idx, cfg):
    folder = map_dir(dens_idx, cfg)
    files = cfg["map_files"]
    map_path = folder / files["Dc"]
    if not map_path.is_file():
        raise RuntimeError("Missing map file: " + str(map_path))
    itemsize = np.dtype(cfg["map_dtype"]).itemsize
    m = int(cfg["m"])
    expected = m * m * itemsize
    if map_path.stat().st_size != expected:
        raise RuntimeError(
            f"Map size mismatch for {map_path}: got {map_path.stat().st_size}, expected {expected}"
        )
    x_path = folder / files["asp_x"]
    y_path = folder / files["asp_y"]
    r_path = folder / files["asp_r"]
    for path in (x_path, y_path, r_path):
        if not path.is_file():
            raise RuntimeError("Missing asperity file: " + str(path))
    raw_x = _read_vector(x_path, cfg["coord_dtype"])
    raw_y = _read_vector(y_path, cfg["coord_dtype"])
    rini = _read_vector(r_path, cfg["rini_dtype"]).astype(np.float64)
    if not (len(raw_x) == len(raw_y) == len(rini)):
        raise RuntimeError("Asperity list lengths differ in " + str(folder))
    ix, iy = convert_coordinates(raw_x, raw_y, cfg)
    finite = np.isfinite(raw_x) & np.isfinite(raw_y) & np.isfinite(rini)
    valid = finite & (rini > 0)
    ids = np.flatnonzero(valid).astype(np.int64)
    ix = ix[valid]
    iy = iy[valid]
    rini = rini[valid]
    if cfg["shuffle"]:
        rng = np.random.default_rng(int(cfg["shuffle_seed"]) + dens_idx)
        ids = ids[rng.permutation(len(ids))]
        # Permute the coordinate/radius arrays consistently.
        old_to_new = {int(old): pos for pos, old in enumerate(ids)}
        order_map = np.arange(len(ids), dtype=np.int64)
        order_map[:] = 0
        # ids is already permuted; derive aligned arrays from original valid arrays.
        valid_positions = np.flatnonzero(valid)
        position_lookup = {int(src): pos for pos, src in enumerate(valid_positions)}
        valid_order = np.array([position_lookup[int(i)] for i in ids], dtype=np.int64)
        ix = ix[valid_order]
        iy = iy[valid_order]
        rini = rini[valid_order]
    if len(ids) < int(cfg["maxiter"]) * int(cfg["batch"]):
        print(
            f"WARNING: density {dens_idx + 1} has only {len(ids)} valid asperities "
            f"for maxiter*batch={int(cfg['maxiter']) * int(cfg['batch'])}",
            file=os.sys.stderr,
        )
    return ids.astype(np.int64), ix, iy, rini


def rini_magnitude(rini, stress):
    moment = (16.0 / 7.0) * float(stress) * np.asarray(rini, dtype=np.float64) ** 3
    return (np.log10(moment) - 9.1) / 1.5


def atomic_json_write(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    with tmp.open("w", encoding="utf-8") as f:
        json.dump(obj, f, indent=2)
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, path)
