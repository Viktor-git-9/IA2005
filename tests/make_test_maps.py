#!/usr/bin/env python3
import json
from pathlib import Path

import numpy as np


ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests" / "fixtures"


def main():
    heterogeneity = FIXTURE / "heterogeneity"
    for dens_idx in range(2):
        folder = heterogeneity / f"map_density_{dens_idx + 1}"
        folder.mkdir(parents=True, exist_ok=True)
        m = 64
        y, x = np.mgrid[1:m + 1, 1:m + 1]
        dc = (x + 1000 * y).astype(np.float64)
        dc.ravel(order="F").tofile(folder / "Dc.bin")
        x0 = np.array([0, 63, 0, 32], dtype=np.int32)
        y0 = np.array([0, 63, 32, 63], dtype=np.int32)
        rini = np.array([3.5, 4.0, 5.0, 6.0], dtype=np.float64)
        x0.tofile(folder / "asp_x.bin")
        y0.tofile(folder / "asp_y.bin")
        rini.tofile(folder / "asp_r.bin")
    cfg = {
        "m": 64, "n": 16, "grid_spacing": 1.0,
        "map_dir_template": "tests/fixtures/heterogeneity/map_density_{k}",
        "map_files": {"Dc": "Dc.bin", "asp_x": "asp_x.bin",
                      "asp_y": "asp_y.bin", "asp_r": "asp_r.bin"},
        "map_dtype": "float64", "map_order": "F",
        "coord_mode": "grid_index_0", "coord_dtype": "int32",
        "rini_dtype": "float64", "n_dens": 2, "n_str": 2,
        "dens_values": [0.01, 0.02], "stress_values": [2.5e6, 4.5e6],
        "batch": 5, "n_required": 3, "maxiter": 3,
        "mag_threshold": 3.5, "shuffle": True, "shuffle_seed": 12345,
        "stress_mode": "uniform",
    }
    (FIXTURE / "config.json").write_text(json.dumps(cfg, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
