#!/usr/bin/env python3
import csv
import json
from pathlib import Path

import numpy as np

from common import ROOT, load_config


def main():
    cfg = load_config()
    nd = int(cfg["n_dens"])
    ns = int(cfg["n_str"])
    names = ["active", "converged", "max_iter", "exhausted"]
    status_codes = np.zeros((nd, ns), dtype=np.int32)
    n_both = np.zeros((nd, ns), dtype=np.int64)
    n_run = np.zeros((nd, ns), dtype=np.int64)
    fraction = np.zeros((nd, ns), dtype=np.float64)
    n_mag = np.zeros((nd, ns), dtype=np.int64)
    n_check = np.zeros((nd, ns), dtype=np.int64)
    n_failed = np.zeros((nd, ns), dtype=np.int64)
    table_path = ROOT / "table.csv"
    with table_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["combo", "dens_idx", "str_idx", "dens_value", "stress_value",
                         "status", "status_code", "n_both", "n_run", "runaway_fraction",
                         "n_mag_only", "n_check_only", "n_failed"])
        for c in range(nd * ns):
            di, si = divmod(c, ns)
            state_path = ROOT / "state" / f"{c}.json"
            state = {"status": "active", "n_both": 0, "n_run": 0,
                     "n_mag_only": 0, "n_check_only": 0, "n_failed": 0}
            if state_path.is_file():
                with state_path.open("r", encoding="utf-8") as sf:
                    state = json.load(sf)
            status = state.get("status", "active")
            code = {"active": 0, "converged": 1, "max_iter": 2, "exhausted": 3}[status]
            both = int(state["n_both"])
            run = int(state["n_run"])
            mag = int(state["n_mag_only"])
            chk = int(state["n_check_only"])
            failed = int(state["n_failed"])
            frac = both / run if run else 0.0
            status_codes[di, si] = code
            n_both[di, si] = both
            n_run[di, si] = run
            fraction[di, si] = frac
            n_mag[di, si] = mag
            n_check[di, si] = chk
            n_failed[di, si] = failed
            writer.writerow([c, di, si, cfg["dens_values"][di], cfg["stress_values"][si],
                             status, code, both, run, f"{frac:.16e}", mag, chk, failed])
    np.save(ROOT / "status_codes.npy", status_codes)
    np.savetxt(ROOT / "status_codes.csv", status_codes, fmt="%d", delimiter=",")
    np.save(ROOT / "n_both.npy", n_both)
    np.savetxt(ROOT / "n_both.csv", n_both, fmt="%d", delimiter=",")
    np.save(ROOT / "n_run.npy", n_run)
    np.savetxt(ROOT / "n_run.csv", n_run, fmt="%d", delimiter=",")
    np.save(ROOT / "runaway_fraction.npy", fraction)
    np.savetxt(ROOT / "runaway_fraction.csv", fraction, fmt="%.16e", delimiter=",")
    np.save(ROOT / "n_mag_only.npy", n_mag)
    np.savetxt(ROOT / "n_mag_only.csv", n_mag, fmt="%d", delimiter=",")
    np.save(ROOT / "n_check_only.npy", n_check)
    np.savetxt(ROOT / "n_check_only.csv", n_check, fmt="%d", delimiter=",")
    np.save(ROOT / "n_failed.npy", n_failed)
    np.savetxt(ROOT / "n_failed.csv", n_failed, fmt="%d", delimiter=",")
    plot = ROOT / "plot_table.py"
    plot.write_text(
        "import matplotlib.pyplot as plt\n"
        "import numpy as np\n"
        "cfg_status=np.load('status_codes.npy')\n"
        "frac=np.load('runaway_fraction.npy')\n"
        "fig,ax=plt.subplots(1,2,figsize=(12,5))\n"
        "im=ax[0].imshow(cfg_status,origin='lower',aspect='auto',vmin=0,vmax=3,cmap='viridis')\n"
        "ax[0].set_title('status: 0 active, 1 converged, 2 max_iter, 3 exhausted')\n"
        "ax[0].set_xlabel('stress index'); ax[0].set_ylabel('density index')\n"
        "fig.colorbar(im,ax=ax[0])\n"
        "im=ax[1].imshow(frac,origin='lower',aspect='auto',vmin=0,vmax=1,cmap='magma')\n"
        "ax[1].set_title('runaway fraction')\n"
        "ax[1].set_xlabel('stress index'); ax[1].set_ylabel('density index')\n"
        "fig.colorbar(im,ax=ax[1])\n"
        "fig.tight_layout(); fig.savefig('table_plot.png',dpi=150)\n",
        encoding="utf-8",
    )
    print(f"Wrote {table_path}")


if __name__ == "__main__":
    main()
