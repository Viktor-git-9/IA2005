#!/usr/bin/env python3
import argparse
import os
import re
import sys
from pathlib import Path

import numpy as np


def read_namelist(path):
    text = path.read_text(encoding="utf-8")
    n_asp = int(re.search(r"n_asp\s*=\s*(\d+)", text).group(1))
    stress_match = re.search(r"stress_value\s*=\s*([^\n,]+)", text)
    density_match = re.search(r"crack_density\s*=\s*([^\n,]+)", text)
    stress = float(stress_match.group(1).lower().replace("d", "e").split()[0])
    density = float(density_match.group(1).lower().replace("d", "e").split()[0])
    return n_asp, stress, density


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("case_folder")
    parser.add_argument("output_folder")
    parser.add_argument("--crash-after", type=int, default=0)
    parser.add_argument("--disagree", action="store_true")
    args = parser.parse_args()
    case_dir = Path(args.case_folder)
    out_dir = Path(args.output_folder)
    out_dir.mkdir(parents=True, exist_ok=True)
    n_asp, stress, density = read_namelist(case_dir / "case.nml")
    rng = np.random.default_rng((args.crash_after * 1000003) +
                                 n_asp * 1009 + int(abs(stress) % 100000))
    stress_factor = min(1.0, max(0.05, stress / 5.0e6))
    density_factor = min(1.0, max(0.05, density / 1.2e-2))
    runaway_probability = 0.25 * stress_factor + 0.45 * density_factor
    runaway_probability = min(0.95, max(0.05, runaway_probability))
    rng2 = np.random.default_rng(n_asp + int(abs(stress)))
    mags = rng.uniform(2.8, 4.8, n_asp)
    checks = (rng2.random(n_asp) < runaway_probability).astype(np.int32)
    if args.disagree:
        for i in range(min(n_asp, 3)):
            mags[i] = 4.0 if i % 2 == 0 else 3.0
            checks[i] = 0 if i % 2 == 0 else 1
    limit = n_asp
    if args.crash_after > 0:
        limit = min(args.crash_after, n_asp)
    mag_path = out_dir / "eventMagnitudes.txt"
    chk_path = out_dir / "runawayChecks.txt"
    with mag_path.open("w", encoding="utf-8") as mf, chk_path.open("w", encoding="utf-8") as cf:
        for i in range(limit):
            mf.write(f"{mags[i]:.16e}\n")
            cf.write(f"{checks[i]}\n")
            mf.flush()
            cf.flush()
    if args.crash_after > 0 and limit < n_asp:
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
