#!/usr/bin/env python3
import json
from pathlib import Path

from common import ROOT, load_config


def main():
    cfg = load_config()
    total = int(cfg["n_dens"]) * int(cfg["n_str"])
    active = []
    state_dir = ROOT / "state"
    for c in range(total):
        path = state_dir / f"{c}.json"
        if not path.is_file():
            active.append(c)
            continue
        with path.open("r", encoding="utf-8") as f:
            state = json.load(f)
        if state.get("status") == "active":
            active.append(c)
    print(",".join(str(c) for c in active))


if __name__ == "__main__":
    main()
