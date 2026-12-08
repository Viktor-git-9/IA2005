import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))


def run_make_fixtures():
    subprocess.run([sys.executable, str(ROOT / "tests" / "make_test_maps.py")], check=True)


def test_fixture_ordering_and_wrap():
    run_make_fixtures()
    cfg = json.loads((ROOT / "tests" / "fixtures" / "config.json").read_text())
    cfg["map_dir_template"] = "tests/fixtures/heterogeneity/map_density_{k}"
    from common import convert_coordinates, load_order
    ix, iy = convert_coordinates(np.array([63.0, 64.0]), np.array([63.0, 64.0]), cfg)
    assert np.array_equal(ix, np.array([64, 1]))
    assert np.array_equal(iy, np.array([64, 1]))
    ids1, ix1, iy1, r1 = load_order(0, cfg)
    ids2, ix2, iy2, r2 = load_order(0, cfg)
    assert np.array_equal(ids1, ids2)
    assert np.array_equal(ix1, ix2)
    assert np.array_equal(iy1, iy2)
    assert np.array_equal(r1, r2)
    assert np.all((ix1 >= 1) & (ix1 <= cfg["m"]))
    assert np.all((iy1 >= 1) & (iy1 <= cfg["m"]))


def test_periodic_numpy_frames():
    m = 64
    n = 16
    y, x = np.mgrid[1:m + 1, 1:m + 1]
    dc = x + 1000 * y
    for ix, iy in [(1, 1), (64, 64), (1, 32), (32, 64)]:
        iw = (ix - 1 - n // 2 + np.arange(n)) % m
        jw = (iy - 1 - n // 2 + np.arange(n)) % m
        frame = dc[np.ix_(jw, iw)]
        assert frame.shape == (n, n)
        assert np.any(frame == dc[iy - 1, ix - 1])


def test_mock_loop_and_pending(tmp_path):
    run_make_fixtures()
    (tmp_path / "scripts").mkdir()
    for source in (ROOT / "scripts").glob("*.py"):
        shutil.copy2(source, tmp_path / "scripts" / source.name)
    for name in ("runCombos.sh",):
        shutil.copy2(ROOT / name, tmp_path / name)
    cfg = json.loads((ROOT / "tests" / "fixtures" / "config.json").read_text())
    cfg["map_dir_template"] = "heterogeneity/map_density_{k}"
    (tmp_path / "config.json").write_text(json.dumps(cfg), encoding="utf-8")
    shutil.copytree(ROOT / "tests" / "fixtures" / "heterogeneity",
                    tmp_path / "heterogeneity")
    env = os.environ.copy()
    mock = tmp_path / "scripts" / "mock_executable.py"
    mock.chmod(0o755)
    env["EXEC"] = str(mock)
    env["SLURM_ARRAY_TASK_ID"] = "0"
    result = subprocess.run(
        ["bash", "runCombos.sh"], cwd=tmp_path, env=env,
        text=True, capture_output=True,
    )
    assert result.returncode == 0, result.stderr
    state = json.loads((tmp_path / "state" / "0.json").read_text())
    assert state["status"] in ("converged", "max_iter", "exhausted")
