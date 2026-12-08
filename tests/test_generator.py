import json
import os

import numpy as np

from case_generator import (
    DEFAULT_BIN_EDGES,
    caseIndex,
    caseIndexInverse,
    cover_to_bin_index,
    generate_cases,
    makeConversions,
    plotHistoCum,
    saveAsperities,
    truncate_placed_asperities,
)


def test_case_index_round_trip():
    for order in ("map_fastest", "stress_fastest"):
        for m in range(1, 6):
            for s in range(1, 7):
                case_id = caseIndex(m, s, 30, 6, order=order)
                inv = caseIndexInverse(case_id, 30, 6, order=order)
                assert inv == (m, s)


def test_cover_bin_last_edge_inclusive():
    assert cover_to_bin_index(0.8, DEFAULT_BIN_EDGES) == 5
    assert cover_to_bin_index(0.7, DEFAULT_BIN_EDGES) == 5
    assert cover_to_bin_index(0.699999, DEFAULT_BIN_EDGES) == 4
    assert cover_to_bin_index(0.2, DEFAULT_BIN_EDGES) == 0


def test_maps_per_bin_accepts_shared_and_per_bin_counts():
    from case_generator.generator import _maps_per_bin_counts

    assert _maps_per_bin_counts(5, 3) == [5, 5, 5]
    assert _maps_per_bin_counts([1, 0, 3], 3) == [1, 0, 3]


def test_maps_per_bin_rejects_mismatched_or_invalid_counts():
    import pytest
    from case_generator.generator import _maps_per_bin_counts

    with pytest.raises(ValueError, match="sequence of 3 counts"):
        _maps_per_bin_counts([1, 2], 3)
    with pytest.raises(ValueError, match="non-negative integer"):
        _maps_per_bin_counts([1, -1, 2], 3)


def test_generate_binned_maps_fills_each_bin_to_its_requested_count(monkeypatch):
    import case_generator.generator as generator

    covers = iter([0.2, 0.7, 0.8])
    monkeypatch.setattr(generator, "_pilot_cover_curve", lambda config: (np.array([20]), np.array([0.5])))
    monkeypatch.setattr(generator, "_estimate_n_for_bin", lambda *args: 20)

    def build_map(n, config, map_index, bin_edges):
        cover = next(covers)
        bin_index = generator.cover_to_bin_index(cover, bin_edges)
        return generator.GeneratedMap(
            map_index=map_index,
            radii=np.array([20.0]),
            dc_vals=np.array([0.25]),
            dc_map=np.array([[1000.0, 1.0]]),
            x0=np.array([0.0]),
            y0=np.array([0.0]),
            rinis=np.array([3.35]),
            rinis_alt=np.array([3.35]),
            cover_ratio=cover,
            n_placed=1,
            bin_index=bin_index,
            bin_edges=np.asarray(bin_edges),
        )

    monkeypatch.setattr(generator, "_build_map_data_for_n", build_map)
    maps = generator._generate_binned_maps(
        {
            "mode": "vary_count",
            "cover_bin_edges": [0.0, 0.5, 1.0],
            "maps_per_bin": [1, 2],
            "n_max": 20,
            "max_attempts": 10,
        }
    )

    assert [map_entry.bin_index for map_entry in maps] == [0, 1, 1]
    assert [map_entry.map_index for map_entry in maps] == [1, 2, 3]


def test_stop_at_cover_truncates_placed_arrays():
    x0 = np.array([10.0, 11.0, 12.0])
    y0 = np.array([20.0, 21.0, 22.0])
    radii = np.array([80.0, 70.0, 60.0, 50.0, 40.0])
    rini = np.array([5.0, 4.0, 3.0, 2.0, 1.0])
    rini_alt = np.array([1.0, 1.0, 1.0, 1.0, 1.0])

    x_out, y_out, r_out, rini_out, rini_alt_out, n_placed = truncate_placed_asperities(x0, y0, radii, rini, rini_alt)
    assert n_placed == 3
    assert len(x_out) == len(y_out) == len(r_out) == len(rini_out) == len(rini_alt_out) == 3
    assert np.allclose(r_out, np.array([80.0, 70.0, 60.0]))


def test_trigger_indices_select_interval_uniformly_and_remain_radius_ordered():
    from case_generator.generator import _select_trigger_indices

    radii_m = np.array([40.0, 25.0, 24.0, 23.0, 22.0, 21.0, 20.0, 19.0])
    np.random.seed(42)
    indices = _select_trigger_indices(radii_m, r_c=20.0, r_cutoff=25.0, n_max=2)

    assert len(indices) == 3
    assert np.all(np.diff(indices) > 0)
    assert np.all((radii_m[indices] >= 20.0) & (radii_m[indices] <= 25.0))


def test_save_asperities_writes_aligned_complete_and_trigger_files(tmp_path):
    x0 = np.array([100.0, 200.0, 300.0, 400.0])
    y0 = np.array([101.0, 201.0, 301.0, 401.0])
    radii_el = np.array([10.0, 8.0, 6.0, 4.0])
    rinis = radii_el * 0.67
    rinis_alt = np.array([5.0, 5.0, 5.0, 5.0])
    magnitudes = np.array([3.0, 2.8, 2.5, 2.0])
    trigger_indices = np.array([1, 3])

    count = saveAsperities(
        x0,
        y0,
        radii_el,
        rinis,
        rinis_alt,
        magnitudes,
        str(tmp_path),
        trigger_indices,
    )

    assert count == 2
    assert np.array_equal(np.fromfile(tmp_path / "X0.bin"), x0)
    assert np.array_equal(np.fromfile(tmp_path / "Y0.bin"), y0)
    assert np.array_equal(np.fromfile(tmp_path / "Radii.bin"), radii_el)
    assert np.array_equal(np.fromfile(tmp_path / "X0_trig.bin"), x0[trigger_indices])
    assert np.array_equal(np.fromfile(tmp_path / "Y0_trig.bin"), y0[trigger_indices])
    assert np.array_equal(np.fromfile(tmp_path / "Radii_trig.bin"), radii_el[trigger_indices])
    assert np.allclose(np.fromfile(tmp_path / "Rinis.bin"), rinis[trigger_indices])
    assert np.array_equal(np.fromfile(tmp_path / "RinisAlt.bin"), rinis_alt[trigger_indices])
    assert np.allclose(np.loadtxt(tmp_path / "magnitudes.txt"), magnitudes[trigger_indices])
    assert np.allclose(np.loadtxt(tmp_path / "completeMagnitudes.txt"), magnitudes)
    assert np.loadtxt(tmp_path / "asperityCount.txt") == 2

def test_stress_state_b_value_invariance():
    delta_sigma_ref = 4.9e6
    conv_ref = makeConversions(delta_sigma_ref)
    r = np.array([20.0, 30.0, 40.0, 50.0])
    magnitudes_ref = conv_ref["moment2mag"](conv_ref["rad2moment"](r))
    m_c_ref = float(conv_ref["moment2mag"](conv_ref["rad2moment"](20.0)))
    from case_generator.generator import MLE_b_value
    b_ref, _ = MLE_b_value(magnitudes_ref, m_c_ref)

    for tau_ini in (4.7e6, 4.9e6, 5.5e6):
        conv = makeConversions(tau_ini)
        magnitudes = conv["moment2mag"](conv["rad2moment"](r))
        m_c = float(conv["moment2mag"](conv["rad2moment"](20.0)))
        b_val, a_val = MLE_b_value(magnitudes, m_c)
        assert np.isclose(b_val, b_ref, rtol=1e-12, atol=1e-12)
        assert a_val != 0


def test_plot_histo_cum_uses_complementary_log_ecdf():
    import matplotlib.pyplot as plt

    ax = plotHistoCum(
        [1.0, 2.0, 3.0],
        bins=[1.0, 2.0, 3.0],
        figLabels=["magnitude", "N"],
        figTitle="Magnitude exceedance curve",
        bVal=1.234,
    )
    try:
        assert ax.get_yscale() == "log"
        assert ax.get_figure()._suptitle.get_text() == "Magnitude exceedance curve"
        assert ax.get_figure().get_supxlabel() == "magnitude"
        assert ax.get_figure().get_supylabel() == "N"
        assert any("MLE b-value estimation: 1.234" in text.get_text() for text in ax.texts)
        assert len(ax.lines) == 1
    finally:
        plt.close(ax.get_figure())


def test_dc_plot_color_limits_follow_asperity_values():
    from case_generator.generator import _dc_plot_color_limits

    dc_map = np.array([[1000.0, 2.0], [4.0, 8.0]])
    vmin, vmax = _dc_plot_color_limits(dc_map)

    assert vmin == 2.0
    assert 8.0 < vmax < 1000.0


def test_field_plot_axes_have_element_labels():
    import matplotlib.pyplot as plt
    from case_generator.generator import _label_field_axes

    fig, ax = plt.subplots()
    try:
        _label_field_axes(ax)
        assert ax.get_xlabel() == "x [elements]"
        assert ax.get_ylabel() == "y [elements]"
    finally:
        plt.close(fig)


def test_generate_cases_creates_expected_files(tmp_path):
    cfg = {
        "n_max": 300,
        "maps_per_bin": 1,
        "pilot_points": 5,
        "pilot_repeats": 1,
        "tauIniList": [4.7e6, 4.8e6, 4.9e6, 5.1e6, 5.3e6, 5.5e6],
        "cover_bin_edges": np.array([0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8]),
        "mode": "vary_count",
        "max_attempts": 200,
        "safety_margin": 0.05,
        "r_cutoff": 25.0,
    }
    records = generate_cases(cfg, save_path=str(tmp_path / "cases"))
    assert len(records) == 36
    expected_maps = {}
    for rec in records:
        expected_maps.setdefault(rec["map_index"], rec)

    counts_file = tmp_path / "cases" / "asperityCounts.txt"
    cover_file = tmp_path / "cases" / "areaRatios.txt"
    b_values_file = tmp_path / "cases" / "bValues.txt"
    assert counts_file.exists()
    assert cover_file.exists()
    assert b_values_file.exists()

    map_records = [expected_maps[index] for index in sorted(expected_maps)]
    assert np.array_equal(
        np.atleast_1d(np.loadtxt(counts_file)),
        [rec["n_placed"] for rec in map_records],
    )
    assert np.allclose(
        np.atleast_1d(np.loadtxt(cover_file)),
        [rec["cover_ratio"] for rec in map_records],
    )
    assert np.allclose(
        np.atleast_1d(np.loadtxt(b_values_file)),
        [rec["b"] for rec in map_records],
    )

    for rec in records:
        case_dir = tmp_path / "cases" / str(rec["case_id"])
        assert case_dir.exists()
        assert (case_dir / "hetero.bin").exists()
        assert (case_dir / "stressField.bin").exists()
        assert (case_dir / "magnitudes.txt").exists()
        assert (case_dir / "completeMagnitudes.txt").exists()
        assert (case_dir / "X0_trig.bin").exists()
        assert (case_dir / "Y0_trig.bin").exists()
        assert (case_dir / "Radii_trig.bin").exists()
        assert (case_dir / "Radii.bin").exists()
        assert (case_dir / "case_info.json").exists()
        with open(case_dir / "case_info.json", "r", encoding="utf-8") as fp:
            payload = json.load(fp)
        assert payload["case_id"] == rec["case_id"]


def test_generate_cases_uses_configured_stress_count(tmp_path, monkeypatch):
    import case_generator.generator as generator

    dc_map = np.full((16, 16), 1000.0)
    dc_map[6:11, 6:11] = 2.0
    map_entries = [
        generator.GeneratedMap(
            map_index=1,
            radii=np.array([4.0, 3.0]),
            dc_vals=np.array([0.05, 0.04]),
            dc_map=dc_map.copy(),
            x0=np.array([8.0, 8.0]),
            y0=np.array([8.0, 8.0]),
            rinis=np.array([0.67, 0.5025]),
            rinis_alt=np.array([0.1675, 0.1675]),
            cover_ratio=0.1,
            n_placed=2,
            bin_index=0,
            bin_edges=np.array([0.0, 1.0]),
        ),
        generator.GeneratedMap(
            map_index=2,
            radii=np.array([5.0, 3.5]),
            dc_vals=np.array([0.06, 0.04]),
            dc_map=dc_map.copy(),
            x0=np.array([8.0, 8.0]),
            y0=np.array([8.0, 8.0]),
            rinis=np.array([0.8375, 0.58625]),
            rinis_alt=np.array([0.1675, 0.1675]),
            cover_ratio=0.2,
            n_placed=2,
            bin_index=0,
            bin_edges=np.array([0.0, 1.0]),
        ),
    ]
    monkeypatch.setattr(generator, "_generate_binned_maps", lambda config: map_entries)

    records = generate_cases(
        config={
            "tauIniList": [2.0e6, 3.0e6, 4.0e6],
            "tauYield": 5.0e6,
            "tauResi": 0.0,
            "r_c": 1.0,
            "ixmax": 16,
        },
        save_path=str(tmp_path / "cases"),
    )

    assert len(records) == 6
    assert [record["case_id"] for record in records] == [1, 3, 5, 2, 4, 6]
    assert {record["stress_index"] for record in records} == {1, 2, 3}
    for case_id in range(1, 7):
        assert (tmp_path / "cases" / str(case_id) / "case_info.json").exists()

    map_b_values = np.atleast_1d(np.loadtxt(tmp_path / "cases" / "bValues.txt"))
    assert np.allclose(
        map_b_values,
        [
            next(record["b"] for record in records if record["map_index"] == map_index and record["stress_index"] == 1)
            for map_index in (1, 2)
        ],
    )


def test_generate_cases_rejects_empty_stress_list(tmp_path):
    import pytest

    with pytest.raises(ValueError, match="at least one initial stress"):
        generate_cases(config={"tauIniList": []}, save_path=str(tmp_path / "cases"))


def test_random_seed_reproduces_generated_map_and_inputs(tmp_path):
    config = {
        "randomSeed": 12345,
        "tauIniList": [2.0e6],
        "tauYield": 5.0e6,
        "tauResi": 0.0,
        "mode": "stop_at_cover",
        "cover_bin_edges": [0.0, 1.0],
        "maps_per_bin": 1,
        "n_max": 20,
        "r_max": 40.0,
        "ixmax": 64,
    }

    generate_cases(config, save_path=str(tmp_path / "first"))
    generate_cases(config, save_path=str(tmp_path / "second"))

    for filename in ("hetero.bin", "stressField.bin", "X0.bin", "Y0.bin", "Rinis.bin", "RinisAlt.bin", "magnitudes.txt"):
        assert (tmp_path / "first" / "1" / filename).read_bytes() == (
            tmp_path / "second" / "1" / filename
        ).read_bytes()
    for filename in ("asperityCounts.txt", "areaRatios.txt", "bValues.txt"):
        assert (tmp_path / "first" / filename).read_bytes() == (
            tmp_path / "second" / filename
        ).read_bytes()


def test_random_seed_rejects_invalid_values(tmp_path):
    import pytest

    with pytest.raises(ValueError, match="randomSeed must be an integer"):
        generate_cases(config={"randomSeed": -1}, save_path=str(tmp_path / "cases"))
