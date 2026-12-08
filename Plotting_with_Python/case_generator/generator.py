from __future__ import annotations

import json
import os
from dataclasses import dataclass
from typing import Any, Dict, Iterable, List, Sequence, Tuple

import matplotlib
from matplotlib.colors import LogNorm
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

DEFAULT_BIN_EDGES = np.array([0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8], dtype=float)


# ---------------------------------------------------------------------------
# Reference helpers copied/adapted from Asperity_Sampler_Probability.py
# ---------------------------------------------------------------------------

def createAsperity(DcMap, asperityDc, asperityRadius, asperityLocation):
    """Set the Dc value inside a circular asperity, respecting the original logic."""
    x0 = int(asperityLocation[0])
    y0 = int(asperityLocation[1])
    radius = float(asperityRadius)
    i_min = max(0, int(x0 - radius) - 1)
    i_max = min(DcMap.shape[0], int(x0 + radius) + 1)
    j_min = max(0, int(y0 - radius) - 1)
    j_max = min(DcMap.shape[1], int(y0 + radius) + 1)
    for i in range(i_min, i_max, 1):
        for j in range(j_min, j_max, 1):
            rad = np.sqrt((i - asperityLocation[0]) ** 2 + (j - asperityLocation[1]) ** 2)
            if rad <= radius and DcMap[i, j] > asperityDc:
                DcMap[i, j] = asperityDc
    return DcMap


def findBreakableArea(data, backgroundValue):
    totalArea = data.size
    backgroundArea = np.count_nonzero(data == backgroundValue)
    breakableArea = totalArea - backgroundArea
    areaRatio = breakableArea / totalArea
    return breakableArea, areaRatio


def MLE_b_value(magnitudes, cutoffMagnitude):
    magnitudes = np.asarray(magnitudes, dtype=float)
    MLE_b = np.log10(np.exp(1)) / (np.mean(magnitudes) - cutoffMagnitude)
    MLE_b = MLE_b * (len(magnitudes) - 1) / len(magnitudes)
    MLE_a = np.log10(len(magnitudes)) + MLE_b * cutoffMagnitude
    return MLE_b, MLE_a


def plotHistoCum(data, bins, figLabels=None, figTitle=None, figSubTitle=None, bVal=None):
    """Plot the complementary empirical CDF of magnitudes on a logarithmic y-axis."""
    data = np.asarray(data, dtype=float)
    if data.size == 0:
        raise ValueError("data must contain at least one magnitude")

    fig = plt.figure(figsize=(6, 8))
    ax = fig.add_subplot(1, 1, 1)
    ax.ecdf(data, complementary=True)
    ax.set_yscale("log", base=10)

    if figLabels is not None:
        fig.supxlabel(figLabels[0])
        fig.supylabel(figLabels[1])

    if figTitle is not None:
        fig.suptitle(figTitle, fontsize=16)
        if figSubTitle is not None:
            ax.set_title(figSubTitle, fontsize=12)

    if bVal is not None:
        ax.text(
            0.5,
            0.8,
            f"MLE b-value estimation: {bVal}",
            transform=ax.transAxes,
            fontsize=8,
            verticalalignment="top",
        )

    ax.grid(True)
    return ax


def _dc_plot_color_limits(dc_map, background_value=1000.0):
    dc_map = np.asarray(dc_map, dtype=float)
    asperity_values = dc_map[np.isfinite(dc_map) & (dc_map < background_value)]
    if asperity_values.size == 0:
        raise ValueError("Dc map contains no finite asperity values below the background value")

    dc_min = float(np.min(asperity_values))
    dc_max = float(np.max(asperity_values))
    background_gap = background_value - dc_max
    scale_margin = max((dc_max - dc_min) * 0.1, np.finfo(float).eps * max(abs(dc_max), 1.0))
    dc_plot_max = dc_max + min(scale_margin, background_gap * 0.5)
    return dc_min, dc_plot_max


def _label_field_axes(ax):
    ax.set_xlabel("x [elements]")
    ax.set_ylabel("y [elements]")


def S_value(tau_ini, tau_yield, tau_resi):
    return (tau_yield - tau_ini) / (tau_ini - tau_resi)


def cdf_inverse(u, b=1.5, r_c=20.0):
    u = np.asarray(u, dtype=float)
    u = np.clip(u, 1e-12, 1.0 - 1e-12)
    return r_c * (1.0 - u) ** (-1.0 / (2.0 * b))


def DcMapGenerator(ixmax, DcVals, radii, coverRatioLimit, homogenization=False):
    """Generate the Dc map following the original script's placement rules."""
    backgroundVal = 1000.0
    homoVal = 0.3
    DcMap = np.zeros((ixmax, ixmax), dtype=float) + backgroundVal
    X0 = []
    Y0 = []
    ratioReached = 0
    radii = np.asarray(radii, dtype=float)
    DcVals = np.asarray(DcVals, dtype=float)
    order = np.argsort(radii)[::-1]
    radii = radii[order]
    DcVals = DcVals[order]

    coverInfo = (0, 0.0)
    for irad, rad in enumerate(radii):
        asperityDc = DcVals[irad]
        check = 0
        while check == 0:
            proposedLocation = np.random.uniform(0.0, ixmax, 2)
            if (
                proposedLocation[0] - rad < 1
                or proposedLocation[0] + rad > ixmax
                or proposedLocation[1] - rad < 1
                or proposedLocation[1] + rad > ixmax
            ):
                continue
            location = proposedLocation
            DcMap = createAsperity(DcMap, asperityDc, rad, location)
            check = 1
            X0.append(float(proposedLocation[0]))
            Y0.append(float(proposedLocation[1]))

        coverInfo = findBreakableArea(DcMap, backgroundVal)
        if coverInfo[1] >= coverRatioLimit:
            ratioReached = 1
            break

    X0 = np.asarray(X0, dtype=float)
    Y0 = np.asarray(Y0, dtype=float)
    if homogenization:
        DcMap[:, :] = homoVal
    return DcMap, X0, Y0, ratioReached, irad, coverInfo[1]


def stressFieldGenerator(ixmax, X0, Y0, radii, stressParams):
    """Generate a stress field with the same original logic and conventions."""
    stressParams = np.asarray(stressParams, dtype=float) * 1e-6
    backgroundVal = stressParams[0]
    stressField = np.zeros((ixmax, ixmax), dtype=float) + backgroundVal

    for irad, aspRad in enumerate(radii):
        stressVal = backgroundVal
        x0 = X0[irad]
        y0 = Y0[irad]
        i_min = max(0, int(x0 - aspRad) - 1)
        i_max = min(ixmax, int(x0 + aspRad) + 1)
        j_min = max(0, int(y0 - aspRad) - 1)
        j_max = min(ixmax, int(y0 + aspRad) + 1)
        for i in range(i_min, i_max, 1):
            for j in range(j_min, j_max, 1):
                rad = np.sqrt((i - x0) ** 2 + (j - y0) ** 2)
                if rad <= aspRad:
                    stressField[i, j] = stressVal
    return stressField


def stressFieldFactory(ixmax, X0, Y0, radii_el, stressParams):
    """Factory interface for stress-field generation that can be replaced by more complex models."""
    return stressFieldGenerator(ixmax, X0, Y0, radii_el, stressParams)


def makeConversions(delta_sigma):
    """Create the conversion lambdas from delta_sigma without module-level globals."""
    delta_sigma = float(delta_sigma)
    if delta_sigma <= 0:
        raise ValueError(f"delta_sigma must be > 0, got {delta_sigma!r}")

    def rad2moment(r):
        return (16.0 / 7.0) * delta_sigma * np.asarray(r, dtype=float) ** 3

    def moment2mag(M):
        return (np.log10(np.asarray(M, dtype=float)) - 9.1) / 1.5

    def mag2moment(m):
        return 10.0 ** (1.5 * np.asarray(m, dtype=float) + 9.1)

    def moment2rad(M):
        return ((7.0 / (16.0 * delta_sigma)) * np.asarray(M, dtype=float)) ** (1.0 / 3.0)

    return {"rad2moment": rad2moment, "moment2mag": moment2mag, "mag2moment": mag2moment, "moment2rad": moment2rad}


def saveAsperities(
    X0,
    Y0,
    R,
    Rinis,
    RinisAlt,
    magnitudes,
    outDir,
    trigger_indices,
):
    """Save complete and selected trigger asperity arrays in aligned descending-radius order."""
    os.makedirs(outDir, exist_ok=True)
    X0 = np.asarray(X0, dtype=float)
    Y0 = np.asarray(Y0, dtype=float)
    R = np.asarray(R, dtype=float)
    Rinis = np.asarray(Rinis, dtype=float)
    RinisAlt = np.asarray(RinisAlt, dtype=float)
    magnitudes = np.asarray(magnitudes, dtype=float)
    trigger_indices = np.asarray(trigger_indices, dtype=int)
    arrays = (X0, Y0, R, Rinis, RinisAlt, magnitudes)
    if any(array.ndim != 1 or len(array) != len(R) for array in arrays):
        raise ValueError("Coordinates, radii, nucleation radii, and magnitudes must have matching 1D lengths")
    if trigger_indices.ndim != 1 or np.any(trigger_indices < 0) or np.any(trigger_indices >= len(R)):
        raise ValueError("trigger_indices must be valid indices into the complete asperity arrays")
    if len(np.unique(trigger_indices)) != len(trigger_indices):
        raise ValueError("trigger_indices must not contain duplicates")

    X0.tofile(os.path.join(outDir, "X0.bin"))
    Y0.tofile(os.path.join(outDir, "Y0.bin"))
    R.tofile(os.path.join(outDir, "Radii.bin"))
    np.savetxt(os.path.join(outDir, "completeMagnitudes.txt"), magnitudes, delimiter=",")

    X0[trigger_indices].tofile(os.path.join(outDir, "X0_trig.bin"))
    Y0[trigger_indices].tofile(os.path.join(outDir, "Y0_trig.bin"))
    R[trigger_indices].tofile(os.path.join(outDir, "Radii_trig.bin"))
    Rinis[trigger_indices].tofile(os.path.join(outDir, "Rinis.bin"))
    RinisAlt[trigger_indices].tofile(os.path.join(outDir, "RinisAlt.bin"))
    np.savetxt(os.path.join(outDir, "magnitudes.txt"), magnitudes[trigger_indices], delimiter=",")

    asperityCount = len(trigger_indices)
    np.savetxt(os.path.join(outDir, "asperityCount.txt"), [asperityCount], delimiter=",")
    print(f"Preparing {asperityCount} trigger asperities.")
    return asperityCount


def _select_trigger_indices(radii_m, r_c, r_cutoff, n_max):
    """Select up to N_max asperities uniformly from the configured radius interval."""
    radii_m = np.asarray(radii_m, dtype=float)
    if radii_m.ndim != 1:
        raise ValueError("radii_m must be a one-dimensional array")
    if n_max is not None and (
        isinstance(n_max, (bool, np.bool_))
        or not isinstance(n_max, (int, np.integer))
        or n_max < 0
    ):
        raise ValueError("N_max must be a non-negative integer or None")

    candidates = np.flatnonzero((radii_m >= r_c) & (radii_m <= r_cutoff))
    if n_max is not None:
        target_count = int(n_max)
        if len(candidates) > target_count:
            candidates = np.random.choice(candidates, size=target_count, replace=False)

    return np.sort(candidates)


def truncate_placed_asperities(X0, Y0, radii, Rinis, RinisAlt):
    """Discard any extra asperities that were never placed when a target cover was reached early."""
    n_placed = min(len(X0), len(Y0), len(radii), len(Rinis), len(RinisAlt))
    return (
        np.asarray(X0, dtype=float)[:n_placed],
        np.asarray(Y0, dtype=float)[:n_placed],
        np.asarray(radii, dtype=float)[:n_placed],
        np.asarray(Rinis, dtype=float)[:n_placed],
        np.asarray(RinisAlt, dtype=float)[:n_placed],
        n_placed,
    )


def cover_to_bin_index(cover, bin_edges=None):
    """Map a realized cover ratio to the bin index.

    The final upper edge is inclusive so a cover of 0.8 lands in the last bin [0.7, 0.8].
    """
    if bin_edges is None:
        bin_edges = DEFAULT_BIN_EDGES
    edges = np.asarray(bin_edges, dtype=float)
    if edges.ndim != 1 or len(edges) < 2:
        raise ValueError("bin_edges must be a 1D array with at least two values")
    if cover < edges[0] or cover > edges[-1]:
        return None
    idx = int(np.searchsorted(edges, cover, side="right") - 1)
    if idx >= len(edges) - 1:
        idx = len(edges) - 2
    return idx


# ---------------------------------------------------------------------------
# Case indexing helpers
# ---------------------------------------------------------------------------

def caseIndex(m, s, nMaps, nStress, order="map_fastest"):
    """Return the enumerated case number for map index m and stress index s."""
    if m < 1 or s < 1 or nMaps < 1 or nStress < 1:
        raise ValueError("m, s, nMaps and nStress must be positive integers")
    if order == "map_fastest":
        return (s - 1) * nMaps + m
    if order == "stress_fastest":
        return (m - 1) * nStress + s
    raise ValueError(f"Unknown enumerationOrder {order!r}; expected 'map_fastest' or 'stress_fastest'")


def caseIndexInverse(case_id, nMaps, nStress, order="map_fastest"):
    """Inverse of caseIndex for the supported enumeration orders."""
    if case_id < 1 or nMaps < 1 or nStress < 1:
        raise ValueError("case_id, nMaps and nStress must be positive integers")
    if order == "map_fastest":
        s = (case_id - 1) // nMaps + 1
        m = (case_id - 1) % nMaps + 1
        return m, s
    if order == "stress_fastest":
        m = (case_id - 1) // nStress + 1
        s = (case_id - 1) % nStress + 1
        return m, s
    raise ValueError(f"Unknown enumerationOrder {order!r}; expected 'map_fastest' or 'stress_fastest'")


# ---------------------------------------------------------------------------
# Map generation and validation helpers
# ---------------------------------------------------------------------------

@dataclass
class GeneratedMap:
    map_index: int
    radii: np.ndarray
    dc_vals: np.ndarray
    dc_map: np.ndarray
    x0: np.ndarray
    y0: np.ndarray
    rinis: np.ndarray
    rinis_alt: np.ndarray
    cover_ratio: float
    n_placed: int
    bin_index: int
    bin_edges: np.ndarray


def _maps_per_bin_counts(value, n_bins):
    """Expand a shared map count or validate one count per cover-ratio bin."""
    counts = np.asarray(value)
    if counts.ndim == 0:
        counts = np.full(n_bins, counts.item())
    elif counts.ndim != 1 or len(counts) != n_bins:
        raise ValueError(f"maps_per_bin must be a scalar or a sequence of {n_bins} counts")

    validated = []
    for index, count in enumerate(counts):
        try:
            numeric_count = float(count)
        except (TypeError, ValueError):
            raise ValueError(f"maps_per_bin entry {index} must be a non-negative integer") from None
        if (
            isinstance(count, (bool, np.bool_))
            or not np.isscalar(count)
            or not np.isfinite(numeric_count)
            or int(numeric_count) != numeric_count
            or numeric_count < 0
        ):
            raise ValueError(f"maps_per_bin entry {index} must be a non-negative integer")
        validated.append(int(numeric_count))
    return validated


def _pilot_cover_curve(config):
    n_values = np.geomspace(max(config.get("pilot_min_n", 20), 5), float(config.get("n_max", 400)), num=config.get("pilot_points", 10))
    n_values = np.unique(np.round(n_values).astype(int))
    increments = config.get("pilot_repeats", 3)
    cover_samples = []
    for n in n_values:
        values = []
        for _ in range(increments):
            radii = cdf_inverse(np.random.random(n), b=config.get("b", 1.5), r_c=config.get("r_c", 20.0))
            radii = np.clip(radii, None, config.get("r_max", 400.0))
            dc_vals = 0.05 * radii / 4.0
            dc_map, x0, y0, _, _, cover = DcMapGenerator(
                config.get("ixmax", 256), dc_vals, radii / 4.0, coverRatioLimit=1.0, homogenization=False
            )
            values.append(float(cover))
        cover_samples.append(np.mean(values))
    return n_values, np.asarray(cover_samples, dtype=float)


def _estimate_n_for_bin(bin_index, bin_edges, pilot_counts, pilot_cover, config):
    bin_lower = float(bin_edges[bin_index])
    bin_upper = float(bin_edges[bin_index + 1])
    mid_cover = 0.5 * (bin_lower + bin_upper)
    if np.all(pilot_cover < mid_cover):
        return int(min(config.get("n_max", 400), max(config.get("pilot_min_n", 20), int(pilot_counts[-1]))))
    n_est = np.interp(mid_cover, pilot_cover, pilot_counts, left=pilot_counts[0], right=pilot_counts[-1])
    safety = config.get("safety_margin", 0.1)
    if bin_lower > 0:
        n_est = max(float(n_est) * (1.0 - safety), float(pilot_counts[0]))
    return int(np.clip(int(round(n_est)), max(10, int(config.get("pilot_min_n", 20))), int(config.get("n_max", 400))))


def _generate_map_for_n(n, config):
    radii = cdf_inverse(np.random.random(n), b=config.get("b", 1.5), r_c=config.get("r_c", 20.0))
    radii = np.clip(radii, None, config.get("r_max", 400.0))
    dc_vals = 0.05 * radii / 4.0
    dc_map, x0, y0, _, _, cover_ratio = DcMapGenerator(
        config.get("ixmax", 256), dc_vals, radii / 4.0, coverRatioLimit=config.get("coverRatioLimit", 1.0), homogenization=False
    )
    return {"radii": radii, "dc_vals": dc_vals, "dc_map": dc_map, "x0": x0, "y0": y0, "cover_ratio": float(cover_ratio), "n_placed": len(x0)}


def _build_map_data_for_n(n, config, map_index, bin_edges):
    payload = _generate_map_for_n(n, config)
    radii = np.asarray(payload["radii"])  # original sampled radii before truncation
    x0 = np.asarray(payload["x0"], dtype=float)
    y0 = np.asarray(payload["y0"], dtype=float)
    r_desc = np.sort(radii)[::-1]
    if len(x0) < len(r_desc):
        x0, y0, r_desc, rini, rini_alt, n_placed = truncate_placed_asperities(x0, y0, r_desc, (0.67 * r_desc) / 4.0, np.full(len(r_desc), 0.67 * config.get("r_c", 20.0) / 4.0))
    else:
        rini = (0.67 * r_desc) / 4.0
        rini_alt = np.full(len(r_desc), 0.67 * config.get("r_c", 20.0) / 4.0)
        n_placed = len(r_desc)
    cover = float(payload["cover_ratio"])
    bin_index = cover_to_bin_index(cover, bin_edges)
    if bin_index is None:
        bin_index = -1
    return GeneratedMap(
        map_index=map_index,
        radii=r_desc,
        dc_vals=0.05 * r_desc / 4.0,
        dc_map=np.array(payload["dc_map"], copy=True),
        x0=x0,
        y0=y0,
        rinis = rini,
        rinis_alt = rini_alt,
        cover_ratio=cover,
        n_placed=n_placed,
        bin_index=bin_index,
        bin_edges=np.asarray(bin_edges, dtype=float),
    )


def _generate_binned_maps(config):
    """Create maps whose realized cover ratios fall into the configured bins.

    Mode 'vary_count' is the default mode: use a pilot calibration to estimate the mean cover-vs-N curve,
    then choose N values targeted at each bin while allowing spillover into adjacent open bins.
    """
    mode = config.get("mode", "vary_count")
    bin_edges = np.asarray(config.get("cover_bin_edges", DEFAULT_BIN_EDGES), dtype=float)
    maps_per_bin = _maps_per_bin_counts(config.get("maps_per_bin", 5), len(bin_edges) - 1)
    n_max = int(config.get("n_max", 400))
    max_attempts = int(config.get("max_attempts", 2000))
    bins = {idx: [] for idx in range(len(bin_edges) - 1)}
    bin_best = {idx: {"cover": -np.inf, "n": None} for idx in range(len(bin_edges) - 1)}

    if mode == "stop_at_cover":
        for idx in range(len(bin_edges) - 1):
            lower = float(bin_edges[idx])
            upper = float(bin_edges[idx + 1])
            attempts = 0
            while len(bins[idx]) < maps_per_bin[idx]:
                attempts += 1
                if attempts > max_attempts:
                    raise RuntimeError(
                        f"Could not fill bin [{lower}, {upper}) in stop_at_cover mode; "
                        f"best cover seen was {bin_best[idx]['cover']} at N={bin_best[idx]['n']}"
                    )
                target = float(np.random.uniform(lower, upper))
                cfg = dict(config)
                cfg["coverRatioLimit"] = target
                map_entry = _build_map_data_for_n(max(20, min(n_max, int(np.random.uniform(20, n_max)))), cfg, sum(len(v) for v in bins.values()) + 1, bin_edges)
                cover = map_entry.cover_ratio
                assigned = cover_to_bin_index(cover, bin_edges)
                if assigned is None or assigned < 0:
                    continue
                if assigned == idx:
                    bins[idx].append(map_entry)
                elif len(bins[assigned]) < maps_per_bin[assigned]:
                    bins[assigned].append(map_entry)
                if cover > bin_best[idx]["cover"]:
                    bin_best[idx] = {"cover": cover, "n": int(max(10, min(n_max, map_entry.n_placed)))}
        return [item for group in [bins[i] for i in range(len(bin_edges) - 1)] for item in group]

    if mode != "vary_count":
        raise ValueError(f"Unsupported generation mode {mode!r}; expected 'vary_count' or 'stop_at_cover'")

    pilot_counts, pilot_cover = _pilot_cover_curve(config)
    for idx in range(len(bin_edges) - 1):
        lower = float(bin_edges[idx])
        upper = float(bin_edges[idx + 1])
        attempts = 0
        while len(bins[idx]) < maps_per_bin[idx]:
            attempts += 1
            if attempts > max_attempts:
                raise RuntimeError(
                    f"Could not fill bin [{lower}, {upper}) in vary_count mode; best cover seen was {bin_best[idx]['cover']} at N={bin_best[idx]['n']}"
                )
            target_n = _estimate_n_for_bin(idx, bin_edges, pilot_counts, pilot_cover, config)
            n = max(20, min(n_max, int(target_n + np.random.randint(-15, 16))))
            map_entry = _build_map_data_for_n(n, config, sum(len(v) for v in bins.values()) + 1, bin_edges)
            cover = map_entry.cover_ratio
            assigned = cover_to_bin_index(cover, bin_edges)
            if assigned is None or assigned < 0:
                continue
            if cover > bin_best[idx]["cover"]:
                bin_best[idx] = {"cover": cover, "n": n}
            if assigned == idx and len(bins[idx]) < maps_per_bin[idx]:
                bins[idx].append(map_entry)
            elif assigned in bins and len(bins[assigned]) < maps_per_bin[assigned]:
                bins[assigned].append(map_entry)
    maps = [map_entry for group in [bins[i] for i in range(len(bin_edges) - 1)] for map_entry in group]
    maps.sort(key=lambda item: item.bin_index)
    for offset, item in enumerate(maps):
        item.map_index = offset + 1
    return maps


def _stress_state_data(map_entry, stress_index, config):
    tau_ini_list = np.asarray(config["tauIniList"], dtype=float)
    tau_ini = float(tau_ini_list[stress_index - 1])
    tau_yield = float(config.get("tauYield", 5.0e6))
    tau_resi = float(config.get("tauResi", 0.0))
    delta_sigma = tau_ini - tau_resi
    if delta_sigma <= 0:
        raise ValueError(f"tau_ini={tau_ini} and tau_resi={tau_resi} give delta_sigma <= 0")
    conv = makeConversions(delta_sigma)
    rad2moment = conv["rad2moment"]
    moment2mag = conv["moment2mag"]
    r_c = float(config.get("r_c", 20.0))
    m_c = float(moment2mag(rad2moment(r_c)))
    radii = np.asarray(map_entry.radii, dtype=float)
    magnitudes = moment2mag(rad2moment(radii))
    magnitudes_sorted = np.sort(magnitudes)[::-1]
    b_val, a_val = MLE_b_value(magnitudes, m_c)
    stress_params = np.array([tau_ini, tau_yield, tau_resi], dtype=float)
    stress_field = stressFieldFactory(config.get("ixmax", 256), map_entry.x0, map_entry.y0, map_entry.radii, stress_params)
    stress_field = np.transpose(stress_field)
    return {
        "tau_ini": tau_ini,
        "tau_yield": tau_yield,
        "tau_resi": tau_resi,
        "stress_params": stress_params,
        "delta_sigma": delta_sigma,
        "S_value": S_value(tau_ini, tau_yield, tau_resi),
        "m_c": m_c,
        "a": float(a_val),
        "b": float(b_val),
        "magnitudes": magnitudes,
        "magnitudes_sorted": magnitudes_sorted,
        "stress_field": stress_field,
        "rad2moment": rad2moment,
        "moment2mag": moment2mag,
    }


def generate_cases(config=None, save_path="generated_cases"):
    """Generate all case folders for the requested map and stress-state combinations.

    Map bins are filled according to realized cover ratio, and each map is combined with every stress state
    in ``tauIniList``. Case directories are enumerated according to the requested order.
    ``maps_per_bin`` may be one shared count or a sequence with one count for each interval in
    ``cover_bin_edges``.
    Trigger asperities are sampled uniformly from radii between ``r_c`` and ``r_cutoff``; if ``N_max``
    is set, at most ``N_max`` are selected. Lowercase ``n_max`` separately limits map-generation counts.
    Set ``randomSeed`` to an integer to seed NumPy's legacy random stream and reproduce the generated ensemble.
    The output root also receives ``asperityCounts.txt``, ``areaRatios.txt``, and ``bValues.txt``,
    with one entry per map in enumerated map order.
    """
    if config is None:
        config = {}
    config = dict(config)
    random_seed = config.get("randomSeed")
    if random_seed is not None:
        if (
            isinstance(random_seed, (bool, np.bool_))
            or not isinstance(random_seed, (int, np.integer))
            or not 0 <= random_seed <= np.iinfo(np.uint32).max
        ):
            raise ValueError("randomSeed must be an integer between 0 and 2**32 - 1, or None")
        np.random.seed(int(random_seed))

    save_path = os.path.abspath(save_path)
    os.makedirs(save_path, exist_ok=True)

    ixmax = int(config.get("ixmax", 256))
    tau_ini_list = np.asarray(config.get("tauIniList", [4.7e6, 4.8e6, 4.9e6, 5.1e6, 5.3e6, 5.5e6]), dtype=float)
    if tau_ini_list.ndim != 1 or tau_ini_list.size == 0:
        raise ValueError("tauIniList must contain at least one initial stress value")
    config.setdefault("tauIniList", tau_ini_list)
    config.setdefault("tauYield", 5.0e6)
    config.setdefault("tauResi", 0.0)
    config.setdefault("b", 1.5)
    config.setdefault("r_c", 20.0) # default 20.0 m
    config.setdefault("r_max", 400.0) # default 400.0 m
    config.setdefault("ixmax", ixmax)
    config.setdefault("mode", "vary_count")
    config.setdefault("maps_per_bin", 5)
    config.setdefault("cover_bin_edges", DEFAULT_BIN_EDGES)
    config.setdefault("n_max", 400)
    config.setdefault("enumerationOrder", "map_fastest")
    config.setdefault("r_cutoff", 25.0)
    config.setdefault("N_max", None)
    if config["N_max"] is not None and (
        isinstance(config["N_max"], bool)
        or int(config["N_max"]) != config["N_max"]
        or config["N_max"] < 0
    ):
        raise ValueError("N_max must be a non-negative integer or None")
    if config["N_max"] is not None:
        config["N_max"] = int(config["N_max"])

    if config["mode"] not in {"vary_count", "stop_at_cover"}:
        raise ValueError("mode must be either 'vary_count' or 'stop_at_cover'")

    maps = _generate_binned_maps(config)
    n_maps = len(maps)
    n_stress = len(tau_ini_list)
    case_records = []
    map_asp_counts = []
    map_cover_ratios = []
    map_b_values = []

    for map_index, map_entry in enumerate(maps, 1):
        map_positions = np.asarray(map_entry.radii, dtype=float)
        if len(map_positions) == 0:
            raise ValueError(f"Map {map_index} produced no asperities; cannot proceed")
        map_asp_counts.append(len(map_entry.radii))
        map_cover_ratios.append(float(map_entry.cover_ratio))
        trigger_indices = _select_trigger_indices(
            map_entry.radii,
            config.get("r_c", 20.0),
            config.get("r_cutoff", 25.0),
            config["N_max"],
        )
        for stress_index in range(1, n_stress + 1):
            case_id = caseIndex(map_index, stress_index, n_maps, n_stress, config["enumerationOrder"])
            case_dir = os.path.join(save_path, str(case_id))
            os.makedirs(case_dir, exist_ok=True)
            base_info = {
                "case_id": case_id,
                "map_index": map_index,
                "stress_index": stress_index,
                "enumerationOrder": config["enumerationOrder"],
                "bin_index": map_entry.bin_index,
                "cover_ratio": float(map_entry.cover_ratio),
                "n_placed": int(map_entry.n_placed),
            }
            stress_info = _stress_state_data(map_entry, stress_index, config)
            if stress_index == 1:
                map_b_values.append(float(stress_info["b"]))
            dc_map = np.asarray(map_entry.dc_map, dtype=float)
            dc_map = np.transpose(dc_map)
            dc_map.tofile(os.path.join(case_dir, "hetero.bin"))
            stress_field = np.asarray(stress_info["stress_field"], dtype=float)
            stress_field.tofile(os.path.join(case_dir, "stressField.bin"))

            x0 = np.asarray(map_entry.x0, dtype=float)
            y0 = np.asarray(map_entry.y0, dtype=float)
            r_sorted = np.asarray(map_entry.radii, dtype=float)
            rini = np.asarray(map_entry.rinis, dtype=float)
            rini_alt = np.asarray(map_entry.rinis_alt, dtype=float)
            saveAsperities(
                x0,
                y0,
                r_sorted / 4.0,
                rini,
                rini_alt,
                stress_info["magnitudes"],
                case_dir,
                trigger_indices,
            )

            histo_labels = ["magnitude", "N"]
            ax = plotHistoCum(
                stress_info["magnitudes"],
                bins=np.linspace(1, 3.5, 10),
                figLabels=histo_labels,
                figTitle="Test: Magnitude exceedance curve \n from radii",
                bVal=np.round(stress_info["b"], 3),
            )
            magnitude_range = np.linspace(
                np.min(stress_info["magnitudes"]),
                np.max(stress_info["magnitudes"]),
                100,
            )
            gr_curve = 10.0 ** (
                -float(config.get("b", 1.5))
                * (magnitude_range - stress_info["m_c"])
            )
            ax.plot(magnitude_range, gr_curve)
            fig = ax.get_figure()
            fig.tight_layout()
            fig.savefig(os.path.join(case_dir, "GRlaw.png"), dpi=150)
            plt.close(fig)

            fig, ax = plt.subplots(figsize=(6, 5))
            dc_vmin, dc_vmax = _dc_plot_color_limits(dc_map)
            dc_cmap = plt.get_cmap("inferno").copy()
            dc_cmap.set_over("#bdbdbd")
            norm = LogNorm(vmin=dc_vmin, vmax=dc_vmax)
            im = ax.imshow(dc_map, norm=norm, cmap=dc_cmap, origin="lower")
            fig.colorbar(im, ax=ax, label="Dc [mm]", extend="max")
            ax.set_title(
                f"Asperity count = {map_entry.n_placed}, "
                f"Area ratio = {round(map_entry.cover_ratio, 3)}"
            )
            _label_field_axes(ax)
            fig.tight_layout()
            fig.savefig(os.path.join(case_dir, "DCmap.png"), dpi=150)
            plt.close(fig)

            fig, ax = plt.subplots(figsize=(6, 5))
            im = ax.imshow(stress_field, cmap="coolwarm", origin="lower")
            fig.colorbar(im, ax=ax, label="Stress [MPa]")
            ax.set_title(
                f"Initial stress = {stress_info['tau_ini'] * 1e-6:.2e} MPa, "
                f"S-value = {round(stress_info['S_value'], 4)}"
            )
            _label_field_axes(ax)
            fig.tight_layout()
            fig.savefig(os.path.join(case_dir, "stressField.png"), dpi=150)
            plt.close(fig)

            info = {
                **base_info,
                **{
                    "tau_ini": float(stress_info["tau_ini"]),
                    "tau_yield": float(stress_info["tau_yield"]),
                    "tau_resi": float(stress_info["tau_resi"]),
                    "delta_sigma": float(stress_info["delta_sigma"]),
                    "S_value": float(stress_info["S_value"]),
                    "m_c": float(stress_info["m_c"]),
                    "a": float(stress_info["a"]),
                    "b": float(stress_info["b"]),
                    "cover_ratio": float(map_entry.cover_ratio),
                    "stressParams": [float(v) for v in stress_info["stress_params"]],
                },
            }
            with open(os.path.join(case_dir, "case_info.json"), "w", encoding="utf-8") as fp:
                json.dump(info, fp, indent=2, sort_keys=True)

            case_records.append(info)

    np.savetxt(os.path.join(save_path, "asperityCounts.txt"), map_asp_counts, fmt="%d")
    np.savetxt(os.path.join(save_path, "areaRatios.txt"), map_cover_ratios, fmt="%.10g")
    np.savetxt(os.path.join(save_path, "bValues.txt"), map_b_values, fmt="%.10g")
    return case_records
