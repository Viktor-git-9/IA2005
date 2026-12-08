"""Load batched magnitudes and classify promoted-event clusters."""

from __future__ import annotations

import ast
import re
import warnings
from dataclasses import dataclass, fields
from pathlib import Path

import numpy as np

# Configuration
FOLDER_A = Path("/media/viktor/Volume/data/phaseTransition_3010/infofiles")
FOLDER_B = Path("/media/viktor/Volume/data/phaseTransition_3010/datafiles")
# FOLDER_A = Path("/media/viktor/Volume/data/phaseTransition_0911_b2/infofiles")
# FOLDER_B = Path("/media/viktor/Volume/data/phaseTransition_0911_b2/datafiles")
OUTPUT_NPZ = Path(__file__).with_name("batched_magnitude_results_v1point5.npz")

# Configure completeness magnitudes for A and B independently:
# ranges are (first_batch_index, last_batch_index, cutoff), using inclusive,
# 1-based positions in the naturally sorted batch-folder list. Uncovered A
# batches use the A default; uncovered B batches inherit the resolved A value.
DEFAULT_CUTOFF_MAGNITUDE_A = 1.0928
DEFAULT_CUTOFF_MAGNITUDE_B = 1.0928
CUTOFF_MAGNITUDE_BY_BATCH_RANGE_A = [
    (1, 6, 1.1230374420932883),
    (7, 12, 1.1431867638305373),
    (13, 18, 1.1650484394280756),
    (19, 24, 1.1881653230715798),
    (25, 30, 1.2127785216604774),
    (31, 36, 1.2378114190447878),
    (37, 42, 1.0400346255370998),
    (43, 48, 0.9754279501983957),
    (49, 54, 1.104641300875804),
    (55, 60, 1.0869728400305132),
    (61, 66, 1.070541935472188),
    (67, 72, 1.0548878715725063)
]
CUTOFF_MAGNITUDE_BY_BATCH_RANGE_B = [
    (1, 6, 1.1230374420932883),
    (7, 12, 1.1431867638305373),
    (13, 18, 1.1650484394280756),
    (19, 24, 1.1881653230715798),
    (25, 30, 1.2127785216604774),
    (31, 36, 1.2378114190447878),
    (37, 42, 0.6921842309387524), # had to put this at magnitude of initiation size
    (43, 48, 0.6275775556000482), # had to put this at magnitude of initiation size
    (49, 54, 1.104641300875804),
    (55, 60, 1.0869728400305132),
    (61, 66, 1.070541935472188),
    (67, 72, 1.0548878715725063)
]

# CUTOFF_MAGNITUDE_BY_BATCH_RANGE_A = [
#     (1, 6, 1.0400346255370998), # 1
#     (7, 12, 1.0548855553040006), # 0.9
#     (13, 18, 1.070539850867848), # 0.8 
#     (19, 24, 1.0870886751014386), # 0.7
#     (25, 30, 1.104641300875804), # 0.6
#     (31, 36, 1.1230374420932883), # 0.5
#     (37, 42, 1.1431867638305373), # 0.4
#     (43, 48, 1.1650484394280756), # 0.3
#     (49, 54, 1.1881653230715798),  # 0.2
#     (55, 60, 1.2127785216604774), # 0.1
#     (61, 66, 1.2378114190447878)  # 0.01
# ]
# CUTOFF_MAGNITUDE_BY_BATCH_RANGE_B = [
#     (1, 6, 1.0400346255370998), # 1
#     (7, 12, 1.0548855553040006), # 0.9
#     (13, 18, 1.070539850867848), # 0.8 
#     (19, 24, 1.0870886751014386), # 0.7
#     (25, 30, 1.104641300875804), # 0.6
#     (31, 36, 1.1230374420932883), # 0.5
#     (37, 42, 1.1431867638305373), # 0.4
#     (43, 48, 1.1650484394280756), # 0.3
#     (49, 54, 1.1881653230715798),  # 0.2
#     (55, 60, 1.2127785216604774), # 0.1
#     (61, 66, 1.2378114190447878)  # 0.01
# ]

# Combined arrays for these exact batch folder names are included in the output
# archive for both input folders. Leave empty to save analysis results only.
BATCHES_TO_INCLUDE = [
    "batch_31_35",
    "batch_36_40",
    "batch_41_45",
    "batch_46_50",
    "batch_51_55",
    "batch_56_60",
    "batch_301_305",   # 0.3 0.8
    "batch_306_310",   # 0.4 0.8
    "batch_311_315",   # 0.5 0.8
    "batch_316_310",   # 0.6 0.8
    "batch_321_325",   # 0.7 0.8
    "batch_326_330"    # 0.8 0.8
]

# Classification thresholds are module-level so experiments can change them
# without altering the detector implementation.
MIN_POINTS = 100 # min. number of points above completeness magnitude / non-failed ruptures
K_CRIT = 30      # min. number of points below the cluster for a meaningful power-law test
ALPHA = 0.3      # tightness: cluster width must be < ALPHA * gap
C_TOL = 5.0      # tolerance factor for cluster growth
M_MIN = 3        # min. number of points in a cluster
P_THR = 1        # significance threshold for the gap

# Select one primary classification method per case. Change B to
# "cluster_search" to use the previous magnitude-only classification again.
CLASSIFICATION_METHOD_A = "cluster_search"
CLASSIFICATION_METHOD_B = "field_data"
# Keep these empty for a single method. Add another registered detector here
# later to save side-by-side results and enable conflict inspection.
COMPARISON_DETECTORS_A: tuple[str, ...] = ()
COMPARISON_DETECTORS_B: tuple[str, ...] = ()

# Ground-truth field classification settings. Only B has the described
# simulation fields; magnitudes strictly above the trigger threshold are
# checked against their corresponding numbered run folder.
FIELD_MAGNITUDE_THRESHOLD = 3.0
FIELD_RUNAWAY_AREA_THRESHOLD = 0.90
FIELD_MIN_RUNAWAY_EVENTS = 3
FIELD_MIN_NONRUNAWAY_EVENTS = 30
FIELD_MIN_CLASSIFICATION_EVENTS = 100
RUPTURE_FIELD_SHAPE = (256, 256, 2)


_NUMBER_PATTERN = re.compile(r"\d+")

# calculate MLE estimation for the b-value
def MLE_b_value(magnitudes, cutoffMagnitude):
    MLE_b = np.log10(np.exp(1))/(np.mean(magnitudes) - cutoffMagnitude)
    MLE_b = MLE_b * (len(magnitudes) - 1)/len(magnitudes) # small sample bias correction
    MLE_a = np.log10(len(magnitudes)) + MLE_b * cutoffMagnitude # get a from MLE estimation for b

    return MLE_b, MLE_a

@dataclass
class DetectionResult:
    """One detector's classification and diagnostics for one batch and case.

    The record keeps source and cleaning metadata with the statistical result,
    so saved rows remain interpretable without relying on external context.
    """

    batch_id: str
    Mc: float
    Mc_source: str
    n_raw: int
    n_clean: int
    n_failed: int
    type: str
    cluster_magnitude: float = np.nan
    cluster_width: float = np.nan
    cluster_mad: float = np.nan
    m: float = np.nan
    frac: float = np.nan
    k_below: float = np.nan
    gap_size: float = np.nan
    gap_reliable: bool = False
    gap_dimless: float = np.nan
    upper_cutoff: float = np.nan
    p_value: float = np.nan
    R: float = np.nan
    lam_hat: float = np.nan
    detector_name: str = "cluster_search"
    flags: str = ""
    b_value: float = np.nan
    runaway_probability: float = np.nan
    runaway_count: float = np.nan
    nonrunaway_count: float = np.nan
    field_events_checked: float = np.nan
    average_runaway_magnitude: float = np.nan
    smallest_runaway_magnitude: float = np.nan
    largest_nonrunaway_below_cluster_magnitude: float = np.nan
    largest_nonrunaway_setup_id: float = np.nan
    largest_nonrunaway_event_index: float = np.nan
    relative_gap_size: float = np.nan
    powerlaw_lower_cutoff: float = np.nan
    powerlaw_upper_cutoff: float = np.nan
    powerlaw_n: float = np.nan


def _natural_key(name: str) -> tuple:
    """Sort names by their first integer, then naturally by remaining text."""
    numbers = _NUMBER_PATTERN.findall(name)
    first_number = int(numbers[0]) if numbers else float("inf")
    parts = re.split(r"(\d+)", name.casefold())
    return first_number, tuple(
        (0, int(part)) if part.isdigit() else (1, part) for part in parts
    )


def _batch_range(name: str) -> tuple[float, float]:
    """Return the first two numbers in a batch name, or NaNs if unavailable."""
    numbers = _NUMBER_PATTERN.findall(name)
    if not numbers:
        return np.nan, np.nan
    start = int(numbers[0])
    end = int(numbers[1]) if len(numbers) > 1 else start
    return start, end


def _resolve_cutoffs(
    batch_count: int,
    cutoff_ranges: list[tuple[int, int, float]],
    default_cutoff: float,
    *,
    fallback_cutoffs: np.ndarray | None = None,
    fallback_sources: np.ndarray | None = None,
    source: str = "A",
) -> tuple[np.ndarray, np.ndarray]:
    """Resolve completeness magnitudes and their sources for ordered batches.

    Inputs are the batch count, inclusive 1-based override ranges, and the
    case-specific default; optional fallback vectors let case B inherit case
    A's already-resolved values wherever B has no explicit range. The outputs
    are aligned float cutoff and string source arrays. Ranges are applied after
    defaults/fallbacks, so an explicit case-specific value always takes priority.
    """
    try:
        default_cutoff = float(default_cutoff)
    except (TypeError, ValueError) as exc:
        raise ValueError("The default cutoff must be a finite numeric value.") from exc
    if not np.isfinite(default_cutoff):
        raise ValueError("The default cutoff must be a finite numeric value.")

    if fallback_cutoffs is None:
        cutoffs = np.full(batch_count, default_cutoff, dtype=float)
        sources = np.full(batch_count, source, dtype=str)
    else:
        if len(fallback_cutoffs) != batch_count:
            raise ValueError("Fallback cutoffs must align with the batch list.")
        cutoffs = np.asarray(fallback_cutoffs, dtype=float).copy()
        if fallback_sources is None or len(fallback_sources) != batch_count:
            raise ValueError("Fallback sources must align with the batch list.")
        sources = np.asarray(fallback_sources, dtype=str).copy()
    assigned = np.zeros(batch_count, dtype=bool)
    for rule in cutoff_ranges:
        if len(rule) != 3:
            raise ValueError(
                "Each cutoff range must be a (first_index, last_index, cutoff) triple."
            )
        first, last, cutoff = rule
        if (
            not isinstance(first, (int, np.integer))
            or isinstance(first, bool)
            or not isinstance(last, (int, np.integer))
            or isinstance(last, bool)
            or first < 1
            or last < first
        ):
            raise ValueError(
                f"Invalid cutoff range {rule!r}; use positive, inclusive 1-based indices."
            )
        try:
            cutoff = float(cutoff)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Invalid cutoff in range {rule!r}.") from exc
        if not np.isfinite(cutoff):
            raise ValueError(f"Cutoff in range {rule!r} must be finite.")

        start_index = first - 1
        stop_index = min(last, batch_count)
        if first > batch_count:
            warnings.warn(
                f"Cutoff range {first}-{last} does not cover any of the "
                f"{batch_count} discovered batch folders."
            )
            continue
        if np.any(assigned[start_index:stop_index]):
            raise ValueError(f"Cutoff range {first}-{last} overlaps another range.")
        cutoffs[start_index:stop_index] = cutoff
        sources[start_index:stop_index] = source
        assigned[start_index:stop_index] = True
        if last > batch_count:
            warnings.warn(
                f"Cutoff range {first}-{last} extends past the {batch_count} "
                "discovered batch folders; applying it to the available folders."
            )
    return cutoffs, sources


def _read_event_magnitudes(path: Path) -> np.ndarray:
    """Read legacy one-column events or indexed two-column event files."""
    values = np.loadtxt(path, dtype=float, ndmin=1)
    if values.ndim == 1:
        return values
    if values.ndim != 2 or values.shape[1] != 2:
        raise ValueError(f"Expected one magnitude column or index/magnitude columns in {path}.")

    indices = values[:, 0]
    if not np.array_equal(indices, np.arange(1, values.shape[0] + 1)):
        raise ValueError(f"Event indices in {path} are not consecutive, starting at 1.")
    magnitudes = values[:, 1]
    if magnitudes.size and magnitudes[0] == 0:
        magnitudes = magnitudes[1:]
    return magnitudes


def load_batch(folder: Path) -> np.ndarray:
    """Combine magnitude TXT files in a batch into a 1D float array."""
    files = sorted(
        (path for path in folder.iterdir() if path.is_file() and path.suffix.lower() == ".txt"),
        key=lambda path: _natural_key(path.name),
    )
    if not files:
        warnings.warn(f"No .txt files found in {folder}; using an empty array.")
        return np.array([], dtype=float)

    arrays = []
    for path in files:
        try:
            if path.stem.startswith("eventMagnitudes_"):
                values = _read_event_magnitudes(path)
            else:
                values = np.loadtxt(path, dtype=float, ndmin=1)
        except ValueError as exc:
            warnings.warn(f"Could not read {path}: {exc}; skipping this file.")
            continue
        except OSError as exc:
            warnings.warn(f"Could not read {path}: {exc}; skipping this file.")
            continue

        if values.size == 0:
            warnings.warn(f"Empty file {path}; skipping this file.")
            continue
        if values.ndim != 1:
            warnings.warn(f"Expected one column in {path}; skipping this file.")
            continue
        arrays.append(values)

    if not arrays:
        warnings.warn(f"No readable values found in {folder}; using an empty array.")
        return np.array([], dtype=float)
    return np.concatenate(arrays)


def load_matched_trigger_magnitudes(
    folder_a: Path, folder_b: Path, batch_name: str
) -> tuple[np.ndarray, np.ndarray]:
    """Pair B trigger values with selected A values, matching files by suffix."""
    batch_a = folder_a / batch_name
    batch_b = folder_b / batch_name

    def files_by_id(folder: Path, pattern: str) -> dict[int, Path]:
        files = {}
        for path in folder.glob(pattern):
            match = re.search(r"_(\d+)$", path.stem)
            if match:
                file_id = int(match.group(1))
                if file_id in files:
                    raise ValueError(f"Duplicate file suffix {file_id} in {folder}.")
                files[file_id] = path
        return files

    files_a = files_by_id(batch_a, "magnitudes_*.txt")
    files_b = files_by_id(batch_b, "eventMagnitudes_*.txt")
    ids_a, ids_b = set(files_a), set(files_b)
    for file_id in sorted(ids_a - ids_b):
        warnings.warn(f"{batch_name}: no B event-magnitude file for suffix {file_id}.")
    for file_id in sorted(ids_b - ids_a):
        warnings.warn(f"{batch_name}: no A magnitude file for suffix {file_id}.")

    paired_a, paired_b = [], []
    for file_id in sorted(ids_a & ids_b):
        values_a = np.loadtxt(files_a[file_id], dtype=float, ndmin=1).ravel()
        values_b = _read_event_magnitudes(files_b[file_id])
        values_a = values_a[np.isfinite(values_a)]
        if values_b.size == 0:
            warnings.warn(f"{files_b[file_id]} is empty; skipping this file pair.")
            continue
        if values_b.size > values_a.size:
            warnings.warn(
                f"{files_b[file_id]} has {values_b.size} triggers but "
                f"{files_a[file_id]} has only {values_a.size} finite values; "
                "skipping this file pair."
            )
            continue

        selected_indices = np.argsort(values_a, kind="stable")[:values_b.size][::-1]
        selected_a = values_a[selected_indices]
        finite_b = np.isfinite(values_b)
        if not np.all(finite_b):
            warnings.warn(
                f"{files_b[file_id]} contains {np.count_nonzero(~finite_b)} "
                "non-finite trigger values; omitting corresponding pairs."
            )
        paired_a.append(selected_a[finite_b])
        paired_b.append(values_b[finite_b])

    if not paired_a:
        warnings.warn(f"{batch_name}: no file pairs available for combined scatter plot.")
        return np.array([], dtype=float), np.array([], dtype=float)
    return np.concatenate(paired_a), np.concatenate(paired_b)


def load_batches(folder: Path) -> dict[str, np.ndarray]:
    """Load every immediate ``batch_*`` directory from one top-level folder."""
    if not folder.is_dir():
        warnings.warn(f"Top-level folder does not exist or is not a directory: {folder}")
        return {}
    candidates = [
        path for path in folder.iterdir()
        if path.is_dir() and path.name.startswith("batch_")
    ]
    intervals = {
        path: tuple(map(int, re.fullmatch(r"batch_(\d+)_(\d+)", path.name).groups()))
        for path in candidates
        if re.fullmatch(r"batch_(\d+)_(\d+)", path.name)
    }
    aggregate_folders = {
        outer
        for outer, (outer_start, outer_end) in intervals.items()
        if any(
            outer != inner
            and outer_start <= inner_start
            and inner_end <= outer_end
            and (outer_start, outer_end) != (inner_start, inner_end)
            for inner, (inner_start, inner_end) in intervals.items()
        )
    }
    for path in sorted(aggregate_folders, key=lambda item: _natural_key(item.name)):
        warnings.warn(
            f"Ignoring aggregate folder {path}: its numeric range contains other batch folders."
        )
    batch_folders = sorted(
        (path for path in candidates if path not in aggregate_folders),
        key=lambda path: _natural_key(path.name),
    )
    if not batch_folders:
        warnings.warn(f"No batch_* directories found in {folder}.")
    return {path.name: load_batch(path) for path in batch_folders}


def load_paired_batches(
    folder_a: Path, folder_b: Path
) -> tuple[list[str], dict[str, dict[str, np.ndarray]]]:
    """Load two folders aligned by the naturally ordered union of batch names."""
    batches_a = load_batches(folder_a)
    batches_b = load_batches(folder_b)
    names = sorted(set(batches_a) | set(batches_b), key=_natural_key)

    for name in sorted(set(batches_a) - set(batches_b), key=_natural_key):
        warnings.warn(f"{name} exists in {folder_a} but not in {folder_b}.")
    for name in sorted(set(batches_b) - set(batches_a), key=_natural_key):
        warnings.warn(f"{name} exists in {folder_b} but not in {folder_a}.")

    aligned = {
        "A": {
            name: batches_a.get(name, np.array([], dtype=float))
            for name in names
        },
        "B": {
            name: batches_b.get(name, np.array([], dtype=float))
            for name in names
        },
    }
    return names, aligned


def clean_batch(
    magnitudes: np.ndarray, Mc: float
) -> tuple[np.ndarray, int, int, int]:
    """Copy and filter a batch at its completeness magnitude.

    Inputs are the original one-dimensional magnitude values and finite Mc.
    The output is an independent array containing only finite values M >= Mc,
    followed by raw, retained, and excluded counts. The original input is never
    mutated; non-finite observations are excluded along with sub-completeness
    values so spacing statistics are defined on finite ordered samples.
    """
    try:
        cutoff = float(Mc)
    except (TypeError, ValueError) as exc:
        raise ValueError("Mc must be a finite numeric value.") from exc
    if not np.isfinite(cutoff):
        raise ValueError("Mc must be a finite numeric value.")

    raw = np.asarray(magnitudes, dtype=float).ravel().copy()
    retained = raw[np.isfinite(raw) & (raw >= cutoff)].copy()
    raw_count = int(raw.size)
    retained_count = int(retained.size)
    return retained, raw_count, retained_count, raw_count - retained_count


def _result_record(
    params: dict[str, object], Mc: float, n_clean: int, result_type: str, **values: object
) -> DetectionResult:
    """Build a detector row from shared batch metadata and result fields.

    This small constructor keeps batch identity, cutoff provenance, sample
    counts, and detector identity consistent across all classification branches.
    """
    return DetectionResult(
        batch_id=str(params["batch_id"]),
        Mc=float(Mc),
        Mc_source=str(params["Mc_source"]),
        n_raw=int(params["n_raw"]),
        n_clean=int(n_clean),
        n_failed=int(params["n_failed"]),
        type=result_type,
        detector_name=str(params.get("detector_name", "cluster_search")),
        **values,
    )


def check_type3(
    y: np.ndarray, Mc: float, params: dict[str, object]
) -> DetectionResult | None:
    """Detect a tightly separated top cluster with too few lower events.

    Inputs are ascending finite excesses y = M - Mc, the magnitude cutoff, and
    parameters/metadata. For each candidate cluster start j below K_CRIT, the
    cluster is y[j:] and its preceding spacing is compared with its range.
    Returning the largest valid gap prioritizes the clearest separation. A
    Type 3 result reports cluster summaries but marks its gap informational,
    because too few observations remain to test the lower GR regime.
    """
    n = y.size
    k_crit = int(params.get("K_CRIT", K_CRIT))
    min_cluster = int(params.get("M_MIN", M_MIN))
    alpha = float(params.get("ALPHA", ALPHA))
    candidate_stop = min(k_crit, n - min_cluster)
    valid_candidates: list[tuple[float, int, float]] = []
    for j in range(max(0, candidate_stop)):
        previous = y[j - 1] if j else 0.0
        gap = float(y[j] - previous)
        width = float(y[-1] - y[j])
        if width < alpha * gap:
            valid_candidates.append((gap, j, width))
    if not valid_candidates:
        return None

    gap, j, width = max(valid_candidates, key=lambda candidate: candidate[0])
    cluster = y[j:]
    median_excess = float(np.median(cluster))
    return _result_record(
        params,
        Mc,
        n,
        "3",
        cluster_magnitude=median_excess + Mc,
        cluster_width=width,
        cluster_mad=float(np.median(np.abs(cluster - median_excess))),
        m=float(n - j),
        frac=float((n - j) / n),
        k_below=float(j),
        gap_size=gap,
        gap_reliable=False,
    )


def cluster_search(
    y: np.ndarray, Mc: float, params: dict[str, object]
) -> DetectionResult:
    """Search down from the largest excess for a contiguous promoted cluster.

    Inputs are ascending finite excesses, Mc, and classifier parameters. Starting
    from the largest M_MIN events, the cluster grows while each next spacing is
    no larger than C_TOL times its current internal spacing scale, but retains
    at least K_CRIT observations below it. The boundary gap is tested using the
    Renyi-spacing ratio and its analytic exponential-tail probability. A
    significant, tight cluster is Type 2; otherwise this detector reports Type 1.
    """
    n = y.size
    k_crit = int(params.get("K_CRIT", K_CRIT))
    alpha = float(params.get("ALPHA", ALPHA))
    c_tol = float(params.get("C_TOL", C_TOL))
    min_cluster = int(params.get("M_MIN", M_MIN))
    p_threshold = float(params.get("P_THR", P_THR))

    m = min_cluster
    j = n - m
    internal_scale = float((y[-1] - y[j]) / (m - 1))
    while j > k_crit:
        next_spacing = float(y[j] - y[j - 1])
        if next_spacing > c_tol * internal_scale:
            break
        j -= 1
        m += 1
        internal_scale = float((y[-1] - y[j]) / (m - 1))

    gap = float(y[j] - y[j - 1])
    width = float(y[-1] - y[j])
    # D_j is the spacing scaled by the number of censored top observations.
    d_j = float((n - j) * gap)
    spacings = np.empty(j, dtype=float)
    for index in range(j):
        previous = y[index - 1] if index else 0.0
        spacings[index] = (n - index) * (y[index] - previous)
    earlier_mean = float(np.mean(spacings)) if j else np.nan
    ratio = d_j / earlier_mean if np.isfinite(earlier_mean) and earlier_mean > 0 else np.nan
    p_value = (
        float((1.0 + ratio / j) ** (-j))
        if j > 0 and np.isfinite(ratio) and ratio >= 0
        else np.nan
    )
    is_tight = width < alpha * gap
    is_type2 = np.isfinite(p_value) and p_value < p_threshold and is_tight

    if not is_type2:
        return _result_record(
            params,
            Mc,
            n,
            "1",
            upper_cutoff=float(y[-1] + Mc),
            p_value=p_value,
            R=ratio,
        )

    cluster = y[j:]
    median_excess = float(np.median(cluster))
    sum_earlier = float(np.sum(spacings))
    lam_hat = j / sum_earlier if sum_earlier > 0 else np.nan
    return _result_record(
        params,
        Mc,
        n,
        "2",
        cluster_magnitude=median_excess + Mc,
        cluster_width=width,
        cluster_mad=float(np.median(np.abs(cluster - median_excess))),
        m=float(m),
        frac=float(m / n),
        k_below=float(j),
        gap_size=gap,
        gap_reliable=True,
        gap_dimless=float(lam_hat * gap) if np.isfinite(lam_hat) else np.nan,
        upper_cutoff=float(y[j - 1] + Mc),
        p_value=p_value,
        R=ratio,
        lam_hat=float(lam_hat),
    )


def classify_batch_cluster(
    y: np.ndarray, Mc: float, params: dict[str, object]
) -> DetectionResult:
    """Apply Type 3 first, then the cluster-based Type 2/Type 1 detector.

    The detector accepts sorted excesses and shared batch metadata. Samples
    below MIN_POINTS are skipped with only cutoff/count metadata populated.
    Otherwise, a Type 3 candidate takes precedence; when none exists, the
    cluster-first search distinguishes significant promoted clusters (Type 2)
    from an unclustered exponential-like sample (Type 1).
    """
    minimum = int(params.get("MIN_POINTS", MIN_POINTS))
    if y.size < minimum:
        return _result_record(params, Mc, y.size, "skipped")
    type3_result = check_type3(y, Mc, params)
    if type3_result is not None:
        return type3_result
    return cluster_search(y, Mc, params)


def _skip_field_batch(
    params: dict[str, object],
    Mc: float,
    n_clean: int,
    reason: str,
    field_events_checked: int = 0,
) -> DetectionResult:
    """Return a skipped field-detector row and make its reason visible."""
    warnings.warn(f"{params['batch_id']}: field-data classification skipped: {reason}")
    return _result_record(
        params,
        Mc,
        n_clean,
        "skipped",
        flags=f"field_data_skipped: {reason}",
        field_events_checked=float(field_events_checked),
    )


def classify_batch_field_data(
    y: np.ndarray, Mc: float, params: dict[str, object]
) -> DetectionResult:
    """Classify a B batch using final rupture-time fields as event ground truth.

    Inputs are the sorted excesses above Mc and parameters containing the B
    batch directory, simulation root, and configurable magnitude/area/count
    thresholds. Each event magnitude above the trigger threshold is paired
    with the same 1-based event folder under ``data_k/.../runs``. Its
    Fortran-order float64 field is reshaped to ``(256, 256, 2)`` and the final
    slice is considered ruptured wherever it is not -1. A batch is Type 2 or
    Type 3 only when at least the configured number of candidate events meet
    the area threshold; otherwise it is Type 1. Batches with fewer than the
    required complete observations or unavailable qualifying fields are skipped.
    """
    n_clean = int(y.size)
    minimum_events = int(
        params.get("FIELD_MIN_CLASSIFICATION_EVENTS", FIELD_MIN_CLASSIFICATION_EVENTS)
    )
    if n_clean < minimum_events:
        return _skip_field_batch(
            params,
            Mc,
            n_clean,
            f"only {n_clean} events are above Mc; {minimum_events} are required",
        )

    try:
        magnitude_threshold = float(
            params.get("FIELD_MAGNITUDE_THRESHOLD", FIELD_MAGNITUDE_THRESHOLD)
        )
        area_threshold = float(
            params.get("FIELD_RUNAWAY_AREA_THRESHOLD", FIELD_RUNAWAY_AREA_THRESHOLD)
        )
        field_shape = tuple(params.get("RUPTURE_FIELD_SHAPE", RUPTURE_FIELD_SHAPE))
        simulation_root = Path(params["simulation_root"])
        batch_folder = Path(params["batch_folder"])
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"Invalid field-classifier parameters: {exc}") from exc
    if not np.isfinite(magnitude_threshold):
        raise ValueError("FIELD_MAGNITUDE_THRESHOLD must be finite.")
    if not np.isfinite(area_threshold) or not 0 <= area_threshold <= 1:
        raise ValueError("FIELD_RUNAWAY_AREA_THRESHOLD must be between 0 and 1.")
    if len(field_shape) != 3 or field_shape[2] < 2:
        raise ValueError("RUPTURE_FIELD_SHAPE must have two spatial dimensions and two slices.")

    event_files: dict[int, Path] = {}
    for path in batch_folder.glob("eventMagnitudes_*.txt"):
        match = re.fullmatch(r"eventMagnitudes_(\d+)", path.stem)
        if match is None:
            continue
        setup_id = int(match.group(1))
        if setup_id in event_files:
            return _skip_field_batch(
                params, Mc, n_clean, f"duplicate magnitude file for setup {setup_id}"
            )
        event_files[setup_id] = path
    if not event_files:
        return _skip_field_batch(params, Mc, n_clean, "no event-magnitude files found")

    magnitude_by_setup: dict[int, np.ndarray] = {}
    for setup_id, path in event_files.items():
        try:
            magnitude_by_setup[setup_id] = _read_event_magnitudes(path)
        except (OSError, ValueError) as exc:
            return _skip_field_batch(
                params,
                Mc,
                n_clean,
                f"could not read {path.name}: {exc}",
            )

    magnitude_count = sum(
        int(np.count_nonzero(np.isfinite(values) & (values >= Mc)))
        for values in magnitude_by_setup.values()
    )
    if magnitude_count != n_clean:
        return _skip_field_batch(
            params,
            Mc,
            n_clean,
            f"event files contain {magnitude_count} finite events above Mc, "
            f"but the batch array contains {n_clean}",
        )

    runaway_magnitudes: list[float] = []
    clean_events: list[tuple[int, int, float]] = []
    checked_count = 0
    expected_values = int(np.prod(field_shape))
    for setup_id in sorted(magnitude_by_setup):
        magnitudes = magnitude_by_setup[setup_id]
        run_root = (
            simulation_root
            / f"data_{setup_id}"
            / str(setup_id)
            / "fieldData"
            / "runs"
        )
        for event_index, magnitude in enumerate(magnitudes, start=1):
            if np.isfinite(magnitude) and magnitude >= Mc:
                clean_events.append((setup_id, event_index, float(magnitude)))
            if not np.isfinite(magnitude) or magnitude < Mc or magnitude <= magnitude_threshold:
                continue

            field_path = run_root / str(event_index) / "ruptureTimes0.bin"
            if not field_path.is_file():
                return _skip_field_batch(
                    params,
                    Mc,
                    n_clean,
                    f"missing field for setup {setup_id}, event {event_index}: {field_path}",
                    checked_count,
                )
            try:
                flat_field = np.fromfile(field_path, dtype=np.float64)
            except OSError as exc:
                return _skip_field_batch(
                    params,
                    Mc,
                    n_clean,
                    f"could not read {field_path}: {exc}",
                    checked_count,
                )
            if flat_field.size != expected_values:
                return _skip_field_batch(
                    params,
                    Mc,
                    n_clean,
                    f"{field_path} has {flat_field.size} values; expected {expected_values}",
                    checked_count,
                )
            rupture_field = flat_field.reshape(field_shape, order="F")[:, :, 1]
            if not np.all(np.isfinite(rupture_field)):
                return _skip_field_batch(
                    params,
                    Mc,
                    n_clean,
                    f"{field_path} contains non-finite final-snapshot values",
                    checked_count,
                )

            checked_count += 1
            ruptured_fraction = float(np.count_nonzero(rupture_field != -1) / rupture_field.size)
            if ruptured_fraction > area_threshold:
                runaway_magnitudes.append(float(magnitude))

    runaway_count = len(runaway_magnitudes)
    nonrunaway_count = n_clean - runaway_count
    minimum_runaways = int(params.get("FIELD_MIN_RUNAWAY_EVENTS", FIELD_MIN_RUNAWAY_EVENTS))
    minimum_nonrunaways = int(
        params.get("FIELD_MIN_NONRUNAWAY_EVENTS", FIELD_MIN_NONRUNAWAY_EVENTS)
    )

    if runaway_count >= minimum_runaways:
        # The user selected Type 2 at exactly the non-runaway boundary.
        result_type = "3" if nonrunaway_count < minimum_nonrunaways else "2"
    else:
        result_type = "1"

    average_runaway_magnitude = np.nan
    smallest_runaway_magnitude = np.nan
    largest_below_cluster = np.nan
    largest_below_setup_id = np.nan
    largest_below_event_index = np.nan
    relative_gap_size = np.nan
    absolute_gap_size = np.nan
    median_runaway_magnitude = np.nan
    if result_type in ("2", "3"):
        average_runaway_magnitude = float(np.mean(runaway_magnitudes))
        smallest_runaway_magnitude = float(np.min(runaway_magnitudes))
        median_runaway_magnitude = float(np.median(runaway_magnitudes))

        # Select the largest cleaned magnitude strictly below the smallest
        # field-confirmed runaway; retain its setup and run IDs for traceability.
        candidates_below = [
            event
            for event in clean_events
            if event[2] < smallest_runaway_magnitude
        ]
        if candidates_below:
            setup_id, event_index, largest_below = max(
                candidates_below, key=lambda event: event[2]
            )
            largest_below_setup_id = float(setup_id)
            largest_below_event_index = float(event_index)
            largest_below_cluster = float(largest_below)
            absolute_gap_size = median_runaway_magnitude - largest_below_cluster
            if average_runaway_magnitude != 0:
                relative_gap_size = float(
                    (average_runaway_magnitude - largest_below_cluster)
                    / average_runaway_magnitude
                )

    return _result_record(
        params,
        Mc,
        n_clean,
        result_type,
        cluster_magnitude=median_runaway_magnitude,
        m=float(runaway_count),
        frac=float(runaway_count / n_clean),
        gap_size=absolute_gap_size,
        gap_reliable=False,
        field_events_checked=float(checked_count),
        runaway_count=float(runaway_count),
        nonrunaway_count=float(nonrunaway_count),
        runaway_probability=float(runaway_count / n_clean),
        average_runaway_magnitude=average_runaway_magnitude,
        smallest_runaway_magnitude=smallest_runaway_magnitude,
        largest_nonrunaway_below_cluster_magnitude=largest_below_cluster,
        largest_nonrunaway_setup_id=largest_below_setup_id,
        largest_nonrunaway_event_index=largest_below_event_index,
        relative_gap_size=relative_gap_size,
    )


DETECTORS = {
    "cluster_search": classify_batch_cluster,
    "field_data": classify_batch_field_data,
    # Future placeholder: a Renyi-spacing max-gap scan with a Monte Carlo null
    # and cached simulations keyed by (n, kmin, mmin); do not register it yet.
    # "renyi_gap_scan": renyi_gap_scan,
}


def compare_detectors(results_dict: dict[str, DetectionResult], tol: float) -> str:
    """Return a detector-comparison flag (currently empty for the single detector).

    A future multi-detector implementation should compare classification types
    and upper cutoffs, flag differing types or cutoff differences above ``tol``,
    and include both detector values in the saved diagnostic output for manual
    review. Only the explicitly selected primary and comparison detectors run.
    """
    del results_dict, tol
    return ""


def _calculate_batch_metrics(
    cleaned_magnitudes: np.ndarray,
    Mc: float,
    detection: DetectionResult,
) -> tuple[float, float]:
    """Set per-batch power-law bounds and calculate a bounded b-value.

    Type 1 uses the interval [Mc, maximum cleaned magnitude]; Type 2 ends at its
    largest identified non-runaway event (field detector) or detected
    magnitude-regime cutoff (cluster detector). Type 3 and skipped batches have
    no power-law interval. The bounds and number of included observations are
    stored on the result row so the fitted regime is explicit and reproducible.
    The returned metrics are b-value and runaway fraction; unsupported or
    degenerate fits remain NaN.
    """
    b_value = np.nan
    runaway_probability = np.nan

    if detection.type == "1":
        powerlaw_upper = (
            float(np.max(cleaned_magnitudes)) if cleaned_magnitudes.size else np.nan
        )
    elif detection.type == "2":
        powerlaw_upper = (
            detection.largest_nonrunaway_below_cluster_magnitude
            if detection.detector_name == "field_data"
            else detection.upper_cutoff
        )
    else:
        powerlaw_upper = np.nan

    if detection.type in ("1", "2") and np.isfinite(powerlaw_upper):
        detection.powerlaw_lower_cutoff = float(Mc)
        detection.powerlaw_upper_cutoff = float(powerlaw_upper)
        fitting_data = cleaned_magnitudes[
            (cleaned_magnitudes >= Mc) & (cleaned_magnitudes <= powerlaw_upper)
        ]
        detection.powerlaw_n = float(fitting_data.size)

        if fitting_data.size >= 2 and np.mean(fitting_data) > Mc:
            estimated_b, _ = MLE_b_value(fitting_data, Mc)
            if np.isfinite(estimated_b):
                b_value = float(estimated_b)
            else:
                warnings.warn(
                    f"{detection.batch_id} ({detection.detector_name}): "
                    "MLE_b_value returned a non-finite b-value."
                )
        else:
            warnings.warn(
                f"{detection.batch_id} ({detection.detector_name}): "
                "power-law bounds contain too few usable values for a b-value."
            )

    if detection.detector_name == "field_data":
        if detection.type != "skipped" and detection.n_clean > 0:
            runaway_probability = detection.runaway_probability
        return b_value, runaway_probability

    if detection.type in ("2", "3") and detection.n_clean > 0:
        cluster_size = detection.m
        if np.isfinite(cluster_size) and 0 <= cluster_size <= detection.n_clean:
            runaway_probability = float(cluster_size / detection.n_clean)
        else:
            warnings.warn(
                f"{detection.batch_id} ({detection.detector_name}): "
                "detected cluster size is invalid; runaway probability is undefined."
            )

    return b_value, runaway_probability


def analyze_batches(
    names: list[str],
    batches: dict[str, np.ndarray],
    cutoff_ranges: list[tuple[int, int, float]],
    default_cutoff: float,
    *,
    fallback_cutoffs: np.ndarray | None = None,
    fallback_sources: np.ndarray | None = None,
    cutoff_source: str = "A",
    detector_name: str = "cluster_search",
    comparison_detectors: tuple[str, ...] = (),
    detector_params: dict[str, object] | None = None,
) -> tuple[dict[str, dict[str, DetectionResult]], np.ndarray, np.ndarray]:
    """Clean and classify batches with the selected registered detectors.

    ``batches`` maps each ordered batch name to its original magnitude array.
    Cutoff rules are resolved in that same order, optionally inheriting
    per-batch cutoffs/sources from another case (used for B falling back to A).
    Each detector receives sorted excesses and shared count/provenance metadata.
    The output maps detector names to batch-id/result rows and also returns the
    aligned resolved Mc values and their source labels. The explicitly selected
    primary detector defines the final result; configured comparison detectors
    run on the same batch and retain their own rows for future disagreement checks.
    """
    selected_detectors = (detector_name, *comparison_detectors)
    unknown_detectors = set(selected_detectors) - set(DETECTORS)
    if unknown_detectors:
        raise ValueError(f"Unknown detector(s): {', '.join(sorted(unknown_detectors))}")
    if len(set(selected_detectors)) != len(selected_detectors):
        raise ValueError("Primary and comparison detector names must be unique.")

    cutoffs, cutoff_sources = _resolve_cutoffs(
        len(names),
        cutoff_ranges,
        default_cutoff,
        fallback_cutoffs=fallback_cutoffs,
        fallback_sources=fallback_sources,
        source=cutoff_source,
    )
    detector_rows = {name: {} for name in selected_detectors}

    for index, name in enumerate(names):
        original = np.asarray(batches[name], dtype=float).ravel()
        cleaned, n_raw, n_clean, n_failed = clean_batch(original, cutoffs[index])
        if n_failed:
            warnings.warn(
                f"{name}: excluded {n_failed} of {n_raw} values below Mc or non-finite."
            )
        y = np.sort(cleaned - cutoffs[index])
        params: dict[str, object] = {
            "batch_id": name,
            "Mc_source": cutoff_sources[index],
            "n_raw": n_raw,
            "n_failed": n_failed,
            "n_clean": n_clean,
            "MIN_POINTS": MIN_POINTS,
            "K_CRIT": K_CRIT,
            "ALPHA": ALPHA,
            "C_TOL": C_TOL,
            "M_MIN": M_MIN,
            "P_THR": P_THR,
        }
        if detector_params:
            params.update(detector_params)
        if "simulation_root" in params:
            params["batch_folder"] = Path(params["simulation_root"]) / name
        batch_results = {}
        for current_detector_name in selected_detectors:
            params["detector_name"] = current_detector_name
            detection = DETECTORS[current_detector_name](y, cutoffs[index], params)
            detection.b_value, detection.runaway_probability = _calculate_batch_metrics(
                cleaned, cutoffs[index], detection
            )
            batch_results[current_detector_name] = detection
        flag = compare_detectors(batch_results, tol=0.0)
        for detector_name, result in batch_results.items():
            result.flags = "; ".join(filter(None, (result.flags, flag)))
            detector_rows[detector_name][name] = result

    return detector_rows, cutoffs, cutoff_sources


def analyze_folders(
    folder_a: Path = FOLDER_A, folder_b: Path = FOLDER_B
) -> dict[str, object]:
    """Load and classify A/B separately, retaining selected arrays and metadata.

    Classification fields and classification-dependent b-value, runaway
    fraction, and gap vectors are exported as aligned primitive arrays. The
    legacy plotter-facing metric keys are populated from the primary detector;
    metrics not defined for a classification remain NaN.
    """
    names, batches = load_paired_batches(Path(folder_a), Path(folder_b))
    ranges = np.asarray([_batch_range(name) for name in names], dtype=float).reshape(-1, 2)
    unknown_names = set(BATCHES_TO_INCLUDE) - set(names)
    if unknown_names:
        warnings.warn(
            "Requested data batches were not found in either input folder: "
            + ", ".join(sorted(unknown_names, key=_natural_key))
        )
    included_names = [name for name in names if name in BATCHES_TO_INCLUDE]

    results: dict[str, object] = {
        "subfolder_names": np.asarray(names, dtype=str),
        "batch_ranges": ranges,
        "included_batch_names": np.asarray(included_names, dtype=str),
        # Persist the field thresholds so per-event plotting reproduces the
        # exact runaway criterion used during B classification.
        "field_data_magnitude_threshold": np.asarray(FIELD_MAGNITUDE_THRESHOLD),
        "field_data_runaway_area_threshold": np.asarray(
            FIELD_RUNAWAY_AREA_THRESHOLD
        ),
    }
    analysis_a, cutoffs_a, sources_a = analyze_batches(
        names,
        batches["A"],
        CUTOFF_MAGNITUDE_BY_BATCH_RANGE_A,
        DEFAULT_CUTOFF_MAGNITUDE_A,
        cutoff_source="A",
        detector_name=CLASSIFICATION_METHOD_A,
        comparison_detectors=COMPARISON_DETECTORS_A,
    )
    analysis_b, cutoffs_b, sources_b = analyze_batches(
        names,
        batches["B"],
        CUTOFF_MAGNITUDE_BY_BATCH_RANGE_B,
        DEFAULT_CUTOFF_MAGNITUDE_B,
        fallback_cutoffs=cutoffs_a,
        fallback_sources=sources_a,
        cutoff_source="B",
        detector_name=CLASSIFICATION_METHOD_B,
        comparison_detectors=COMPARISON_DETECTORS_B,
        detector_params={
            "simulation_root": Path(folder_b),
            "FIELD_MAGNITUDE_THRESHOLD": FIELD_MAGNITUDE_THRESHOLD,
            "FIELD_RUNAWAY_AREA_THRESHOLD": FIELD_RUNAWAY_AREA_THRESHOLD,
            "FIELD_MIN_RUNAWAY_EVENTS": FIELD_MIN_RUNAWAY_EVENTS,
            "FIELD_MIN_NONRUNAWAY_EVENTS": FIELD_MIN_NONRUNAWAY_EVENTS,
            "FIELD_MIN_CLASSIFICATION_EVENTS": FIELD_MIN_CLASSIFICATION_EVENTS,
            "RUPTURE_FIELD_SHAPE": RUPTURE_FIELD_SHAPE,
        },
    )
    primary_detector = {"A": CLASSIFICATION_METHOD_A, "B": CLASSIFICATION_METHOD_B}
    for label, detector_rows, cutoffs, sources in (
        ("A", analysis_a, cutoffs_a, sources_a),
        ("B", analysis_b, cutoffs_b, sources_b),
    ):
        results[f"batches_{label}"] = batches[label]
        results[f"cutoffMagnitudes_{label}"] = cutoffs
        results[f"cutoffSources_{label}"] = sources
        for name in included_names:
            results[f"data_{label}__{name}"] = batches[label][name]

        for detector_name, rows_by_batch in detector_rows.items():
            for result_field in fields(DetectionResult):
                values = [getattr(rows_by_batch[name], result_field.name) for name in names]
                result_array = np.asarray(values)
                results[f"{detector_name}_{result_field.name}_{label}"] = result_array
                if detector_name == primary_detector[label]:
                    results[f"{result_field.name}_{label}"] = result_array

        primary_rows = detector_rows[primary_detector[label]]
        results[f"bValues_{label}"] = np.asarray(
            [primary_rows[name].b_value for name in names], dtype=float
        )
        results[f"P_runaway_{label}"] = np.asarray(
            [primary_rows[name].runaway_probability for name in names], dtype=float
        )
        # Type 3's detector gap is informational; only Type 2 gaps are
        # considered a calculated gap-size metric for the colormap.
        results[f"gapSizes_{label}"] = np.asarray(
            [
                primary_rows[name].gap_size if primary_rows[name].type == "2" else np.nan
                for name in names
            ],
            dtype=float,
        )

    for name in included_names:
        matched_a, matched_b = load_matched_trigger_magnitudes(
            Path(folder_a), Path(folder_b), name
        )
        results[f"matched_A__{name}"] = matched_a
        results[f"matched_B__{name}"] = matched_b
    return results


def save_results(results: dict[str, object], output_path: Path = OUTPUT_NPZ) -> None:
    """Save all primitive NumPy arrays while excluding in-memory batch mappings.

    The archive contains no Python objects or pickled dataclasses; detector
    records have already been flattened into field-aligned arrays by
    :func:`analyze_folders`.
    """
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    serializable = {}
    for key, value in results.items():
        if not isinstance(value, np.ndarray):
            continue
        if value.dtype == object:
            raise TypeError(f"Cannot save object array {key!r} without pickle.")
        serializable[key] = value
    np.savez_compressed(output_path, **serializable)


def load_results(output_path: Path = OUTPUT_NPZ) -> dict[str, np.ndarray]:
    """Reload vectors and batch metadata saved by :func:`save_results`."""
    with np.load(Path(output_path), allow_pickle=False) as archive:
        return {key: archive[key] for key in archive.files}


def _run_synthetic_case(
    name: str, magnitudes: np.ndarray, Mc: float = 1.0
) -> DetectionResult:
    """Run one self-test sample through the production cleaner and detector.

    The helper constructs the same metadata used by ``analyze_batches``, then
    returns the primary detector row so each synthetic expectation tests the
    actual public analysis path rather than a duplicate test implementation.
    """
    cleaned, n_raw, n_clean, n_failed = clean_batch(magnitudes, Mc)
    params: dict[str, object] = {
        "batch_id": name,
        "Mc_source": "self_test",
        "n_raw": n_raw,
        "n_clean": n_clean,
        "n_failed": n_failed,
        "MIN_POINTS": MIN_POINTS,
        "K_CRIT": K_CRIT,
        "ALPHA": ALPHA,
        "C_TOL": C_TOL,
        "M_MIN": M_MIN,
        "P_THR": P_THR,
        "detector_name": "cluster_search",
    }
    y = np.sort(cleaned - Mc)
    result = classify_batch_cluster(y, Mc, params)
    result.b_value, result.runaway_probability = _calculate_batch_metrics(
        cleaned, Mc, result
    )
    return result


def run_self_tests() -> None:
    """Assert the four requested classifications on seeded synthetic samples.

    Pure exponential excesses should not show a promoted upper cluster;
    replacing a moderate tail with a narrow high-magnitude cluster should be
    Type 2 with a boundary near the promotion threshold; a sample with fewer
    than K_CRIT lower events should trigger the Type 3 precedence rule; and a
    short cleaned sample must be skipped. Fixed seeds make the check repeatable.
    """
    rng = np.random.default_rng(20251110)
    mc = 1.0

    pure_exponential = mc + rng.exponential(scale=0.5, size=2000)
    pure_result = _run_synthetic_case("self_test_pure_exponential", pure_exponential, mc)

    type2_excess = rng.exponential(scale=0.5, size=2000)
    # Promote exactly the top three: this exercises the specified minimum
    # cluster size while avoiding random internal gaps splitting a broad tail.
    type2_threshold = float(np.partition(type2_excess, -4)[-4] + 1e-8)
    promoted = type2_excess >= type2_threshold
    type2_excess[promoted] = 5.0 - np.abs(rng.normal(0.0, 0.01, promoted.sum()))
    type2_result = _run_synthetic_case("self_test_type2", mc + type2_excess, mc)

    type3_excess = rng.exponential(scale=0.5, size=250)
    promoted_indices = np.argsort(type3_excess)[-225:]
    type3_excess[promoted_indices] = 10.0 - np.abs(
        rng.normal(0.0, 0.01, promoted_indices.size)
    )
    type3_result = _run_synthetic_case("self_test_type3", mc + type3_excess, mc)

    skipped_result = _run_synthetic_case(
        "self_test_skipped", mc + rng.exponential(scale=0.5, size=MIN_POINTS - 1), mc
    )

    checks = (
        ("pure exponential", pure_result, "1"),
        ("promoted tail", type2_result, "2"),
        ("mostly promoted", type3_result, "3"),
        ("short sample", skipped_result, "skipped"),
    )
    for label, result, expected in checks:
        print(
            f"Self-test {label}: type={result.type}, "
            f"n_clean={result.n_clean}, upper_cutoff={result.upper_cutoff}"
        )
        assert result.type == expected, (
            f"{label} classified as {result.type!r}; expected {expected!r}."
        )
    assert abs(type2_result.upper_cutoff - (mc + type2_threshold)) < 0.1, (
        "Type 2 upper cutoff was not close to the promotion threshold."
    )
    assert np.isfinite(pure_result.b_value)
    assert np.isnan(pure_result.runaway_probability)
    assert np.isfinite(type2_result.b_value)
    assert np.isclose(
        type2_result.runaway_probability,
        type2_result.m / type2_result.n_clean,
    )
    assert np.isfinite(type2_result.gap_size)
    assert np.isnan(type3_result.b_value)
    assert np.isclose(
        type3_result.runaway_probability,
        type3_result.m / type3_result.n_clean,
    )
    assert np.isnan(skipped_result.b_value)
    non_numeric_fields = {
        "batch_id", "Mc", "Mc_source", "n_raw", "n_clean", "n_failed", "type",
        "gap_reliable", "detector_name", "flags",
    }
    for result_field in fields(DetectionResult):
        if result_field.name not in non_numeric_fields:
            assert np.isnan(getattr(skipped_result, result_field.name)), (
                f"Skipped result field {result_field.name!r} must be NaN."
            )


def main() -> None:
    run_self_tests()
    results = analyze_folders()
    save_results(results)
    names = results["subfolder_names"]
    print(f"Processed {len(names)} batch subfolders.")
    for label in ("A", "B"):
        lengths = [results[f"batches_{label}"][name].size for name in names]
        classification_counts = {
            str(kind): int(np.count_nonzero(results[f"type_{label}"] == kind))
            for kind in ("1", "2", "3", "skipped")
        }
        metric_counts = {
            key: int(np.isfinite(results[f"{key}_{label}"]).sum())
            for key in ("bValues", "P_runaway", "gapSizes")
        }
        print(
            f"Folder {label}: {len(lengths)} batches, value counts={lengths}, "
            f"classifications={classification_counts}, "
            f"calculated metrics={metric_counts}"
        )
    print(f"Included raw data arrays for batches: {results['included_batch_names'].tolist()}")
    print(f"Saved results to {OUTPUT_NPZ}")


if __name__ == "__main__":
    main()
