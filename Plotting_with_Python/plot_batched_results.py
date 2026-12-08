"""Create color maps from the saved batched magnitude analysis results."""

from pathlib import Path
import re
import warnings

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import BoundaryNorm, ListedColormap, LogNorm
from matplotlib.lines import Line2D
import matplotlib.patheffects as path_effects


# Configuration
RESULTS_FILE = Path(__file__).with_name("batched_magnitude_results_v1point5.npz")
OUTPUT_DIR = Path(__file__).with_name("batched_magnitude_colormaps")
MAP_DATA_ROOT = Path("/media/viktor/Volume/data/phaseTransition_3010/infofiles")
SIMULATION_DATA_ROOT = Path("/media/viktor/Volume/data/phaseTransition_3010/datafiles")
# MAP_DATA_ROOT = Path("/media/viktor/Volume/data/phaseTransition_0911_b2/infofiles")
# SIMULATION_DATA_ROOT = Path("/media/viktor/Volume/data/phaseTransition_0911_b2/datafiles")
HETEROGENEITY_MAP_SHAPE = (256, 256)
FIELD_DATA_MAGNITUDE_THRESHOLD = 3.0
FIELD_DATA_RUNAWAY_AREA_THRESHOLD = 0.90
MAX_SUBPLOTS_PER_ROW = 5

# Batch-index ranges are inclusive and 1-based in the result archive's natural
# batch order. A partial S-value range fills cover ratios from left to right;
# any unfilled cover cells remain NaN. Batch indices omitted from this list are
# excluded from the maps, and their S-values do not extend the y-axis.
COVER_RATIOS = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8]  # Example: [0.05, 0.10, 0.15, 0.20, 0.25, 0.30]
BATCH_S_VALUE_RANGES = [    # b = 1.5
    (1, 6, 0.5),
    (7, 12, 0.4),
    (13, 18, 0.3),
    (19, 24, 0.2),
    (25, 30, 0.1),
    (31, 36, 0.01),
#    (37, 42, 1.0),
#    (43, 48, 1.5),
    (49, 54, 0.6),
    (55, 60, 0.7),
    (61, 66, 0.8),
    (67, 72, 0.9),
]

# BATCH_S_VALUE_RANGES = [    # b = 2
# #    (1, 6, 1),
#     (7, 12, 0.9),
#     (13, 18, 0.8),
#     (19, 24, 0.7),
#     (25, 30, 0.6),
#     (31, 36, 0.5),
#     (37, 42, 0.4),
#     (43, 48, 0.3),
#     (49, 54, 0.2),
#     (55, 60, 0.1),
#     (61, 66, 0.01),
# ]

# Non-finite values stay blank except in the runaway-probability map, where
# undefined classifications are intentionally displayed as zero.
HISTOGRAM_BINS = 20

SHOW_PLOTS = False


def _axis_values(values, name: str, expected_size: int) -> np.ndarray:
    """Validate and return a strictly increasing plotting-axis vector."""
    if values is None:
        raise ValueError(f"Set {name} in the configuration section before plotting.")
    axis = np.asarray(values, dtype=float)
    if axis.ndim != 1 or axis.size != expected_size:
        raise ValueError(f"{name} must contain exactly {expected_size} values.")
    if not np.all(np.isfinite(axis)) or np.any(np.diff(axis) <= 0):
        raise ValueError(f"{name} values must be finite and strictly increasing.")
    return axis


def _cell_edges(centers: np.ndarray) -> np.ndarray:
    """Calculate pcolormesh edges from increasing cell-center coordinates."""
    midpoints = (centers[:-1] + centers[1:]) / 2
    return np.concatenate(
        (
            [centers[0] - (midpoints[0] - centers[0])],
            midpoints,
            [centers[-1] + (centers[-1] - midpoints[-1])],
        )
    )


def _batch_s_value_groups(
    ranges: list[tuple[int, int, float]], batch_count: int, cover_count: int
) -> tuple[np.ndarray, list[tuple[int, int, int, float]]]:
    """Validate batch-index ranges and return their S values and index bounds."""
    groups = []
    assigned = np.zeros(batch_count, dtype=bool)
    seen_s_values = set()
    for rule in ranges:
        if len(rule) != 3:
            raise ValueError("Each S-value range must be a (first, last, S-value) triple.")
        first, last, s_value = rule
        if (
            not isinstance(first, (int, np.integer))
            or isinstance(first, bool)
            or not isinstance(last, (int, np.integer))
            or isinstance(last, bool)
            or first < 1
            or last < first
            or last > batch_count
        ):
            raise ValueError(f"Invalid batch range {rule!r} for {batch_count} batches.")
        count = last - first + 1
        if count > cover_count:
            raise ValueError(
                f"Range {first}-{last} contains {count} batches, exceeding "
                f"the {cover_count} cover-ratio positions."
            )
        try:
            s_value = float(s_value)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Invalid S-value in range {rule!r}.") from exc
        if not np.isfinite(s_value):
            raise ValueError(f"S-value in range {rule!r} must be finite.")
        if s_value in seen_s_values:
            raise ValueError(f"Multiple batch ranges map to S-value {s_value}.")
        seen_s_values.add(s_value)

        start, stop = first - 1, last
        if np.any(assigned[start:stop]):
            raise ValueError(f"Overlapping S-value batch range {first}-{last}.")
        assigned[start:stop] = True
        groups.append((start, stop, count, s_value))

    if not groups:
        raise ValueError("Configure at least one batch range with an S-value.")

    s_axis = np.unique([group[3] for group in groups])
    return s_axis, groups


def load_results(results_file: Path = RESULTS_FILE) -> dict[str, np.ndarray]:
    """Load saved result vectors, metadata, and selected raw batch arrays."""
    with np.load(Path(results_file), allow_pickle=False) as archive:
        required = {
            "subfolder_names",
            "bValues_A", "P_runaway_A", "gapSizes_A",
            "bValues_B", "P_runaway_B", "gapSizes_B",
            "type_A", "type_B",
            "cluster_magnitude_B", "gap_size_B", "upper_cutoff_B",
            "k_below_B", "cutoffMagnitudes_B",
            "relative_gap_size_B",
            "largest_nonrunaway_below_cluster_magnitude_B",
            "powerlaw_lower_cutoff_A", "powerlaw_upper_cutoff_A", "powerlaw_n_A",
            "powerlaw_lower_cutoff_B", "powerlaw_upper_cutoff_B", "powerlaw_n_B",
        }
        missing = required - set(archive.files)
        if missing:
            raise KeyError(f"Results archive is missing keys: {', '.join(sorted(missing))}")
        return {key: archive[key] for key in archive.files}


def plotHistoCum(
    data,
    bins,
    figLabels=None,
    figTitle=None,
    figSubTitle=None,
    bVal=None,
):
    """Plot complementary empirical CDFs, following analyzingMagnitudes.py."""
    fig = plt.figure(figsize=(6, 8))
    ax = fig.add_subplot(1, 1, 1)
    for current_data in data:
        ax.ecdf(current_data, complementary=True, linewidth=3)
    ax.set_yscale("log", base=10)

    if figLabels is not None:
        fig.supxlabel(figLabels[0])
        fig.supylabel(figLabels[1])

    if figTitle not in (None, "None"):
        fig.suptitle(figTitle, fontsize=16)
        if figSubTitle is not None:
            ax.set_title(figSubTitle, fontsize=12)

    ax.grid(True)
    return ax


def GRlaw(magnitudes: np.ndarray, cutoff_magnitude: float, b_value: float) -> np.ndarray:
    """Return the Gutenberg–Richter line used by analyzingMagnitudes.py."""
    return 10 ** (-b_value * (magnitudes - cutoff_magnitude))


def _read_float64_field(path: Path, shape: tuple[int, ...]) -> np.ndarray:
    """Read an unformatted Fortran float64 field and validate its dimensions.

    The generator writes raw double-precision arrays. Reshaping with Fortran
    ordering reconstructs the rupture-time fields; the heterogeneity map is
    written via NumPy ``tofile`` after a transpose and is reshaped in its saved
    row-major order by its caller.
    """
    values = np.fromfile(path, dtype=np.float64)
    expected_size = int(np.prod(shape))
    if values.size != expected_size:
        raise ValueError(f"{path} contains {values.size} values; expected {expected_size}.")
    return values.reshape(shape, order="F")


def _event_outcomes_for_setup(
    setup_id: int,
    batch_name: str,
    batch_index: int,
    results: dict[str, np.ndarray],
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Load one setup's trigger coordinates and categorize its simulated runs.

    B run magnitudes are paired to the saved X0/Y0 trigger coordinates by their
    1-based event/run order. Events below the batch's Mc are failed; events at
    or above Mc are successful unless identified as runaway by the selected
    detector. Field detection reuses its magnitude and ruptured-area thresholds;
    cluster-search detection marks the detector's top ``m`` cleaned events.
    """
    setup_folder = MAP_DATA_ROOT / str(setup_id)
    x_path, y_path = setup_folder / "X0.bin", setup_folder / "Y0.bin"
    if not x_path.is_file() or not y_path.is_file():
        raise FileNotFoundError(f"Missing trigger coordinates for setup {setup_id}: {x_path}, {y_path}")
    x_coordinates = np.fromfile(x_path, dtype=np.float64)
    y_coordinates = np.fromfile(y_path, dtype=np.float64)
    if x_coordinates.size != y_coordinates.size:
        raise ValueError(
            f"Setup {setup_id} has {x_coordinates.size} X coordinates and "
            f"{y_coordinates.size} Y coordinates."
        )

    magnitude_path = (
        SIMULATION_DATA_ROOT
        / batch_name
        / f"eventMagnitudes_{setup_id}.txt"
    )
    if not magnitude_path.is_file():
        raise FileNotFoundError(f"Missing event magnitudes for setup {setup_id}: {magnitude_path}")
    magnitudes = np.asarray(np.loadtxt(magnitude_path, dtype=float, ndmin=1), dtype=float).ravel()
    if magnitudes.size != x_coordinates.size:
        raise ValueError(
            f"Setup {setup_id} has {magnitudes.size} B runs but "
            f"{x_coordinates.size} trigger coordinates."
        )

    cutoff = float(results["cutoffMagnitudes_B"][batch_index])
    finite = np.isfinite(magnitudes)
    failed = finite & (magnitudes < cutoff)
    successful = finite & (magnitudes >= cutoff)
    runaway = np.zeros(magnitudes.size, dtype=bool)
    detector_name = str(results["detector_name_B"][batch_index])

    if detector_name == "field_data":
        magnitude_threshold = float(
            results.get(
                "field_data_magnitude_threshold",
                np.asarray(FIELD_DATA_MAGNITUDE_THRESHOLD),
            )
        )
        area_threshold = float(
            results.get(
                "field_data_runaway_area_threshold",
                np.asarray(FIELD_DATA_RUNAWAY_AREA_THRESHOLD),
            )
        )
        run_root = (
            SIMULATION_DATA_ROOT
            / f"data_{setup_id}"
            / str(setup_id)
            / "fieldData"
            / "runs"
        )
        for event_index in np.flatnonzero(successful):
            magnitude = magnitudes[event_index]
            if magnitude <= magnitude_threshold:
                continue
            field_path = run_root / str(event_index + 1) / "ruptureTimes0.bin"
            if not field_path.is_file():
                raise FileNotFoundError(
                    f"Missing rupture field for setup {setup_id}, run {event_index + 1}: "
                    f"{field_path}"
                )
            rupture_time = _read_float64_field(field_path, (256, 256, 2))[:, :, 1]
            ruptured_fraction = np.count_nonzero(rupture_time != -1) / rupture_time.size
            runaway[event_index] = ruptured_fraction > area_threshold
    elif detector_name == "cluster_search":
        if str(results["type_B"][batch_index]) in ("2", "3"):
            cleaned_indices = np.flatnonzero(successful)
            cluster_size = int(results["m_B"][batch_index])
            if 0 < cluster_size <= cleaned_indices.size:
                sorted_indices = cleaned_indices[
                    np.argsort(magnitudes[cleaned_indices], kind="stable")
                ]
                runaway[sorted_indices[-cluster_size:]] = True
    else:
        raise ValueError(
            f"Unsupported B detector {detector_name!r} for per-event runaway markers."
        )

    successful &= ~runaway
    return x_coordinates, y_coordinates, failed, successful, runaway


def _dc_plot_color_limits(dc_map: np.ndarray, background_value: float = 1000.0) -> tuple[float, float]:
    """Match generator.py's logarithmic color limits for heterogeneity maps."""
    asperity_values = dc_map[np.isfinite(dc_map) & (dc_map < background_value)]
    if asperity_values.size == 0:
        raise ValueError("Heterogeneity map contains no finite asperity values.")
    dc_min = float(np.min(asperity_values))
    dc_max = float(np.max(asperity_values))
    background_gap = background_value - dc_max
    scale_margin = max(
        (dc_max - dc_min) * 0.1,
        np.finfo(float).eps * max(abs(dc_max), 1.0),
    )
    dc_plot_max = dc_max + min(scale_margin, background_gap * 0.5)
    return dc_min, dc_plot_max


def plot_trigger_outcome_maps(
    batch_name: str,
    batch_index: int,
    results: dict[str, np.ndarray],
    output_dir: Path,
) -> Path:
    """Plot each included batch's trigger outcomes on its heterogeneity maps.

    Each panel reproduces the generator's inferno/LogNorm heterogeneity-map
    display. A red, green, or white x marks a failed, successful non-runaway, or
    runaway trigger asperity respectively. Panels wrap at five columns so later
    batches with more setups automatically continue on additional rows.
    """
    match = re.fullmatch(r"batch_(\d+)_(\d+)", batch_name)
    if match is None:
        raise ValueError(f"Cannot extract setup range from batch name {batch_name!r}.")
    first_setup, last_setup = map(int, match.groups())
    setup_ids = list(range(first_setup, last_setup + 1))
    if not setup_ids:
        raise ValueError(f"No setup IDs found for {batch_name}.")

    columns = min(MAX_SUBPLOTS_PER_ROW, len(setup_ids))
    rows = (len(setup_ids) + columns - 1) // columns
    fig, axes = plt.subplots(
        rows,
        columns,
        figsize=(5 * columns, 4.5 * rows),
        squeeze=False,
    )
    fig.suptitle(f"Trigger asperity outcomes - {batch_name}")

    for axis, setup_id in zip(axes.flat, setup_ids):
        x_coordinates, y_coordinates, failed, successful, runaway = (
            _event_outcomes_for_setup(setup_id, batch_name, batch_index, results)
        )
        heterogeneity_path = MAP_DATA_ROOT / str(setup_id) / "hetero.bin"
        if not heterogeneity_path.is_file():
            raise FileNotFoundError(
                f"Missing heterogeneity map for setup {setup_id}: {heterogeneity_path}"
            )
        map_size = int(np.prod(HETEROGENEITY_MAP_SHAPE))
        flat_map = np.fromfile(heterogeneity_path, dtype=np.float64)
        if flat_map.size != map_size:
            raise ValueError(
                f"{heterogeneity_path} contains {flat_map.size} values; expected {map_size}."
            )
        # generator.py transposes the map before writing it with tofile.
        heterogeneity = flat_map.reshape(HETEROGENEITY_MAP_SHAPE)
        dc_vmin, dc_vmax = _dc_plot_color_limits(heterogeneity)
        dc_cmap = plt.get_cmap("inferno").copy()
        dc_cmap.set_over("#bdbdbd")
        image = axis.imshow(
            heterogeneity,
            norm=LogNorm(vmin=dc_vmin, vmax=dc_vmax),
            cmap=dc_cmap,
            origin="lower",
        )
        fig.colorbar(image, ax=axis, label="Dc [mm]", extend="max")

        # Plot categories separately to give each outcome a stable legend label.
        for mask, color, label in (
            (failed, "red", "Failed"),
            (successful, "green", "Successful, non-runaway"),
            (runaway, "white", "Runaway"),
        ):
            markers = axis.scatter(
                x_coordinates[mask],
                y_coordinates[mask],
                marker="x",
                s=18,
                linewidths=1.0,
                color=color,
                label=label,
                zorder=3,
            )
            if color == "white":
                markers.set_path_effects(
                    [path_effects.Stroke(linewidth=2, foreground="black"), path_effects.Normal()]
                )

        axis.set_title(f"Setup {setup_id}, {x_coordinates.size} triggers")
        axis.set_xlabel("x [elements]")
        axis.set_ylabel("y [elements]")

    for axis in axes.flat[len(setup_ids):]:
        axis.set_visible(False)

    legend_handles = [
        Line2D(
            [],
            [],
            marker="x",
            linestyle="None",
            color=color,
            markersize=6,
            label=label,
        )
        for color, label in (
            ("red", "Failed"),
            ("green", "Successful, non-runaway"),
            ("white", "Runaway"),
        )
    ]
    legend = fig.legend(
        handles=legend_handles,
        loc="upper right",
        bbox_to_anchor=(0.99, 0.99),
        framealpha=0.9,
    )
    legend.get_lines()[2].set_path_effects(
        [path_effects.Stroke(linewidth=2, foreground="black"), path_effects.Normal()]
    )
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    output_path = Path(output_dir) / f"trigger_outcomes_{batch_name}.png"
    fig.savefig(output_path, dpi=180)
    plt.close(fig)
    return output_path


def reshape_results(
    results: dict[str, np.ndarray],
    cover_ratios=COVER_RATIOS,
    batch_s_value_ranges=BATCH_S_VALUE_RANGES,
) -> dict[str, np.ndarray]:
    """Arrange each result vector as rows of S-values by columns of cover ratios."""
    covers = _axis_values(cover_ratios, "COVER_RATIOS", 6)
    names = np.asarray(results["subfolder_names"])
    s_axis, groups = _batch_s_value_groups(batch_s_value_ranges, names.size, covers.size)

    grids = {}
    for key in (
        "bValues_A", "P_runaway_A", "gapSizes_A",
        "bValues_B", "P_runaway_B", "gapSizes_B",
    ):
        vector = np.asarray(results[key], dtype=float)
        if vector.ndim != 1 or vector.size != names.size:
            raise ValueError(f"{key} must contain exactly {names.size} values.")
        grid = np.full((s_axis.size, covers.size), np.nan, dtype=float)
        for start, stop, count, s_value in groups:
            row = int(np.searchsorted(s_axis, s_value))
            grid[row, :count] = vector[start:stop]
        grids[key] = grid

    relative_gap = np.asarray(results["relative_gap_size_B"], dtype=float)
    if relative_gap.ndim != 1 or relative_gap.size != names.size:
        raise ValueError(f"relative_gap_size_B must contain exactly {names.size} values.")
    relative_gap_grid = np.full((s_axis.size, covers.size), np.nan, dtype=float)
    for start, stop, count, s_value in groups:
        row = int(np.searchsorted(s_axis, s_value))
        relative_gap_grid[row, :count] = relative_gap[start:stop]
    grids["relativeGapSizes_B"] = relative_gap_grid

    # Encode only plotted classifications as 1/2/3; skipped batches and any
    # future/unrecognized category stay masked instead of receiving a false class.
    for case in ("A", "B"):
        classifications = np.asarray(results[f"type_{case}"]).astype(str)
        if classifications.ndim != 1 or classifications.size != names.size:
            raise ValueError(f"type_{case} must contain exactly {names.size} values.")
        grid = np.full((s_axis.size, covers.size), np.nan, dtype=float)
        for start, stop, count, s_value in groups:
            row = int(np.searchsorted(s_axis, s_value))
            for offset, classification in enumerate(classifications[start:stop]):
                if classification in ("1", "2", "3"):
                    grid[row, offset] = float(classification)
        grids[f"classification_{case}"] = grid
    return grids


def plot_results(
    results: dict[str, np.ndarray],
    cover_ratios=COVER_RATIOS,
    batch_s_value_ranges=BATCH_S_VALUE_RANGES,
    output_dir: Path = OUTPUT_DIR,
    show: bool = SHOW_PLOTS,
) -> list[Path]:
    """Save metric/classification maps and the existing per-batch plots."""
    if not isinstance(HISTOGRAM_BINS, int) or not 10 <= HISTOGRAM_BINS <= 25:
        raise ValueError("HISTOGRAM_BINS must be an integer between 10 and 25.")

    covers = _axis_values(cover_ratios, "COVER_RATIOS", 6)
    s_axis, s_groups = _batch_s_value_groups(
        batch_s_value_ranges, len(results["subfolder_names"]), covers.size
    )
    grids = reshape_results(results, covers, batch_s_value_ranges)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    point_x, point_y = np.meshgrid(covers, s_axis)
    data_mask = np.zeros((s_axis.size, covers.size), dtype=bool)
    for _, _, count, s_value in s_groups:
        row = int(np.searchsorted(s_axis, s_value))
        data_mask[row, :count] = True
    x_edges = _cell_edges(covers)
    y_edges = _cell_edges(s_axis)
    titles = {
        "bValues": "b-value",
        "P_runaway": "Runaway probability",
        "gapSizes": "Gap size",
    }
    saved_paths = []
    for measure, title in titles.items():
        for case in ("A", "B"):
            key = f"{measure}_{case}"
            values = np.asarray(grids[key], dtype=float)
            if measure == "P_runaway":
                # Preserve actual zero probabilities and map only undefined
                # cells (NaNs) to zero for this visualization.
                values = np.nan_to_num(values, nan=0.0)

            fig, ax = plt.subplots()
            mesh = ax.pcolormesh(
                x_edges,
                y_edges,
                np.ma.masked_invalid(values),
                shading="flat",
                cmap="inferno",
            )
            ax.scatter(
                point_x[data_mask],
                point_y[data_mask],
                facecolors="white",
                edgecolors="black",
                linewidths=0.6,
                s=34,
                zorder=3,
                label="Data points",
            )
            #ax.set_ylim([0,0.9])
            ax.set_xlabel("Cover ratio")
            ax.set_ylabel("S-value")
            ax.set_xticks(covers)
            ax.set_yticks(s_axis)
            ax.set_title(f"{title} - Case {case}")
            ax.legend(loc="best")
            fig.colorbar(mesh, ax=ax, label=title)
            fig.tight_layout()
            output_path = output_dir / f"{measure}_{case}.png"
            fig.savefig(output_path, dpi=200)
            saved_paths.append(output_path)
            if show:
                plt.show()
            plt.close(fig)

    # Relative gaps are derived from simulation-field detections and therefore
    # are plotted for B only; A has no corresponding field-based event labels.
    values = np.ma.masked_invalid(grids["relativeGapSizes_B"])
    fig, ax = plt.subplots()
    mesh = ax.pcolormesh(
        x_edges,
        y_edges,
        values,
        shading="flat",
        cmap="inferno",
    )
    ax.scatter(
        point_x[data_mask],
        point_y[data_mask],
        facecolors="white",
        edgecolors="black",
        linewidths=0.6,
        s=34,
        zorder=3,
        label="Data points",
    )
    ax.set_xlabel("Cover ratio")
    ax.set_ylabel("S-value")
    ax.set_xticks(covers)
    ax.set_yticks(s_axis)
    ax.set_title("Relative runaway-cluster gap size - Case B")
    ax.legend(loc="best")
    fig.colorbar(mesh, ax=ax, label="Relative gap size")
    fig.tight_layout()
    output_path = output_dir / "relativeGapSizes_B.png"
    fig.savefig(output_path, dpi=200)
    saved_paths.append(output_path)
    if show:
        plt.show()
    plt.close(fig)

    classification_cmap = ListedColormap(["#4C78A8", "#F2A541", "#D45050"])
    classification_norm = BoundaryNorm([0.5, 1.5, 2.5, 3.5], classification_cmap.N)
    for case in ("A", "B"):
        values = grids[f"classification_{case}"]
        fig, ax = plt.subplots()
        mesh = ax.pcolormesh(
            x_edges,
            y_edges,
            np.ma.masked_invalid(values),
            shading="flat",
            cmap=classification_cmap,
            norm=classification_norm,
        )
        ax.scatter(
            point_x[data_mask],
            point_y[data_mask],
            facecolors="white",
            edgecolors="black",
            linewidths=0.6,
            s=34,
            zorder=3,
            label="Data points",
        )
        ax.set_xlabel("Cover ratio")
        ax.set_ylabel("S-value")
        ax.set_xticks(covers)
        ax.set_yticks(s_axis)
        ax.set_title(f"Classification - Case {case}")
        ax.legend(loc="best")
        colorbar = fig.colorbar(mesh, ax=ax, ticks=[1, 2, 3])
        colorbar.ax.set_yticklabels(["Type 1", "Type 2", "Type 3"])
        colorbar.set_label("Classification")
        fig.tight_layout()
        output_path = output_dir / f"classification_{case}.png"
        fig.savefig(output_path, dpi=200)
        saved_paths.append(output_path)
        if show:
            plt.show()
        plt.close(fig)

    included_names = np.asarray(results.get("included_batch_names", []), dtype=str)
    all_names = np.asarray(results["subfolder_names"], dtype=str)
    for batch_name in included_names:
        safe_name = re.sub(r"[^A-Za-z0-9._-]+", "_", batch_name)
        batch_indices = np.flatnonzero(all_names == batch_name)
        if batch_indices.size != 1:
            raise ValueError(
                f"Expected exactly one result-vector entry for {batch_name!r}; "
                f"found {batch_indices.size}."
            )
        batch_index = int(batch_indices[0])
        try:
            output_path = plot_trigger_outcome_maps(
                batch_name, batch_index, results, output_dir
            )
        except (OSError, ValueError) as exc:
            warnings.warn(
                f"{batch_name}: could not plot trigger outcomes: {exc}"
            )
        else:
            saved_paths.append(output_path)

        batch_group = next(
            (group for group in s_groups if group[0] <= batch_index < group[1]),
            None,
        )
        if batch_group is None:
            warnings.warn(
                f"{batch_name} has no configured S-value; skipping its individual plots."
            )
            continue
        group_start, _, group_count, batch_s_value = batch_group
        cover_index = batch_index - group_start
        if cover_index >= group_count:
            raise ValueError(
                f"No cover-ratio coordinate configured for {batch_name!r}."
            )
        coordinate_title = (
            f"cover ratio = {covers[cover_index]:g}, "
            f"S-value = {batch_s_value:g}"
        )
        for case in ("A", "B"):
            key = f"data_{case}__{batch_name}"
            if key not in results:
                raise KeyError(
                    f"Archive lists {batch_name!r} as included but is missing {key!r}."
                )
            values = np.asarray(results[key], dtype=float).ravel()
            finite_values = values[np.isfinite(values)]
            if finite_values.size == 0:
                warnings.warn(
                    f"{batch_name} case {case} has no finite values; skipping histogram."
                )
                continue
            if finite_values.size != values.size:
                warnings.warn(
                    f"{batch_name} case {case}: ignoring "
                    f"{values.size - finite_values.size} non-finite histogram values."
                )

            fig, ax = plt.subplots()
            ax.hist(finite_values, bins=HISTOGRAM_BINS)
            ax.set_xlabel("magnitude")
            ax.set_ylabel("Count")
            ax.set_title(
                f"Input values for {batch_name} - Case {case}\n{coordinate_title}"
            )
            fig.tight_layout()
            output_path = output_dir / f"histogram_{case}_{safe_name}.png"
            fig.savefig(output_path, dpi=200)
            saved_paths.append(output_path)
            if show:
                plt.show()
            plt.close(fig)

        key_a = f"matched_A__{batch_name}"
        key_b = f"matched_B__{batch_name}"
        if key_a not in results or key_b not in results:
            raise KeyError(
                f"Archive is missing matched trigger data for {batch_name!r}; "
                "rerun the analysis script to create it."
            )
        matched_a = np.asarray(results[key_a], dtype=float).ravel()
        matched_b = np.asarray(results[key_b], dtype=float).ravel()
        if matched_a.size != matched_b.size:
            raise ValueError(
                f"Matched trigger arrays for {batch_name} have unequal lengths "
                f"({matched_a.size} A values, {matched_b.size} B values)."
            )
        finite_pairs = np.isfinite(matched_a) & np.isfinite(matched_b)
        if not np.all(finite_pairs):
            warnings.warn(
                f"{batch_name}: omitting {np.count_nonzero(~finite_pairs)} "
                "non-finite matched pairs from the scatter plot."
            )
        matched_a = matched_a[finite_pairs]
        matched_b = matched_b[finite_pairs]
        if matched_a.size == 0:
            warnings.warn(f"{batch_name}: no finite matched pairs; skipping scatter plot.")
            continue

        order = np.argsort(matched_a, kind="stable")[::-1]
        expected = matched_a[order]
        observed = matched_b[order]
        fig, ax = plt.subplots()
        ax.scatter(expected, expected, s=22, alpha=0.7, label="A: expected")
        ax.scatter(expected, observed, s=22, alpha=0.7, label="B: simulated")
        limits = (
            min(float(expected.min()), float(observed.min())),
            max(float(expected.max()), float(observed.max())),
        )
        ax.plot(limits, limits, color="black", linestyle="--", linewidth=1, label="Identity")

        # Case B's detected runaway cluster is summarized by its median
        # magnitude, which is shown even when its gap is only informational.
        cluster_magnitude = float(results["cluster_magnitude_B"][batch_index])
        batch_type = str(results["type_B"][batch_index])
        if batch_type in ("2", "3") and np.isfinite(cluster_magnitude):
            ax.axhline(
                cluster_magnitude,
                color="tab:red",
                linestyle=":",
                linewidth=1.5,
                label=f"B runaway cluster median = {cluster_magnitude:.3g}",
            )

        gap_size = float(results["gap_size_B"][batch_index])
        gap_bottom = float(
            results["largest_nonrunaway_below_cluster_magnitude_B"][batch_index]
        )
        gap_top = cluster_magnitude
        if (
            batch_type in ("2", "3")
            and np.isfinite(gap_size)
            and gap_size > 0
            and np.isfinite(gap_bottom)
            and np.isfinite(gap_top)
        ):
            closest_cluster_point = int(np.argmin(np.abs(observed - gap_top)))
            # Offset the arrow slightly from the point itself so its endpoints
            # remain visible alongside the cluster markers and lower-left legend.
            arrow_x = float(expected[closest_cluster_point]) + 0.04 * (
                limits[1] - limits[0]
            )
            ax.annotate(
                "",
                xy=(arrow_x, gap_top),
                xytext=(arrow_x, gap_bottom),
                arrowprops={"arrowstyle": "<->", "color": "tab:red", "lw": 1.5},
            )
            gap_label = f"gap = {gap_size:.3g}"
            ax.annotate(
                gap_label,
                xy=(arrow_x, (gap_top + gap_bottom) / 2),
                xytext=(7, 0),
                textcoords="offset points",
                color="tab:red",
                ha="left",
                va="center",
                bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.8, "pad": 1},
            )
            # Annotations do not reliably expand Matplotlib's data limits.
            y_limits = ax.get_ylim()
            ax.set_ylim(
                min(y_limits[0], gap_bottom),
                max(y_limits[1], gap_top),
            )

        ax.set_xlim([1, 1.5])
        ax.set_xlabel("expected magnitude")
        ax.set_ylabel("magnitude")
        ax.set_title(
            f"Expected vs simulated magnitudes - {batch_name}\n{coordinate_title}"
        )
        # Keep the legend in the lower-left empty region so it does not cover
        # the cluster boundary or the gap annotation.
        ax.legend(loc="lower left")
        fig.tight_layout()
        output_path = output_dir / f"combined_{safe_name}.png"
        fig.savefig(output_path, dpi=200)
        saved_paths.append(output_path)
        if show:
            plt.show()
        plt.close(fig)

        arrays = {}
        for case in ("A", "B"):
            key = f"data_{case}__{batch_name}"
            if key not in results:
                raise KeyError(f"Archive is missing selected batch array {key!r}.")
            values = np.asarray(results[key], dtype=float).ravel()
            values = values[np.isfinite(values)]
            if values.size == 0:
                raise ValueError(f"{key} contains no finite magnitudes to plot.")
            arrays[case] = values

        matched_a = np.asarray(results[key_a], dtype=float).ravel()
        matched_b = np.asarray(results[key_b], dtype=float).ravel()
        finite_pairs = np.isfinite(matched_a) & np.isfinite(matched_b)
        matched_a = matched_a[finite_pairs]
        matched_b = matched_b[finite_pairs]
        ascending_order = np.argsort(matched_b, kind="stable")
        ordered_a = matched_a[ascending_order]
        ordered_b = matched_b[ascending_order]

        fig, ax = plt.subplots()
        indices = np.arange(ordered_a.size)
        ax.scatter(
            indices,
            ordered_a,
            s=18,
            alpha=0.75,
            label="Case A: trigger asperities",
        )
        ax.scatter(
            indices,
            ordered_b,
            s=18,
            alpha=0.75,
            label="Case B: corresponding simulations",
        )
        ax.set_xlabel("index")
        ax.set_ylabel("magnitude")
        ax.set_title(f"Ascending magnitudes - {batch_name}\n{coordinate_title}")
        ax.legend()
        ax.grid(True)
        fig.tight_layout()
        output_path = output_dir / f"ordered_magnitudes_{safe_name}.png"
        fig.savefig(output_path, dpi=200)
        saved_paths.append(output_path)
        if show:
            plt.show()
        plt.close(fig)

        ax = plotHistoCum(
            [arrays["A"], arrays["B"]],
            HISTOGRAM_BINS,
            figLabels=("magnitude", "Exceedance probability"),
            figTitle=(
                f"Magnitude exceedance curves - {batch_name}\n{coordinate_title}"
            ),
        )
        ecdf_lines = ax.lines[-2:]
        for case, ecdf_line in zip(("A", "B"), ecdf_lines):
            b_value = float(results[f"bValues_{case}"][batch_index])
            cutoff = float(results[f"cutoffMagnitudes_{case}"][batch_index])
            if not np.isfinite(b_value) or not np.isfinite(cutoff):
                warnings.warn(
                    f"{batch_name} case {case}: cannot draw Gutenberg–Richter "
                    "line because its b-value or cutoff is non-finite."
                )
                continue
            magnitude_range = np.linspace(
                float(np.min(arrays[case])),
                float(np.max(arrays[case])),
                100,
            )
            color = ecdf_line.get_color()
            ecdf_line.set_label(f"{case} data (b={b_value:.3f})")
            ax.plot(
                magnitude_range,
                GRlaw(magnitude_range, cutoff, b_value),
                color=color,
                linestyle="--",
                label=f"{case} GR fit (b={b_value:.3f})",
            )
        ax.legend()
        fig = ax.figure
        fig.tight_layout()
        output_path = output_dir / f"exceedance_{safe_name}.png"
        fig.savefig(output_path, dpi=200)
        saved_paths.append(output_path)
        if show:
            plt.show()
        plt.close(fig)
    return saved_paths


def main() -> None:
    results = load_results()
    paths = plot_results(results)
    for path in paths:
        print(f"Saved {path}")


if __name__ == "__main__":
    main()
