#!/usr/bin/env python3
"""Create model input folders for every combination of D_c and tau_0."""

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import Circle
import numpy as np


# Edit these values before running the script in Spyder.
NMAX = 256
D_c_vals = np.array([0.223333, 0.446667, 0.67, 0.89333, 1.11667, 1.34, 1.5633, 1.78667, 2.01, 2.23333])*1/4 # [mm]
tau_0_vals = np.array([0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5]) # [MPa]
X0 = [128.0]
Y0 = [128.0]
Rini = [3.35]

mu = 30e3 # [MPa]
tau_y = 5 # [MPa]
tau_r = 0

OUTPUT_DIR = Path(__file__).resolve().parent / "savedDcMaps/rupture_testing"


def D_c_hat(D_c, mu, R, tau_y, tau_r):
    "Compute D_c_hat"
    D_c_hat = (D_c * mu) / (R * (tau_y - tau_r))
    return D_c_hat


def T_e_hat(tau_0, tau_y, tau_r):
    "Compute T_e_hat"
    T_e_hat = (tau_0 - tau_r) / (tau_y - tau_r)
    return T_e_hat


def _validate_inputs(nmax, dc_values, tau_values, x0, y0, radii):
    if not isinstance(nmax, (int, np.integer)) or nmax <= 0:
        raise ValueError("NMAX must be a positive integer.")
    if len(dc_values) == 0 or len(tau_values) == 0:
        raise ValueError("D_c_vals and tau_0_vals must both contain values.")
    if len(x0) != len(y0) or len(x0) != len(radii):
        raise ValueError("X0, Y0, and Rini must have the same number of values.")

    numeric_values = np.asarray(
        [*dc_values, *tau_values, *x0, *y0, *radii], dtype=float
    )
    if not np.all(np.isfinite(numeric_values)):
        raise ValueError("All input values must be finite numbers.")
    if np.any(np.asarray(radii, dtype=float) < 0):
        raise ValueError("Rini radii must be non-negative.")
    if np.any(np.asarray(x0, dtype=float) < 0) or np.any(
        np.asarray(x0, dtype=float) >= nmax
    ):
        raise ValueError("X0 coordinates must lie within the map (0 to NMAX - 1).")
    if np.any(np.asarray(y0, dtype=float) < 0) or np.any(
        np.asarray(y0, dtype=float) >= nmax
    ):
        raise ValueError("Y0 coordinates must lie within the map (0 to NMAX - 1).")


def _save_map_plot(path, heterogeneity, stress_field, x0, y0, radii, dc, tau):
    fig, axes = plt.subplots(2, 1, figsize=(8, 12), constrained_layout=True)
    map_extent = (-0.5, heterogeneity.shape[1] - 0.5, -0.5, heterogeneity.shape[0] - 0.5)

    for ax, data, title, colorbar_label in (
        (axes[0], heterogeneity, "Heterogeneity map", r"$D_c$"),
        (axes[1], stress_field, "Stress field", r"$\tau_0$"),
    ):
        image = ax.imshow(data, origin="lower", extent=map_extent, aspect="equal")
        fig.colorbar(image, ax=ax, label=colorbar_label)
        ax.scatter(x0, y0, marker="x", color="red", zorder=3)
        for x, y, radius in zip(x0, y0, radii):
            ax.add_patch(
                Circle((x, y), radius, fill=False, edgecolor="red", linewidth=1.2)
            )
        ax.set(
            title=title,
            xlabel="X",
            ylabel="Y",
            xlim=map_extent[:2],
            ylim=map_extent[2:],
        )

    fig.suptitle(f"D_c = {dc:g}, tau_0 = {tau:g}")
    fig.savefig(path, dpi=150)
    plt.close(fig)


def create_input_folders(
    output_dir, nmax, dc_values, tau_values, x0, y0, radii
):
    """Write all model inputs and plots, with D_c varying fastest."""
    _validate_inputs(nmax, dc_values, tau_values, x0, y0, radii)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    x0_array = np.asarray(x0, dtype=np.float64)
    y0_array = np.asarray(y0, dtype=np.float64)
    radii_array = np.asarray(radii, dtype=np.float64)
    case_number = 0

    for dc in dc_values:
        for tau in tau_values:
            case_number += 1
            case_dir = output_dir / str(case_number)
            case_dir.mkdir(parents=True, exist_ok=True)

            heterogeneity = np.full((nmax, nmax), dc, dtype=np.float64)
            stress_field = np.full((nmax, nmax), tau, dtype=np.float64)
            heterogeneity.ravel(order="F").tofile(case_dir / "hetero.bin")
            stress_field.ravel(order="F").tofile(case_dir / "stressField.bin")
            x0_array.tofile(case_dir / "X0_trig.bin")
            y0_array.tofile(case_dir / "Y0_trig.bin")
            radii_array.tofile(case_dir / "Rinis.bin")

            _save_map_plot(
                case_dir / "input_maps.png",
                heterogeneity,
                stress_field,
                x0_array,
                y0_array,
                radii_array,
                dc,
                tau,
            )

            with (case_dir / "function_values.txt").open(
                "w", encoding="utf-8"
            ) as output_file:
                output_file.write(f"D_c_hat: {D_c_hat(dc*10**(-3), mu*10**6, 4*Rini[0], tau_y*10**6, tau_r*10**6)}\n") #careful here, put in Rini placeholder!
                output_file.write(f"T_e_hat: {T_e_hat(tau*10**6, tau_y*10**6, tau_r*10**6)}\n")
                
            with (case_dir / "asperityCount.txt").open(
                "w", encoding="utf-8"
            ) as output_file:
                output_file.write(f"{len(X0)}")

    return case_number


if __name__ == "__main__":
    count = create_input_folders(
        OUTPUT_DIR, NMAX, D_c_vals, tau_0_vals, X0, Y0, Rini
    )
    print(f"Created or updated {count} input folders in {OUTPUT_DIR}")
