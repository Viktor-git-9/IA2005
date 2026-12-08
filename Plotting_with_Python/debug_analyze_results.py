# -*- coding: utf-8 -*-
"""
Read eventMagnitudes.txt from  <BASE_DIR>/data_i/i/eventMagnitudes.txt
for i = START_INDEX ... END_INDEX, reshape the values into a 2D grid and
show them as a colormap plot.

All settings are in the SETTINGS block below. Just edit them and run
the script (F5 in Spyder).
"""

import os
import numpy as np
import matplotlib.pyplot as plt


# --- Some preliminary function definitions -----------------------------------
def D_c_hat(D_c, mu, R, tau_y, tau_r):
    "Compute D_c_hat"
    D_c_hat = (D_c * mu) / (R * (tau_y - tau_r))
    return D_c_hat


def T_e_hat(tau_0, tau_y, tau_r):
    "Compute T_e_hat"
    T_e_hat = (tau_0 - tau_r) / (tau_y - tau_r)
    return T_e_hat

# =============================================================================
# SETTINGS  (edit everything here)
# =============================================================================

# --- Data location -----------------------------------------------------------
BASE_DIR    = r"/media/viktor/Volume/data/bugtest_1127/attempt_2/datafiles"   # folder containing data_1, data_2, ...
START_INDEX = 1                            # first folder number
END_INDEX   = 100                           # last folder number (inclusive)
FOLDER_PREFIX = "data_"                    # -> data_1, data_2, ...
FILE_NAME   = "eventMagnitudes.txt"

# --- Reshaping ---------------------------------------------------------------
# The data list has (END_INDEX - START_INDEX + 1) entries. They are reshaped
# into (N_ROWS, N_COLS). N_ROWS * N_COLS must equal the number of entries.
N_ROWS = 10          # -> number of points along the y-axis
N_COLS = 10          # -> number of points along the x-axis

# 'C' : fill row by row    (data_1, data_2, ... fill the first row first)
# 'F' : fill column by column (data_1, data_2, ... fill the first column first)
RESHAPE_ORDER = "F"

TRANSPOSE   = False   # transpose the grid after reshaping (swaps x and y)
FLIP_X      = False   # reverse the x direction of the data
FLIP_Y      = False   # reverse the y direction of the data

# --- Parameters --------------------------------------------------------------
mu = 30e3 # [MPa]
eta = 1/1.37
Rini  = 3.35*4 # [m]
tau_y = 5 # [MPa]
tau_r = 0 # [MPa]

# --- Axes --------------------------------------------------------------------
# Must have N_COLS values for x and N_ROWS values for y
# (if TRANSPOSE is True, they must match the transposed shape instead).
# X_VALUES = [0.223333, 0.446667, 0.67, 0.89333, 1.11667, 1.34, 1.5633, 1.78667, 2.01, 2.23333]   # e.g. np.array([0, 1, 2, 3])
# Y_VALUES = [0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5]

Dc_VALUES   = np.array([0.223333, 0.446667, 0.67, 0.89333, 1.11667, 1.34, 1.5633, 1.78667, 2.01, 2.23333])   # e.g. np.array([0, 1, 2, 3])
TAU0_VALUES = [0.5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5]

X_VALUES = D_c_hat(np.array(Dc_VALUES)*1e-3, mu, Rini, tau_y, tau_r)
Y_VALUES = T_e_hat(np.array(TAU0_VALUES), tau_y, tau_r)

X_LABEL = "D_c_hat [mm]"
Y_LABEL = "tau_0_hat [MPa]"
CBAR_LABEL = "Event magnitude"
TITLE = "Event magnitudes"

# --- Appearance --------------------------------------------------------------
CMAP       = "viridis"      # e.g. 'viridis', 'plasma', 'inferno', 'coolwarm', 'jet'
VMIN       = None           # colour scale minimum (None = automatic)
VMAX       = None           # colour scale maximum (None = automatic)
LOG_COLOR  = False          # logarithmic colour scale
SHADING    = "nearest"      # 'nearest' (one cell centred on each value) or 'gouraud' (smooth)
FIG_SIZE   = (7, 5)         # inches
FONT_SIZE  = 12
SHOW_VALUES_IN_CELLS = True   # write the numbers into the cells
VALUE_FORMAT = "{:.2g}"        # number format if the above is True

# --- Function overlay: y = f(x) ----------------------------------------------
OVERLAY_FUNCTION = True
N_INTERP   = 500            # number of points of the finely interpolated x-axis
 
def R_prop(Dc_hat, eta):
    return np.sqrt(Dc_hat/(2*eta))
 
FUNC_COLOR     = "red"
FUNC_LINESTYLE = "-"        # '-', '--', ':', '-.'
FUNC_LINEWIDTH = 2.0
FUNC_LABEL     = "y = f(x)"
SHOW_LEGEND    = True
KEEP_AXIS_LIMITS = True     # True: keep the colormap's extent, so the curve is cut off
                            # where it leaves the plot; False: zoom out to show all of it
 

# --- Output ------------------------------------------------------------------
SAVE_FIGURE = True
OUTPUT_FILE = "event_magnitudes_dimension_axes.png"
DPI         = 300

# =============================================================================
# END OF SETTINGS
# =============================================================================


def read_single_value(path):
    """Read a single number from a text file. Returns NaN if not possible."""
    try:
        with open(path, "r") as f:
            text = f.read().strip()
        return float(text.split()[0].replace(",", "."))
    except (OSError, ValueError, IndexError) as err:
        print(f"WARNING: could not read {path}: {err}")
        return np.nan


# --- Read data ---------------------------------------------------------------
indices = range(START_INDEX, END_INDEX + 1)
values = []
for i in indices:
    path = os.path.join(BASE_DIR, f"{FOLDER_PREFIX}{i}", str(i), FILE_NAME)
    values.append(read_single_value(path))

values = np.array(values, dtype=float)
print(f"Read {values.size} values ({np.isnan(values).sum()} missing).")

if values.size != N_ROWS * N_COLS:
    raise ValueError(
        f"Number of values ({values.size}) does not match "
        f"N_ROWS * N_COLS = {N_ROWS * N_COLS}."
    )

# --- Reshape -----------------------------------------------------------------
grid = values.reshape((N_ROWS, N_COLS), order=RESHAPE_ORDER)
if TRANSPOSE:
    grid = grid.T
if FLIP_X:
    grid = grid[:, ::-1]
if FLIP_Y:
    grid = grid[::-1, :]

x = np.asarray(X_VALUES)
y = np.asarray(Y_VALUES)
if grid.shape != (len(y), len(x)):
    raise ValueError(
        f"Grid shape {grid.shape} does not match axes "
        f"(len(Y_VALUES), len(X_VALUES)) = ({len(y)}, {len(x)})."
    )

# --- Plot --------------------------------------------------------------------
plt.rcParams.update({"font.size": FONT_SIZE})
fig, ax = plt.subplots(figsize=FIG_SIZE)

norm = None
if LOG_COLOR:
    from matplotlib.colors import LogNorm
    norm = LogNorm(vmin=VMIN, vmax=VMAX)
    mesh = ax.pcolormesh(x, y, grid, cmap=CMAP, norm=norm, shading=SHADING)
else:
    mesh = ax.pcolormesh(x, y, grid, cmap=CMAP, vmin=VMIN, vmax=VMAX,
                         shading=SHADING)

cbar = fig.colorbar(mesh, ax=ax)
cbar.set_label(CBAR_LABEL)
ax.set_xlabel(X_LABEL)
ax.set_ylabel(Y_LABEL)
ax.set_title(TITLE)

if SHOW_VALUES_IN_CELLS:
    for iy, yy in enumerate(y):
        for ix, xx in enumerate(x):
            if not np.isnan(grid[iy, ix]):
                ax.text(xx, yy, VALUE_FORMAT.format(grid[iy, ix]),
                        ha="center", va="center", color="w", fontsize=FONT_SIZE - 3)
                
# --- Overlay function --------------------------------------------------------
if OVERLAY_FUNCTION:
    xlim, ylim = ax.get_xlim(), ax.get_ylim()      # remember the colormap extent
 
    # finely spaced x-values spanning the range of X_VALUES
    x_fine = np.linspace(x.min(), x.max(), N_INTERP)
    y_fine = R_prop(x_fine, eta)
 
    ax.plot(x_fine, y_fine, color=FUNC_COLOR, linestyle=FUNC_LINESTYLE,
            linewidth=FUNC_LINEWIDTH, label=FUNC_LABEL)
 
    if KEEP_AXIS_LIMITS:
        ax.set_xlim(xlim)
        ax.set_ylim(ylim)
    if SHOW_LEGEND:
        ax.legend(loc="best")
 
fig.tight_layout()

fig.tight_layout()

if SAVE_FIGURE:
    fig.savefig(OUTPUT_FILE, dpi=DPI)
    print(f"Figure saved to {OUTPUT_FILE}")

plt.show()