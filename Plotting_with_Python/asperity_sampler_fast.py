import numpy as np
from numba import njit
import matplotlib.pyplot as plt
from plotting.plotContour import plotSingleContour # import plotting functions



@njit
def _paint(grid, x, y, r, v):
    """Paint circles in the given order; later circles overwrite earlier ones."""
    n0, n1 = grid.shape
    for k in range(r.shape[0]):
        rk, xk, yk = r[k], x[k], y[k]
        r2 = rk * rk
        i0 = max(0, int(np.ceil(xk - rk)))
        i1 = min(n0 - 1, int(np.floor(xk + rk)))
        j0 = max(0, int(np.ceil(yk - rk)))
        j1 = min(n1 - 1, int(np.floor(yk + rk)))
        for i in range(i0, i1 + 1):
            dx2 = (i - xk) ** 2
            for j in range(j0, j1 + 1):
                if dx2 + (j - yk) ** 2 < r2:
                    grid[i, j] = v[k]
                    
@njit
def _paint_periodic(grid, x, y, r, v):
    """Paint circles with periodic boundaries; later circles overwrite earlier ones."""
    n0, n1 = grid.shape
    for k in range(r.shape[0]):
        rk, xk, yk = r[k], x[k], y[k]
        r2 = rk * rk
        i0 = int(np.ceil(xk - rk))
        i1 = int(np.floor(xk + rk))
        j0 = int(np.ceil(yk - rk))
        j1 = int(np.floor(yk + rk))
        for i in range(i0, i1 + 1):
            dx2 = (i - xk) ** 2          # distance uses the unwrapped index
            ii = i % n0                  # wrap only for indexing
            for j in range(j0, j1 + 1):
                if dx2 + (j - yk) ** 2 < r2:
                    grid[ii, j % n1] = v[k]


def make_map(n, radii, values, background=1000.0, rng=None, dtype=np.float32):
    """Random circular patches on an n x n grid; the smaller patch wins in overlaps.

    radii, values : arrays of equal length (radii in grid-cell units).
    Returns (grid, rho) where rho = sum(r^2) / n^2 (Kachanov crack density).
    """
    rng = np.random.default_rng(rng)
    radii = np.asarray(radii, dtype=np.float64)
    values = np.asarray(values, dtype=dtype)

    order = np.argsort(radii)[::-1]              # large -> small, so small paints last
    r, v = radii[order], values[order]
    x = rng.uniform(0, n, size=r.size)           # centres uniform in the grid
    y = rng.uniform(0, n, size=r.size)

    grid = np.full((n, n), background, dtype=dtype)
    _paint_periodic(grid, x, y, r, v)
    return grid, np.sum(r**2) / n**2, x, y

def radii_for_density(n, rho_target, sampler, rng=None, exact=False):
    """Draw radii (random order) until sum(r^2)/n^2 reaches rho_target.

    sampler(rng, size) -> array of radii.
    exact=True shrinks the last radius so rho hits the target exactly.
    """
    rng = np.random.default_rng(rng)
    target = rho_target * n**2
    chunks, total, size = [], 0.0, 1024
    while total < target:
        r = np.asarray(sampler(rng, size), dtype=np.float64)
        chunks.append(r)
        total += np.sum(r**2)
        size = int(min(max(size, 1.2 * target / max(np.mean(r**2), 1e-12)), 10_000_000))
    r = np.concatenate(chunks)
    c = np.cumsum(r**2)
    k = np.searchsorted(c, target)               # first index where c >= target
    r = r[: k + 1]
    if exact:
        r[-1] = np.sqrt(target - (c[k - 1] if k > 0 else 0.0))
    return r

def cut_frame(grid, x, y, width, periodic=True, fill=0):
    """Cut a square window of side `width` cells around the point (x, y).

    grid     : 2D array (n0, n1)
    x, y     : patch centre in grid coordinates (as used in the painting)
    width    : side length of the window in cells (int)
    periodic : wrap around the grid edges; otherwise pad with `fill`
    fill     : padding value for the non-periodic case (must fit the grid dtype)

    Returns an array of shape (width, width).
    """
    n0, n1 = grid.shape
    ic = int(np.floor(x + 0.5))          # nearest cell to the centre
    jc = int(np.floor(y + 0.5))
    h = width // 2
    ii = np.arange(ic - h, ic - h + width)   # unwrapped indices of the window
    jj = np.arange(jc - h, jc - h + width)

    if periodic:
        return grid[np.ix_(ii % n0, jj % n1)]

    out = np.full((width, width), fill, dtype=grid.dtype)
    vi = (ii >= 0) & (ii < n0)               # rows/columns that lie inside the grid
    vj = (jj >= 0) & (jj < n1)
    out[np.ix_(vi, vj)] = grid[np.ix_(ii[vi], jj[vj])]
    return out

def radial_average(arr, center, nmax):
    """
    Radial average of a 2D array around `center` = (x_i, y_i).

    x is the column index and y the row index (arr[y, x]).
    Returns an array of length nmax + 1, where entry k is the mean of all
    pixels with distance r satisfying k - 0.5 <= r < k + 0.5.
    Bins containing no pixels (e.g. center near an edge) are NaN.
    """
    arr = np.asarray(arr, dtype=float)
    xi, yi = center

    y, x = np.indices(arr.shape)
    r = np.hypot(x - xi, y - yi)
    bins = np.rint(r).astype(int)          # nearest integer radius

    mask = bins <= nmax
    sums = np.bincount(bins[mask], weights=arr[mask], minlength=nmax + 1)
    counts = np.bincount(bins[mask], minlength=nmax + 1)

    out = np.full(nmax + 1, np.nan)
    np.divide(sums, counts, out=out, where=counts > 0)
    return out

def findBreakableArea(dataMap, backgroundValue):
    totalArea      = dataMap.size
    backgroundArea = np.sum(np.count_nonzero(dataMap == backgroundValue))
    breakableArea  = totalArea - backgroundArea
    areaRatio = breakableArea/totalArea
    
    return areaRatio

def GR_cdf_inverse(r, r_c, b):
    return r_c * (1-r)**(-1/(2*b)) # inverse cdf of GR law epressed in r. Use this for sampling

# --- example ---
if __name__ == "__main__":
    backgroundValue = 1000.0
    n = 4096
    rng = np.random.default_rng(42)
    # e.g. power-law radii between 2 and 200 cells (Pareto-like, inverse-CDF sampling)
    def sampler(rng, size, rmin=20.0 /4, rmax=400.0 /4, b = 1.5):
        u = rng.uniform(size=size)
        return GR_cdf_inverse(u, rmin, b)

    radii = radii_for_density(n, rho_target=0.1, sampler=sampler, rng=rng, exact=True)
    values = 2/45 * radii
    grid, rho, x0, y0 = make_map(n, radii, values, rng=rng, background = backgroundValue)
    trigger_mask = radii < 25 /4
    trigger_rads = radii[trigger_mask]
    trigger_x = x0[trigger_mask]
    trigger_y = y0[trigger_mask]
    trigger_rinis = 0.76 * trigger_rads
    trigger_ratio = len(trigger_rads) / len(radii)
    phi = findBreakableArea(grid, backgroundValue)
    
    window_width  = 256
    trigger_frame = cut_frame(grid, trigger_x[0], trigger_y[0], window_width, periodic=True)
    
    # Dc_averages = []
    # for x_i, y_i in zip(trigger_x, trigger_y):
    #     frame_i = cut_frame(grid, x_i, y_i, window_width, periodic = True)
    #     Dc_averages.append(radial_average(frame_i, [0.0, 0.0], int(window_width/2)))
    
    savePath = "/home/viktor/Dokumente/Doktor/ENS_BRGM/Code/IA2005/Plotting_with_Python/savedDcMaps/bigMaps/"
    np.asfortranarray(grid).astype('float64').tofile(savePath + "hetero.bin") # save Dc map as field
    x0.tofile(savePath + "X0.bin")
    y0.tofile(savePath + "Y0.bin")
    radii.tofile(savePath + "Rads.bin")
    trigger_x.tofile(savePath + "X0_trig.bin")
    trigger_y.tofile(savePath + "Y0_trig.bin")
    trigger_rads.tofile(savePath + "Rads_trig.bin")
    trigger_rinis.tofile(savePath + "Rinis_trig.bin")
    
    print(len(radii), "patches, rho =", rho, " phi =", phi)
    
    fig10  = plotSingleContour(grid*4, clims=[1, 22], cbarLabel="Dc [mm]", title=f"Asperity count = {len(radii)}, Crack density = {round(rho,3)}, Cover ratio = {round(phi,3)}", globalTitle="Dc Map")
    fig10.savefig(savePath + "DCmap.png")
    
    fig11  = plotSingleContour(trigger_frame*4, clims=[1, 22], cbarLabel="Dc [mm]", title=f"Asperity count = {len(radii)}, Crack density = {round(rho,3)}, Cover ratio = {round(phi,3)}", globalTitle="Dc Map")
