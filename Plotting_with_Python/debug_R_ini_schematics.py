import numpy as np
import matplotlib.pyplot as plt

# %% ---------------- USER INPUT ----------------
n = 32                                          # grid size (n x n)
asperityRadii = np.array([5.625])       # radii in grid cells
asperityDcs = np.array([1.0])     # value of each asperity (> 0)
innerFractions = np.array([0.67])  # inner zone radius as fraction of asperity radius
seed = None                                      # set an integer for reproducible locations

# %% ---------------- FUNCTIONS ----------------
def createAsperity(DcMap, asperityDc, asperityRadius, asperityLocation):
    """Create an asperity on a grid with specified location, radius, and value."""
    for i in range(int(asperityLocation[0]-asperityRadius)-1, int(asperityLocation[0]+asperityRadius)+1, 1):
        for j in range(int(asperityLocation[1]-asperityRadius)-1, int(asperityLocation[1]+asperityRadius)+1, 1):
            rad = np.sqrt((i-asperityLocation[0])**2 + (j-asperityLocation[1])**2)
            if rad <= asperityRadius:
                if DcMap[i, j] < asperityDc:   # changed from '>' (see note above)
                    DcMap[i, j] = asperityDc
    return DcMap


def zeroInnerZone(DcMap, asperityLocation, innerRadius):
    """Loop over all grid elements and set those within innerRadius of the center to 0."""
    xhypo, yhypo = asperityLocation
    for i in range(DcMap.shape[0]):
        for j in range(DcMap.shape[1]):
            rad = np.sqrt((i - xhypo)**2 + (j - yhypo)**2)
            if rad < innerRadius:
                DcMap[i, j] = 0
    return DcMap

# %% ---------------- BUILD THE MAP ----------------
rng = np.random.default_rng(seed)
nAsp = len(asperityRadii)
assert len(asperityDcs) == nAsp and len(innerFractions) == nAsp, \
    "Radii, values and fractions must have the same length."

DcMap = np.zeros((n, n))

# Locations drawn uniformly, restricted so every asperity fits fully inside the grid
# (otherwise the loops would index outside the array).
locations = np.zeros((nAsp, 2))
for k in range(nAsp):
    margin = asperityRadii[k] + 2
    locations[k, 0] = rng.uniform(margin, n - 1 - margin)   # row index (i)
    locations[k, 1] = rng.uniform(margin, n - 1 - margin)   # column index (j)

# Step 1: place all asperities
for k in range(nAsp):
    DcMap = createAsperity(DcMap, asperityDcs[k], asperityRadii[k], locations[k])

# Step 2: zero the inner zones
for k in range(nAsp):
    DcMap = zeroInnerZone(DcMap, locations[k], innerFractions[k] * asperityRadii[k])

# %% ---------------- PLOT ----------------
fig, ax = plt.subplots(figsize=(8, 7))
im = ax.imshow(DcMap, cmap='viridis', origin='lower')
plt.colorbar(im, ax=ax, label='Dc value')

for k in range(nAsp):
    # imshow: x-axis = column index (j), y-axis = row index (i)
    cx, cy = locations[k, 1], locations[k, 0]
    ax.scatter(cx, cy, c='red', marker='x', s=60, zorder=3,
               label='Asperity center' if k == 0 else None)
    ax.add_patch(plt.Circle((cx, cy), asperityRadii[k], fill=False, color='white',
                            lw=1.8, label='Outer radius' if k == 0 else None))
    ax.add_patch(plt.Circle((cx, cy), innerFractions[k] * asperityRadii[k], fill=False,
                            color='orange', lw=1.8, ls='--',
                            label='Inner radius' if k == 0 else None))

ax.set_xlim(0, n - 1)
ax.set_ylim(0, n - 1)
ax.set_xlabel('j (column index)')
ax.set_ylabel('i (row index)')
ax.set_title('Asperity map')
ax.legend(loc='upper right')
plt.show()