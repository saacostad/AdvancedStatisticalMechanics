"""
Final figure: deforestation in the Colombian arc (tile 10N80W).

Finds the window of ~1 x 1 degree with the largest forest loss 2001-2025 inside a search box
and draws 3 panels: (a) forest in 2000, (b) forest in 2025, (c) loss colored by year.
The position of the window is saved for final_p_years.py.
"""
import os

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from numpy.lib.stride_tricks import sliding_window_view
import pandas as pd
import tifffile as tf

from miguel.styles import paper_style


# -- SETTINGS
tile = "10N80W"                 # Folder data/{tile}/
lon0, lat0 = -80, 10            # Top-left corner (lon, lat) of the tile
treshold = 30                   # Forest = canopy cover > treshold (%)
pixel = 0.00025                 # Degrees per pixel

search_lon = (-76, -71)         # Search box of the window
search_lat = (0, 4)             # (degrees)
window = 4000                   # 1 degree in pixels
cell = 250                      # Search step in pixels (window must be a multiple)
stride = 5                      # Keep 1 of every `stride` pixels in the figure, so the file is light

export_dir = "miguel/results/final"
export_name = f"{export_dir}/final_map_th{treshold}"            # .svg and .pdf
window_name = f"{export_dir}/map_window_th{treshold}.csv"       # Read by final_p_years.py


def read_rows(path, row, height, col, width):
    """ Reads rows [row, row + height) and columns [col, col + width) of a .tif as uint8 """
    with tf.TiffFile(path) as tif:
        page = tif.pages[0]
        out = np.empty((height, width), np.uint8)
        for k in range(height):
            tif.filehandle.seek(page.dataoffsets[row + k])
            out[k] = page.decode(tif.filehandle.read(page.databytecounts[row + k]), row + k)[0].reshape(-1)[col:col + width]
    return out


paper_style()
os.makedirs(export_dir, exist_ok=True)


# -- SEARCH: forest pixels lost 2001-2025 per cell, then the window with the largest sum
r_start, r_end = int(round((lat0 - search_lat[1]) / pixel)), int(round((lat0 - search_lat[0]) / pixel))
c_start, c_end = int(round((search_lon[0] - lon0) / pixel)), int(round((search_lon[1] - lon0) / pixel))
nr, nc = (r_end - r_start) // cell, (c_end - c_start) // cell

print(f"-- Searching the window with the largest loss in {tile}")
lost = np.zeros((nr, nc))
for i in range(nr):
    r = r_start + i * cell
    tree = read_rows(f"data/{tile}/2000.tif", r, cell, c_start, nc * cell) > treshold
    loss = read_rows(f"data/{tile}/loss.tif", r, cell, c_start, nc * cell)
    lost[i] = (tree & (loss >= 1)).reshape(cell, nc, cell).sum(axis=(0, 2))

k = window // cell
lost_window = sliding_window_view(lost, (k, k)).sum(axis=(2, 3))
i, j = np.unravel_index(np.argmax(lost_window), lost_window.shape)
row, col = r_start + i * cell, c_start + j * cell

lon_min, lat_max = lon0 + col * pixel, lat0 - row * pixel
lon_max, lat_min = lon_min + window * pixel, lat_max - window * pixel


# -- READ THE WINDOW
land = read_rows(f"data/{tile}/mask.tif", row, window, col, window) == 1
tree = (read_rows(f"data/{tile}/2000.tif", row, window, col, window) > treshold) & land
loss = read_rows(f"data/{tile}/loss.tif", row, window, col, window)

lost_frac = (tree & (loss >= 1)).sum() / tree.sum()
print(f"\\__ Window: lon {lon_min:.2f} to {lon_max:.2f}, lat {lat_min:.2f} to {lat_max:.2f}")
print(f"\\__ Forest lost 2001-2025: {lost_frac * 100:.1f} % of the forest of 2000")

pd.DataFrame([(tile, row, col, window, lon_min, lon_max, lat_min, lat_max, lost_frac)],
             columns=["tile", "row", "col", "size", "lon_min", "lon_max", "lat_min", "lat_max", "lost_frac"]).to_csv(window_name, index=False)


# -- FIGURE: (a) forest 2000, (b) forest 2025, (c) loss by year
land_s, tree_s, loss_s = land[::stride, ::stride], tree[::stride, ::stride], loss[::stride, ::stride]

def forest_map(year):
    """ 1 = forest, 0 = land without forest, NaN = water or no data """
    forest = tree_s & ~((loss_s >= 1) & (loss_s <= year))
    return np.where(land_s, forest.astype(float), np.nan)

cmap_forest = ListedColormap(["#e6d8b8", "darkgreen"])         # No forest, forest
cmap_forest.set_bad("white")                                     # Water in white
cmap_land = ListedColormap(["#e0e0e0"])                          # Land without loss, background of (c)
cmap_land.set_bad("white")
cmap_loss = plt.get_cmap("plasma").copy()
cmap_loss.set_bad(alpha=0)                                       # Transparent where there is no loss

extent = [lon_min, lon_max, lat_min, lat_max]
fig, axes = plt.subplots(1, 3, figsize=(21, 7.5), sharey=True)

for ax, year, title in zip(axes[:2], [0, 25], ["(a) Bosque en 2000", "(b) Bosque en 2025"]):
    ax.imshow(forest_map(year), extent=extent, origin="upper", cmap=cmap_forest, vmin=0, vmax=1, interpolation="nearest")
    ax.set_title(title)

loss_year = np.where(tree_s & (loss_s >= 1), 2000 + loss_s.astype(float), np.nan)
axes[2].imshow(np.where(land_s, 0.0, np.nan), extent=extent, origin="upper", cmap=cmap_land, interpolation="nearest")
im = axes[2].imshow(loss_year, extent=extent, origin="upper", cmap=cmap_loss, vmin=2001, vmax=2025, interpolation="nearest")
axes[2].set_title("(c) Pérdida por año")
fig.colorbar(im, ax=axes.tolist(), label="Año de pérdida", shrink=0.8, pad=0.02)     # Same size for the 3 panels

for ax in axes:
    ax.grid(False)
    ax.set_xticks(np.arange(np.ceil(lon_min * 4) / 4, lon_max, 0.25))
    ax.set_yticks(np.arange(np.ceil(lat_min * 4) / 4, lat_max, 0.25))
    ax.set_xlabel("Longitud [$^\\circ$]")
axes[0].set_ylabel("Latitud [$^\\circ$]")

fig.legend(handles=[Patch(color="darkgreen", label="Bosque (dosel > 30 %)"), Patch(color="#e6d8b8", label="Sin bosque"),
                    Patch(color="#e0e0e0", label="Sin pérdida (c)"), Patch(facecolor="white", edgecolor="black", label="Agua")],
           loc="upper center", bbox_to_anchor=(0.45, 0.06), ncol=4)

fig.savefig(f"{export_name}.svg")
fig.savefig(f"{export_name}.pdf")
print(f"Saved {export_name}.svg and .pdf")
