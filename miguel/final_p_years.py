"""
Final figure: forest fraction p = forest / land vs year, for every tile and for the
window of final_map.py.

p is counted directly on the .tif (not from smax_data_th30.csv, which only keeps the
windows with p inside p_range and would bias the mean). Same criterion as smax_data.py:
forest = treecover > treshold and not lost until that year, only on land (datamask == 1).
"""
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import tifffile as tf

from miguel.styles import paper_style


# -- SETTINGS
tiles = {"0N70W": "0N70W (Brasil)", "0N80W": "0N80W (Ecuador, Perú)", "10N80W": "10N80W (Colombia)"}   # Tile: label
treshold = 30               # Forest = canopy cover > treshold (%)
region_size = 39936         # Same square region of every tile as smax_data.py
stripe_height = 1024        # Rows read at a time
p_c = 0.5927                # Reference line

export_dir = "miguel/results/final"
window_name = f"{export_dir}/map_window_th{treshold}.csv"       # Written by final_map.py
export_name = f"{export_dir}/final_p_years_th{treshold}"         # .svg, .pdf and .csv


def read_rows(path, row, height, col, width):
    """ Reads rows [row, row + height) and columns [col, col + width) of a .tif as uint8 """
    with tf.TiffFile(path) as tif:
        page = tif.pages[0]
        out = np.empty((height, width), np.uint8)
        for k in range(height):
            tif.filehandle.seek(page.dataoffsets[row + k])
            out[k] = page.decode(tif.filehandle.read(page.databytecounts[row + k]), row + k)[0].reshape(-1)[col:col + width]
    return out


def forest_vs_year(tile, row0, col0, size):
    """ p for the years 0..25 inside the square [row0, row0 + size) x [col0, col0 + size) of a tile """
    n_land, n_tree = 0, 0
    lost = np.zeros(26)         # Forest pixels lost in each year (index = lossyear)

    for r in range(row0, row0 + size, stripe_height):
        h = min(stripe_height, row0 + size - r)
        land = read_rows(f"data/{tile}/mask.tif", r, h, col0, size) == 1
        tree = (read_rows(f"data/{tile}/2000.tif", r, h, col0, size) > treshold) & land
        loss = read_rows(f"data/{tile}/loss.tif", r, h, col0, size)

        n_land += land.sum()
        n_tree += tree.sum()
        lost += np.bincount(loss[tree], minlength=26)[:26]

    lost[0] = 0                 # lossyear = 0 means no loss
    return (n_tree - np.cumsum(lost)) / n_land


paper_style()

years = np.arange(26)
curves = dict()

for tile, label in tiles.items():
    print(f"-- {tile}")
    curves[label] = forest_vs_year(tile, 0, 0, region_size)

w = pd.read_csv(window_name).iloc[0]
w_label = "Ventana 1$^\\circ$ del arco (10N80W)"
print(f"-- {w_label}")
curves[w_label] = forest_vs_year(w["tile"], int(w["row"]), int(w["col"]), int(w["size"]))


# -- FIGURE
markers = ["o", "s", "^", "D"]
fig, ax = plt.subplots(figsize=(9, 6))
for i, (label, p) in enumerate(curves.items()):
    ax.plot(2000 + years, p, marker=markers[i], markersize=5, label=label)
    print(f"   {label:40s} p(2000) = {p[0]:.3f}   p(2025) = {p[-1]:.3f}")

ax.axhline(p_c, color="gray", linestyle=":", label=f"$p_c = {p_c}$")
ax.set_xlabel("Año")
ax.set_ylabel("Fracción de bosque $p$")
ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5))     # Outside, so it does not cover the curves

fig.savefig(f"{export_name}.svg")
fig.savefig(f"{export_name}.pdf")
pd.DataFrame({"year": 2000 + years, **curves}).to_csv(f"{export_name}.csv", index=False)
print(f"Saved {export_name}.svg, .pdf and .csv")
