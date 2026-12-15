"""
Finite-size estimators of the effective p_c on the real data (Hansen GFC).

For every tile, year, L and non-overlapping L x L window computes
    p = forest / land,   S_max,   spans (vertical crossing: 1 or 0)
and saves the windows inside p_range to a .csv, plus a histogram of p of every
accepted window. The tile is read by horizontal stripes to save memory.
"""
import os
import time

import numpy as np
import pandas as pd
import tifffile as tf
import cc3d


# -- DATA SETTINGS
tiles = ["10N80W", "0N80W", "0N70W"]
Ls = [64, 128, 256, 512, 1024]
years = [0, 5, 10, 15, 18, 20, 22, 25]      # 0 = forest of the year 2000
treshold = 30
max_bad = 0.05          # Max fraction of pixels with datamask != 1
p_range = (0.3, 0.9)    # Only label and save the windows inside this range

stripe_height = 1024    # Must be a multiple of every L
p_edges = np.linspace(0, 1, 101)            # Bins of 0.01 for the histogram of p

export_name = "miguel/results/smax_data.csv"
hist_export_name = "miguel/results/p_hist.csv"


def read_stripe(path, row, width):
    """ Reads rows [row, row + stripe_height) and columns [0, width) of a .tif as uint8 """
    with tf.TiffFile(path) as tif:
        page = tif.pages[0]
        out = np.empty((stripe_height, page.shape[1]), np.uint8)
        for k in range(stripe_height):
            tif.filehandle.seek(page.dataoffsets[row + k])
            out[k] = page.decode(tif.filehandle.read(page.databytecounts[row + k]), row + k)[0].reshape(-1)
    return out[:, :width]


columns = ["tile", "year", "L", "row", "col", "p", "land_frac", "smax", "spans"]

os.makedirs(os.path.dirname(export_name), exist_ok=True)
pd.DataFrame(columns=columns).to_csv(export_name, index=False)     # Header only, rows are appended per stripe

hist_rows = list()
t_start = time.perf_counter()

for tile in tiles:
    print(f"-- Tile {tile}")
    t_tile = time.perf_counter()

    with tf.TiffFile(f"data/{tile}/2000.tif") as tif:
        size = min(tif.pages[0].shape)
    n_stripes = size // stripe_height
    width = n_stripes * stripe_height       # Same square region for every L

    p_counts = {(year, L): np.zeros(len(p_edges) - 1, dtype=np.int64) for year in years for L in Ls}

    for s in range(n_stripes):
        r0 = s * stripe_height

        # Read the 3 layers once per stripe
        land = read_stripe(f"data/{tile}/mask.tif", r0, width) == 1
        tree = (read_stripe(f"data/{tile}/2000.tif", r0, width) > treshold) & land
        loss = read_stripe(f"data/{tile}/loss.tif", r0, width)

        rows = list()
        for year in years:
            forest = tree & ~((loss >= 1) & (loss <= year))

            for L in Ls:
                nr, nc = stripe_height // L, width // L
                n_land = land.reshape(nr, L, nc, L).sum(axis=(1, 3))
                n_forest = forest.reshape(nr, L, nc, L).sum(axis=(1, 3))

                land_frac = n_land / L**2
                accepted = 1 - land_frac <= max_bad
                p = np.where(accepted, n_forest / np.maximum(n_land, 1), np.nan)

                p_counts[(year, L)] += np.histogram(p[accepted], bins=p_edges)[0]

                # Only the windows inside p_range are labeled and saved
                for i, j in np.argwhere(accepted & (p >= p_range[0]) & (p <= p_range[1])):
                    labels = cc3d.connected_components(forest[i*L:(i+1)*L, j*L:(j+1)*L], connectivity=4)
                    smax = np.bincount(labels.ravel(), minlength=2)[1:].max()     # Skip label 0
                    top = labels[0][labels[0] > 0]
                    spans = int(np.isin(top, labels[-1]).any())                 # Same cluster on first and last row

                    rows.append((tile, year, L, r0 + i*L, j*L, p[i, j], land_frac[i, j], smax, spans))

        pd.DataFrame(rows, columns=columns).to_csv(export_name, mode="a", header=False, index=False)
        print(f"   stripe {s + 1}/{n_stripes}   (rows {r0}-{r0 + stripe_height})")

    for (year, L), counts in p_counts.items():
        for b in range(len(counts)):
            hist_rows.append((tile, year, L, round(p_edges[b], 2), counts[b]))

    print(f"\\__ Time for {tile}: {time.perf_counter() - t_tile:.1f} s\n")


pd.DataFrame(hist_rows, columns=["tile", "year", "L", "p_bin", "count"]).to_csv(hist_export_name, index=False)

print(f"Total time: {(time.perf_counter() - t_start) / 60:.1f} min")
print(f"Data saved to {export_name}")
print(f"Histogram saved to {hist_export_name}")
