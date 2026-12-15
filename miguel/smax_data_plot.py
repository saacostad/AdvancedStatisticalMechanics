"""
Reads miguel/results/smax_data_th{treshold}.csv and p_hist_th{treshold}.csv (from smax_data.py)
and makes the plots:
    1. Map of p of every tile (L = 256) with the box of its amazonian region
    2. Histogram of p for every tile
    3. R = <S_max>^2 / <S_max^2> vs p, one curve per L      (only if do_crossing)
    4. Pi = <spans> vs p, one curve per L                    (only if do_crossing)
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Rectangle, Patch
import pandas as pd
import tifffile as tf

from miguel.styles import paper_style


# -- SETTINGS
treshold = 30           # Canopy cover treshold, also in the name of every result file
data_path = f"miguel/results/smax_data_th{treshold}.csv"     # Output of smax_data.py
hist_path = f"miguel/results/p_hist_th{treshold}.csv"         # Output of smax_data.py
export_dir = "miguel/results"                                 # Where the .csv and .svg are saved

p_c = 0.5927            # Reference: random site percolation
max_bad = 0.05          # Same as smax_data.py: max fraction of pixels with datamask != 1
p_range = (0.3, 0.9)    # Same as smax_data.py
pixel = 0.00025         # Degrees per pixel

# Boxes of the amazonian region per tile: (lon_min, lon_max, lat_min, lat_max)
boxes = {
    "10N80W": (-75, -71, 0, 3),         # Colombian deforestation arc, without piedmont nor Llanos
    "0N80W":  (-75.5, -70, -10, 0),     # Amazon east of the Andes (Putumayo, amazonian Ecuador and Peru)
    "0N70W":  (-70, -60, -10, 0),       # Whole tile, Brazilian rainforest
}
origins = {"10N80W": (-80, 10), "0N80W": (-80, 0), "0N70W": (-70, 0), "10N70W": (-70, 10)}   # Top-left corner (lon, lat)

# Map (figure 1)
map_tiles = ["10N80W", "0N80W", "0N70W", "10N70W"]     # 10N70W only as context (no box)
map_L = 256             # Window size of the map (pixels)
map_year = 25           # Year of the map (25 = 2025)
stripe_height = 1024    # Rows read at a time
map_lon = (-80, -60)    # Limits of the map (degrees)
map_lat = (-10, 10)
cities = {"Bogotá": (-74.07, 4.71), "Leticia": (-69.94, -4.21),
          "Iquitos": (-73.25, -3.75), "Pucallpa": (-74.55, -8.38)}     # Reference points (lon, lat)

# Histogram (figure 2)
hist_tiles = ["10N80W", "0N80W", "0N70W"]     # One panel per tile
hist_years = [0, 25]                          # One curve per year
hist_L = 256                                  # Window size of the histogram

# Crossing (figures 3 and 4)
do_crossing = True      # False: only figures 1 and 2
regions = ["0N70W"]     # Any of "0N70W", "0N80W", "10N80W", "amazon" ("amazon" joins the 3 boxes)
cross_Ls = [64, 128, 256, 512]      # One curve per L
bin_width = 0.02        # Width of the bins of p
min_windows = 30        # Bins with fewer windows are discarded
block_size = 4096       # Spatial blocks for the jackknife (multiple of every L)
crossing_filters = ["", "homog", "nowater"]         # "" = all windows, "homog" = most homogeneous, "nowater" = bad = 0
homog_quantile = 0.25   # "homog" keeps the windows with p_sub_std below this quantile

markers = ["o", "s", "^", "D", "v"]    # One marker per L


def read_stripe(path, row, width):
    """ Reads rows [row, row + stripe_height) and columns [0, width) of a .tif as uint8 """
    with tf.TiffFile(path) as tif:
        page = tif.pages[0]
        out = np.empty((stripe_height, page.shape[1]), np.uint8)
        for k in range(stripe_height):
            tif.filehandle.seek(page.dataoffsets[row + k])
            out[k] = page.decode(tif.filehandle.read(page.databytecounts[row + k]), row + k)[0].reshape(-1)
    return out[:, :width]


def p_map(tile, year):
    """ Map of p of the non-overlapping map_L x map_L windows of a tile (NaN for rejected windows) """
    with tf.TiffFile(f"data/{tile}/2000.tif") as tif:
        size = min(tif.pages[0].shape)
    n_stripes = size // stripe_height
    width = n_stripes * stripe_height
    nr, nc = stripe_height // map_L, width // map_L

    p = np.full((n_stripes * nr, nc), np.nan)
    for s in range(n_stripes):
        r0 = s * stripe_height
        land = read_stripe(f"data/{tile}/mask.tif", r0, width) == 1
        forest = (read_stripe(f"data/{tile}/2000.tif", r0, width) > treshold) & land
        loss = read_stripe(f"data/{tile}/loss.tif", r0, width)
        forest &= ~((loss >= 1) & (loss <= year))

        n_land = land.reshape(nr, map_L, nc, map_L).sum(axis=(1, 3))
        n_forest = forest.reshape(nr, map_L, nc, map_L).sum(axis=(1, 3))
        p[s * nr:(s + 1) * nr] = np.where(1 - n_land / map_L**2 <= max_bad, n_forest / np.maximum(n_land, 1), np.nan)

    return p, width


paper_style()


# -- FIGURE 1: one map with the 3 tiles in their geographic position and their boxes
cmap_out = plt.get_cmap("Greys").copy()
cmap_out.set_bad("white")           # Rejected windows (water, no data)
cmap = plt.get_cmap("RdBu").copy()
cmap.set_bad("white", alpha=0)      # Transparent: outside the box the gray layer is seen, rejected windows stay white
norm = TwoSlopeNorm(vmin=0, vcenter=p_c, vmax=1)

fig1, ax = plt.subplots(figsize=(11, 11))
for tile in map_tiles:
    print(f"-- Computing the map of p for {tile} (L = {map_L}, year {2000 + map_year})")
    p, width = p_map(tile, map_year)
    lon0, lat0 = origins[tile]
    extent = [lon0, lon0 + width * pixel, lat0 - width * pixel, lat0]

    # Context: the whole tile in gray
    ax.imshow(p, extent=extent, origin="upper", cmap=cmap_out, vmin=0, vmax=1, alpha=0.5, interpolation="nearest")

    if tile not in boxes: continue

    # Study zone: only the windows with center inside the box, in color
    lon_min, lon_max, lat_min, lat_max = boxes[tile]
    centers = (np.arange(p.shape[0]) + 0.5) * map_L * pixel
    lon_c, lat_c = np.meshgrid(lon0 + centers, lat0 - centers)
    inside = (lon_c >= lon_min) & (lon_c <= lon_max) & (lat_c >= lat_min) & (lat_c <= lat_max)

    im = ax.imshow(np.where(inside, p, np.nan), extent=extent, origin="upper", cmap=cmap, norm=norm, interpolation="nearest")
    ax.add_patch(Rectangle((lon_min, lat_min), lon_max - lon_min, lat_max - lat_min,
                           fill=False, edgecolor="black", linewidth=3))
    ax.text(lon_min + 0.2, lat_max - 0.2, tile, fontsize=12, ha="left", va="top",
            bbox=dict(facecolor="white", edgecolor="black", pad=2))

# Cities to help the orientation
for name, (lon, lat) in cities.items():
    ax.plot(lon, lat, "o", color="black", markersize=6)
    ax.text(lon + 0.25, lat + 0.25, name, fontsize=12, bbox=dict(facecolor="white", edgecolor="none", alpha=0.7, pad=1))

ax.legend(handles=[Rectangle((0, 0), 1, 1, fill=False, edgecolor="black", linewidth=3, label="Zona de estudio"),
                   Patch(facecolor="gray", alpha=0.5, label="No estudiada")],
          loc="upper left", frameon=True, facecolor="white", framealpha=0.9, fontsize=14)
ax.set_xlim(*map_lon)
ax.set_ylim(*map_lat)
ax.set_aspect("equal")
ax.grid(False)
ax.set_title(f"{2000 + map_year}")
ax.set_xlabel("Longitude [$^\\circ$]")
ax.set_ylabel("Latitude [$^\\circ$]")
fig1.colorbar(im, ax=ax, label="$p$", shrink=0.8)
fig1.savefig(f"{export_dir}/pmap_boxes_th{treshold}.svg")


# -- FIGURE 2: histogram of p
hist = pd.read_csv(hist_path)
edges = np.linspace(0, 1, 101)

fig2, axes = plt.subplots(1, len(hist_tiles), figsize=(18, 5.5), sharey=True)
for ax, tile in zip(axes, hist_tiles):
    for year in hist_years:
        h = hist[(hist["tile"] == tile) & (hist["year"] == year) & (hist["L"] == hist_L)].sort_values("p_bin")
        ax.stairs(h["count"] / h["count"].sum(), edges, label=f"{2000 + year}", linewidth=2)
    ax.axvline(p_c, color="gray", linestyle=":")
    ax.axvspan(*p_range, color="gray", alpha=0.1)
    ax.set_yscale("log")
    ax.set_title(f"{tile}, $L = {hist_L}$")
    ax.set_xlabel("$p$")
axes[0].set_ylabel("Fraction of windows")
axes[0].legend()
fig2.savefig(f"{export_dir}/p_hist_L{hist_L}_th{treshold}.svg")


# -- FIGURES 3 and 4: crossing of R and Pi
if do_crossing:
    df = pd.read_csv(data_path)
    df = df[df["L"].isin(cross_Ls)]

    # Keep only the windows completely inside the box of their tile
    inside = np.zeros(len(df), dtype=bool)
    for tile, (lon_min, lon_max, lat_min, lat_max) in boxes.items():
        lon0, lat0 = origins[tile]
        lon_left = lon0 + df["col"] * pixel
        lat_top = lat0 - df["row"] * pixel
        inside |= ((df["tile"] == tile) & (lon_left >= lon_min) & (lon_left + df["L"] * pixel <= lon_max)
                   & (lat_top <= lat_max) & (lat_top - df["L"] * pixel >= lat_min)).to_numpy()
    df = df[inside]

    n_bins = int(round((p_range[1] - p_range[0]) / bin_width))
    tile_id = {tile: k for k, tile in enumerate(boxes)}
    df = df.assign(
        bin=np.clip(((df["p"] - p_range[0]) / bin_width).astype(int), 0, n_bins - 1),
        block=df["tile"].map(tile_id) * 10**6 + (df["row"] // block_size) * 1000 + df["col"] // block_size,
        smax2=df["smax"].astype(float)**2,
    )

    for filt in crossing_filters:
        if filt == "homog":
            # The most homogeneous windows: p_sub_std below its quantile, computed per tile, per L and per bin of p
            q = df.groupby(["tile", "L", "bin"])["p_sub_std"].transform(lambda s: s.quantile(homog_quantile))
            d_filt = df[df["p_sub_std"] <= q]               # L = 64 has no p_sub_std, so it is left out
        elif filt == "nowater":
            d_filt = df[df["land_frac"] == 1]               # No pixel with datamask != 1
        else:
            d_filt = df
        suffix = f"_{filt}" if filt else ""

        for region in regions:
            d_reg = d_filt if region == "amazon" else d_filt[d_filt["tile"] == region]

            rows = list()
            for (L, b), g in d_reg.groupby(["L", "bin"]):
                if len(g) < min_windows: continue

                # Sums per spatial block, to leave one block out at a time
                blk = g.groupby("block").agg(n=("smax", "size"), s1=("smax", "sum"), s2=("smax2", "sum"), sp=("spans", "sum"))
                n, s1, s2, sp = blk["n"].sum(), blk["s1"].sum(), blk["s2"].sum(), blk["sp"].sum()
                B = len(blk)

                R = (s1 / n)**2 / (s2 / n)
                Pi = sp / n

                R_err, Pi_err = np.nan, np.nan
                if B > 1:
                    nj = n - blk["n"]
                    Rj = ((s1 - blk["s1"]) / nj)**2 / ((s2 - blk["s2"]) / nj)
                    Pij = (sp - blk["sp"]) / nj
                    R_err = np.sqrt((B - 1) / B * np.sum((Rj - Rj.mean())**2))
                    Pi_err = np.sqrt((B - 1) / B * np.sum((Pij - Pij.mean())**2))

                rows.append((L, b, g["p"].mean(), n, B, R, R_err, Pi, Pi_err))

            res = pd.DataFrame(rows, columns=["L", "bin", "p", "n", "blocks", "R", "R_err", "Pi", "Pi_err"])
            res.to_csv(f"{export_dir}/crossing_{region}{suffix}_th{treshold}.csv", index=False)

            # Crossings between consecutive L: sign changes of the difference on the common bins
            print(f"-- Crossings for region = {region}, filter = {filt or 'all'}   ({len(d_reg)} windows)")
            for col in ["R", "Pi"]:
                for L1, L2 in zip(cross_Ls[:-1], cross_Ls[1:]):
                    diff = (res[res["L"] == L2].set_index("bin")[col] - res[res["L"] == L1].set_index("bin")[col]).dropna()
                    x = p_range[0] + (diff.index.to_numpy() + 0.5) * bin_width
                    y = diff.to_numpy()
                    cross = [x[k] - y[k] * (x[k + 1] - x[k]) / (y[k + 1] - y[k]) for k in range(len(y) - 1) if y[k] * y[k + 1] < 0]
                    print(f"   {col:2s}  L = {L1:4d} vs {L2:4d}  ->  p = {np.round(cross, 3)}")

            for name, col, ylabel in [("R", "R", r"$\langle S_{\max} \rangle^2 / \langle S_{\max}^2 \rangle$"),
                                      ("Pi", "Pi", r"$\Pi$")]:
                fig, ax = plt.subplots(figsize=(8, 6))
                for i, L in enumerate(sorted(res["L"].unique())):
                    d = res[res["L"] == L]
                    ax.errorbar(d["p"], d[col], yerr=d[f"{col}_err"], marker=markers[i % len(markers)], capsize=3, label=f"$L = {L}$")
                ax.axvline(p_c, color="gray", linestyle=":", label=f"$p_c = {p_c}$")
                ax.set_xlabel("$p$")
                ax.set_ylabel(ylabel)
                ax.set_title(f"region: {region}, {filt or 'all'}")
                ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.08), ncol=3)
                fig.savefig(f"{export_dir}/crossing_{name}_{region}{suffix}_th{treshold}.svg")
                plt.close(fig)
