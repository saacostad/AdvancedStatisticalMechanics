"""
Two-point correlation function of the forest occupation of one tile.

For every block_size x block_size block without water computes
    C(r) = <n(x) n(x + r)> - p^2
with FFT (zero padding, so the boundaries are open), averages it radially and over
the blocks (jackknife errors between blocks) and fits C(r) ~ r^(-a).
"""
import time

import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import tifffile as tf

from miguel.styles import paper_style


# -- SETTINGS
tile = "0N70W"          # Folder data/{tile}/
years = [0, 25]         # 0 = forest of the year 2000
treshold = 30           # Forest = canopy cover > treshold (%)
block_size = 4096       # Size of the blocks (pixels)
min_land = 0.99         # A block is used only if more than this fraction has datamask == 1
r_max = 1024            # Max distance (pixels) of C(r)
fit_range = (16, 256)   # Range of r (pixels) of the power law fit: where C(r) looks linear in log-log

stripe_height = block_size      # read_stripe reads one row of blocks at a time
export_name = f"miguel/results/correlation_{tile}_th{treshold}"     # .csv and .svg


def read_stripe(path, row, width):
    """ Reads rows [row, row + stripe_height) and columns [0, width) of a .tif as uint8 """
    with tf.TiffFile(path) as tif:
        page = tif.pages[0]
        out = np.empty((stripe_height, page.shape[1]), np.uint8)
        for k in range(stripe_height):
            tif.filehandle.seek(page.dataoffsets[row + k])
            out[k] = page.decode(tif.filehandle.read(page.databytecounts[row + k]), row + k)[0].reshape(-1)
    return out[:, :width]


def correlation(n):
    """ Radially averaged C(r) = <n(x) n(x + r)> - p^2 of a square occupation matrix (open boundaries) """
    N = n.shape[0]
    p = n.mean()

    # Sum over x of n(x) n(x + r) for every displacement r. Zero padding to 2N avoids the periodicity of the FFT
    F = np.fft.rfft2(n, s=(2 * N, 2 * N))
    A = np.fft.irfft2(F * np.conj(F), s=(2 * N, 2 * N))
    del F

    d = np.arange(-r_max, r_max + 1)
    A = A[np.ix_(d % (2 * N), d % (2 * N))]             # Displacements from -r_max to r_max
    pairs = np.outer(N - np.abs(d), N - np.abs(d))      # Number of pairs (x, x + r) inside the block
    corr = A / pairs - p**2

    # Radial average over rings of integer r
    r = np.rint(np.sqrt(d[:, None]**2 + d[None, :]**2)).astype(int)
    ok = r <= r_max
    return np.bincount(r[ok], weights=corr[ok]) / np.bincount(r[ok])


def fit_slope(r, C):
    """ Exponent a and amplitude of C(r) = amp * r^(-a), fitted in log-log """
    slope, intercept = np.polyfit(np.log10(r), np.log10(C), 1)
    return -slope, 10**intercept


paper_style()


# -- C(r) OF EVERY BLOCK WITHOUT WATER
with tf.TiffFile(f"data/{tile}/2000.tif") as tif:
    size = min(tif.pages[0].shape)
n_blocks = size // block_size
width = n_blocks * block_size

C_blocks = {year: list() for year in years}
p_blocks = {year: list() for year in years}
t_start = time.perf_counter()

for bi in range(n_blocks):
    r0 = bi * block_size
    land = read_stripe(f"data/{tile}/mask.tif", r0, width) == 1
    tree = (read_stripe(f"data/{tile}/2000.tif", r0, width) > treshold) & land
    loss = read_stripe(f"data/{tile}/loss.tif", r0, width)

    for bj in range(n_blocks):
        cols = slice(bj * block_size, (bj + 1) * block_size)
        if land[:, cols].mean() <= min_land: continue

        for year in years:
            # Same criterion as smax_data.py: forest of 2000 not lost until this year
            n = (tree[:, cols] & ~((loss[:, cols] >= 1) & (loss[:, cols] <= year))).astype(np.float64)
            C_blocks[year].append(correlation(n))
            p_blocks[year].append(n.mean())

        print(f"   block ({bi}, {bj})   p = " + ", ".join(f"{p_blocks[y][-1]:.3f}" for y in years))

print(f"\\__ {len(C_blocks[years[0]])} blocks without water of {n_blocks**2}   ({time.perf_counter() - t_start:.0f} s)\n")


# -- AVERAGE OVER BLOCKS, JACKKNIFE AND FIT
r = np.arange(r_max + 1)
in_fit = (r >= fit_range[0]) & (r <= fit_range[1])
results = {"r": r}
fit_rows = list()

fig, ax = plt.subplots(figsize=(8, 6))
for year in years:
    Cb = np.array(C_blocks[year])
    B = len(Cb)
    C = Cb.mean(axis=0)

    # Jackknife: leave one block out
    Cj = (B * C - Cb) / (B - 1)
    C_err = np.sqrt((B - 1) / B * np.sum((Cj - Cj.mean(axis=0))**2, axis=0))

    if np.any(C[in_fit] <= 0) or np.any(Cj[:, in_fit] <= 0):
        print(f"WARNING: C(r) <= 0 inside the fit range for {2000 + year}")

    a, amp = fit_slope(r[in_fit], C[in_fit])
    a_j = np.array([fit_slope(r[in_fit], c[in_fit])[0] for c in Cj])
    a_err = np.sqrt((B - 1) / B * np.sum((a_j - a_j.mean())**2))
    print(f"{2000 + year}:  p = {np.mean(p_blocks[year]):.4f}   a = {a:.3f} +- {a_err:.3f}   ({B} blocks, r in {fit_range} px)")
    fit_rows.append((2000 + year, a, a_err, amp, fit_range[0], fit_range[1], B))

    results[f"C_{2000 + year}"] = C
    results[f"C_err_{2000 + year}"] = C_err

    pos = (r > 0) & (C > 0)
    line, = ax.loglog(r[pos], C[pos], "-", linewidth=2, label=f"{2000 + year}:  $a = {a:.2f} \\pm {a_err:.2f}$")
    ax.fill_between(r[pos], (C - C_err)[pos], (C + C_err)[pos], color=line.get_color(), alpha=0.25, linewidth=0)
    ax.loglog(r[in_fit], amp * r[in_fit]**(-a), "--", color="black", linewidth=1.5)

# Reference: a = 3/2 (Harris / Weinrib criterion with nu = 4/3), through the first fitted point of the last year
ax.loglog(r[in_fit], C[in_fit][0] * (r[in_fit] / r[in_fit][0])**(-1.5), ":", color="gray", linewidth=2, label="$r^{-3/2}$")

ax.axvspan(*fit_range, color="gray", alpha=0.08)
ax.set_xlabel("$r$ [pixels]")
ax.set_ylabel("$C(r)$")
ax.set_title(f"{tile}, treshold {treshold}%")
ax.legend()
fig.savefig(f"{export_name}.svg")

pd.DataFrame(results).to_csv(f"{export_name}.csv", index=False)
pd.DataFrame(fit_rows, columns=["year", "a", "a_err", "amp", "r_min", "r_max", "blocks"]).to_csv(f"{export_name}_fit.csv", index=False)
print(f"Saved {export_name}.svg, {export_name}.csv and {export_name}_fit.csv")
