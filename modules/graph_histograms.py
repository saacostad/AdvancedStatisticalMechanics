import numpy as np
import matplotlib.pyplot as plt

def log_hist(ax, x, lo, hi, title, nbins=40, min_count=0, ref_slope=None):
    x = np.asarray(x)

    
    # If hi is set to 0, then simply don't cut the data
    if hi == 0:
        x = x[(x >= lo)]
    else:
        x = x[(x >= lo) & (x <= hi)]
    

    # TODO: make a regression on this data to check how it behaves

    edges = np.logspace(np.log10(lo), np.log10(hi), nbins + 1)
    counts, _ = np.histogram(x, bins=edges)
    density = counts / np.diff(edges)                # per unit size
    centers = np.sqrt(edges[:-1] * edges[1:])
    ok = counts >= min_count                         # drop sparse, noisy bins
    ax.loglog(centers[ok], density[ok], "o", color="#4C78A8")
    if ref_slope is not None and ok.any():           # reference power law through the first point
        c0, d0 = centers[ok][0], density[ok][0]
        ax.loglog(centers[ok], d0 * (centers[ok] / c0) ** (-ref_slope), "k--", lw=1,
                  label=f"slope -{ref_slope:.3f}")
        ax.legend()
    ax.set_title(title)
    ax.set_xlabel("size")
    ax.set_ylabel("counts")




def lin_hist(ax, x, lo, hi, title, nbins=50, ref_slope=None, logy=False):
    """Linear-bin histogram restricted to [lo, hi]. Y is counts per unit size."""
    x = np.asarray(x)


    # If hi is set to 0, then simply don't cut the data
    if hi == 0:
        x = x[(x >= lo)]
    else:
        x = x[(x >= lo) & (x <= hi)]

    edges = np.linspace(lo, hi, nbins + 1)
    counts, _ = np.histogram(x, bins=edges)
    widths = np.diff(edges)
    centers = 0.5 * (edges[:-1] + edges[1:])
    density = counts / widths

    ax.bar(centers, density, width=widths, color="#4C78A8", edgecolor="white")

    if ref_slope is not None:
        # reference power law, anchored to the first bin
        ref = density[0] * (centers / centers[0]) ** (-ref_slope)
        ax.plot(centers, ref, "k--", lw=1.2, label=f"slope -{ref_slope:.3f}")
        ax.legend()

    if logy:
        ax.set_yscale("log")
    ax.set_title(f"{title}")
    ax.set_xlabel("size")
    ax.set_ylabel("counts")



