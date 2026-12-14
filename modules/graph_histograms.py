import numpy as np
import matplotlib.pyplot as plt
import powerlaw


def powerlaw_ccdf(ax, x, percentile, lo, hi, title, discrete=True):
    """Plots the CCDF to verify the tail and check for exponential cutoffs."""
    x = np.asarray(x)
    
    # Remove giant cluster (same logic as above)
    sorted_x = np.sort(x)[::-1]
    if len(sorted_x) > 1 and sorted_x[0] > 10 * sorted_x[1]:
        x = x[x != sorted_x[0]]

    if hi == 0:
        x = x[x >= lo]
    else:
        x = x[(x >= lo) & (x <= hi)]
        
    fit = powerlaw.Fit(x, discrete=discrete)
    
    # Plot empirical CCDF
    fit.plot_ccdf(ax=ax, color='black', marker='.', linestyle='None', markersize=4, label='data')

    # Plot theoretical MLE power law CCDF
    fit.power_law.plot_ccdf(ax=ax, color='red', linestyle='-', linewidth=2, label=f'MLE fit: {fit.power_law.alpha}')
                            
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlabel("Cluster size")
    ax.set_title(f"{title},  QF = {fit.D}")
    ax.legend()

    return fit.xmin, np.percentile(x, percentile), fit.power_law.alpha


def log_hist(ax, x, lo, hi, title, nbins=40, min_count=0, ref_slope=None):
    x = np.asarray(x)
    
    # Just in case
    if lo == 0: lo = 1

    # If hi is set to 0, then simply don't cut the data
    if hi == 0:
        x = x[(x > lo)]
        hi = x.max()  # needed for the bin edges below (np.log10(0) would fail)
    else:
        x = x[(x > lo) & (x <= hi)]
    
    edges = np.logspace(np.log10(lo), np.log10(hi), nbins + 1)
    counts, _ = np.histogram(x, bins=edges)
    density = counts / np.diff(edges)                # per unit size
    centers = np.sqrt(edges[:-1] * edges[1:])
    ok = (counts >= min_count) & (density > 0)       # drop sparse bins and zeros (log of 0 is undefined)
    ax.loglog(centers[ok], density[ok], "o", color="#4C78A8")

    # Linear regression in log-log space: log10(density) = slope * log10(size) + intercept
    if ok.sum() >= 2:
        logx = np.log10(centers[ok])
        logy = np.log10(density[ok])
        slope, intercept = np.polyfit(logx, logy, 1)
        fit_y = 10 ** (slope * logx + intercept)
        ax.loglog(centers[ok], fit_y, "r-", lw=1.5, label=f"fit slope = {slope:.3f}")

    if ref_slope is not None and ok.any():           # reference power law through the first point
        c0, d0 = centers[ok][0], density[ok][0]
        ax.loglog(centers[ok], d0 * (centers[ok] / c0) ** (-ref_slope), "k--", lw=1,
                  label=f"ref slope = -{ref_slope:.3f}")

    if ax.get_legend_handles_labels()[0]:
        ax.legend()

    ax.set_title(title)
    ax.set_xlabel("size")
    ax.set_ylabel("counts")



def lin_hist(ax, x, lo, hi, title, nbins=50, ref_slope=None,
             stimated_slope = None,
             logy=False, min_count=0):

    x = np.asarray(x)

    # Restrict data
    if hi == 0:
        x = x[x >= lo]
        hi = x.max()
    else:
        x = x[(x >= lo) & (x <= hi)]

   # Freedman-Diaconis binning
    edges = np.histogram_bin_edges(x, bins="fd")

    counts, _ = np.histogram(x, bins=edges)

    widths = np.diff(edges)
    centers = 0.5 * (edges[:-1] + edges[1:])

   # Density and normalization
    density = counts / widths
    hist = density / density.max()

    ax.stairs(hist, edges, fill=True, alpha=0.7, edgecolor="white") 

    if stimated_slope is None:
        # Regression in log-log space
        ok = (counts >= min_count) & (density > 0) & (centers > 0)
        if ok.sum() >= 2:
            slope, intercept = np.polyfit(
                np.log10(centers[ok]),
                np.log10(density[ok]),
                1
            )

            fit_y = 10**(slope * np.log10(centers) + intercept)
            fit_y /= density.max()

            ax.plot(centers, fit_y, "r-",
                    lw=1.5, label=f"fit slope = {slope:.3f}")
    else: 
        stim = hist[0] * (centers / centers[0])**(-stimated_slope)
        ax.plot(centers, stim, "r-",
                lw=1.2, label=f"fit slope = -{stimated_slope:.3f}")



    # Reference power law
    if ref_slope is not None:
        for i, slope in enumerate(ref_slope):
            ref = hist[0] * (centers / centers[0])**(-slope)
            ax.plot(centers, ref, "--",
                    lw=1.2, label=f"ref slope {i} = -{slope:.3f}")

    if ax.get_legend_handles_labels()[0]:
        ax.legend()

    if logy:
        ax.set_yscale("log")

    ax.set_title(title)
    ax.set_xlabel("size")
    ax.set_ylabel("Normalized counts")

    return centers, hist, edges
