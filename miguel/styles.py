import matplotlib.pyplot as plt


def paper_style():
    """Apply a simple paper style to matplotlib figures."""
    plt.style.use("default")

    plt.rcParams.update({
        # LaTeX-like serif font (mathtext, no usetex)
        "font.family": "serif",
        "mathtext.fontset": "cm",

        # Font sizes
        "font.size": 18,
        "axes.labelsize": 18,
        "axes.titlesize": 18,
        "xtick.labelsize": 18,
        "ytick.labelsize": 18,
        "legend.fontsize": 18,
        "legend.title_fontsize": 18,

        # Legend and colors
        "legend.frameon": False,
        "axes.prop_cycle": plt.cycler(color=["darkred", "darkblue", "black",
                                             "darkgreen", "darkorange", "darkmagenta"]),

        # Grid
        "axes.grid": True,
        "grid.alpha": 0.3,
        "grid.linestyle": "--",

        # Ticks: major and minor, inward, on all four sides
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,

        # Saving
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
        "pdf.fonttype": 42,     # Embed TrueType fonts in the PDF (not Type 3)
    })
