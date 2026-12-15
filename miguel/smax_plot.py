"""
Reads miguel/results/smax_sim.csv and makes the plots:
    1. R vs p for every L
    2. <S_max> vs L near p_c (log-log)
    3. Collapse: R vs (p - p_c) L^(1/nu)
"""
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

from miguel.styles import paper_style


# -- SETTINGS
data_path = "miguel/results/smax_sim.csv"      # Output of smax_sim.py
export_dir = "miguel/results"                  # Where the .svg are saved

p_c = 0.592746      # Site percolation threshold, square lattice
D = 91 / 48         # Fractal dimension
inv_nu = 3 / 4      # 1/nu

markers = ["o", "s", "^", "D", "v"]        # One marker per L


paper_style()

df = pd.read_csv(data_path)
Ls = sorted(df["L"].unique())


# -- FIGURE 1: R vs p
fig1, ax = plt.subplots(figsize=(8, 6))
for i, L in enumerate(Ls):
    d = df[df["L"] == L]
    ax.errorbar(d["p"], d["R"], yerr=d["R_err"], marker=markers[i % len(markers)], capsize=3, label=f"$L = {L}$")

ax.axvline(p_c, color="gray", linestyle=":", label=f"$p_c = {p_c}$")
ax.set_xlabel("$p$")
ax.set_ylabel(r"$\langle S_{\max} \rangle^2 / \langle S_{\max}^2 \rangle$")
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3)
fig1.savefig(f"{export_dir}/smax_R_vs_p.svg")


# -- FIGURE 2: <S_max> vs L at the p closest to p_c
p_values = df["p"].unique()
p_near = p_values[np.argmin(np.abs(p_values - p_c))]
d = df[np.isclose(df["p"], p_near)].sort_values("L")

(slope, intercept), cov = np.polyfit(np.log10(d["L"]), np.log10(d["mean_smax"]), 1, cov=True)
slope_err = np.sqrt(cov[0, 0])
print(f"p = {p_near:.6f}   fitted slope = {slope:.4f} +- {slope_err:.4f}   (D = {D:.4f})")

L0, S0 = d["L"].iloc[0], d["mean_smax"].iloc[0]

fig2, ax = plt.subplots(figsize=(8, 6))
ax.loglog(d["L"], d["mean_smax"], "o", label=f"$p = {p_near:.4f}$")
ax.loglog(d["L"], 10**intercept * d["L"]**slope, "-", label=f"fit slope = ${slope:.3f} \\pm {slope_err:.3f}$")
ax.loglog(d["L"], S0 * (d["L"] / L0)**D, "--", label=f"$D = 91/48 \\approx {D:.3f}$")
ax.set_xticks(d["L"], [str(L) for L in d["L"]])          # L values as major ticks
ax.xaxis.set_minor_formatter(plt.NullFormatter())       # No labels on minor ticks
ax.set_xlabel("$L$")
ax.set_ylabel(r"$\langle S_{\max} \rangle$")
ax.legend()
fig2.savefig(f"{export_dir}/smax_vs_L.svg")


# -- FIGURE 3: collapse
fig3, ax = plt.subplots(figsize=(8, 6))
for i, L in enumerate(Ls):
    d = df[df["L"] == L]
    x = (d["p"] - p_c) * L**inv_nu
    ax.errorbar(x, d["R"], yerr=d["R_err"], marker=markers[i % len(markers)], capsize=3, label=f"$L = {L}$")

ax.axvline(0, color="gray", linestyle=":")
ax.set_xlabel(r"$(p - p_c)\, L^{1/\nu}$")
ax.set_ylabel(r"$\langle S_{\max} \rangle^2 / \langle S_{\max}^2 \rangle$")
ax.legend()
fig3.savefig(f"{export_dir}/smax_collapse.svg")
