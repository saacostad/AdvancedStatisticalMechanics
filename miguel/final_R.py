"""
Final figures: R = <S_max>^2 / <S_max^2> and Pi (vertical crossing probability) vs p,
in separate figures with the same axes: random site percolation (_sim) and real data in 0N70W (_data).

The random percolation is simulated here on the same bins of p as the real data
(smax_sim.csv only covers 0.55 < p < 0.64 and has no Pi) and saved to a cache .csv,
so it is only simulated the first time.
"""
import os
import time

import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import cc3d

from miguel.styles import paper_style


# -- SETTINGS
Ls = [64, 128, 256, 512]    # One curve per L, same as the real data
p_c = 0.5927                # Reference line
treshold = 30               # Selects the real data .csv

# Random percolation
sim_ps = np.sort(np.append(np.arange(0.31, 0.90, 0.02), p_c))     # Centers of the bins of the real data, and p_c
N = 2000                    # Realizations per (L, p)
seed = 42                   # Seed of the random generator

export_dir = "miguel/results/final"
sim_path = f"{export_dir}/synthetic_R_Pi.csv"                    # Cache of the simulation
data_path = f"miguel/results/crossing_0N70W_th{treshold}.csv"     # From smax_data_plot.py

markers = ["o", "s", "^", "D"]      # One marker per L


paper_style()
os.makedirs(export_dir, exist_ok=True)


# -- RANDOM PERCOLATION (only if there is no cache)
if not os.path.exists(sim_path):
    rng = np.random.default_rng(seed)
    rows = list()

    for L in Ls:
        print(f"-- Simulating L = {L}")
        t0 = time.perf_counter()

        for p in sim_ps:
            smax = np.zeros(N)
            spans = np.zeros(N)

            for k in range(N):
                labels = cc3d.connected_components(rng.random((L, L)) < p, connectivity=4)
                smax[k] = np.bincount(labels.ravel(), minlength=2)[1:].max()
                top = labels[0][labels[0] > 0]
                spans[k] = np.isin(top, labels[-1]).any()          # Same cluster on first and last row

            # R with jackknife error (leave one realization out), Pi with binomial error
            s1, s2 = smax.sum(), (smax**2).sum()
            R = (s1 / N)**2 / (s2 / N)
            Rj = ((s1 - smax) / (N - 1))**2 / ((s2 - smax**2) / (N - 1))
            R_err = np.sqrt((N - 1) / N * np.sum((Rj - Rj.mean())**2))
            Pi = spans.mean()
            Pi_err = np.sqrt(Pi * (1 - Pi) / N)

            rows.append((L, p, N, R, R_err, Pi, Pi_err))

        print(f"\\__ {time.perf_counter() - t0:.0f} s")

    pd.DataFrame(rows, columns=["L", "p", "N", "R", "R_err", "Pi", "Pi_err"]).to_csv(sim_path, index=False)

sim = pd.read_csv(sim_path)
real = pd.read_csv(data_path)


# -- FIGURES: for R and for Pi, one figure for the simulation and one for the data,
#    with the same limits and the same legend so they can be compared side by side
colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
x_lim = (min(sim["p"].min(), real["p"].min()) - 0.02, max(sim["p"].max(), real["p"].max()) + 0.02)

for name, col, ylabel in [("R", "R", r"$R = \langle S_{\max} \rangle^2 / \langle S_{\max}^2 \rangle$"),
                          ("Pi", "Pi", r"$\Pi$")]:
    # Same y limits for both figures: the range of both data sets with their errors
    lo = min((sim[col] - sim[f"{col}_err"]).min(), (real[col] - real[f"{col}_err"]).min())
    hi = max((sim[col] + sim[f"{col}_err"]).max(), (real[col] + real[f"{col}_err"]).max())
    y_lim = (lo - 0.03 * (hi - lo), hi + 0.03 * (hi - lo))

    for kind, df, title in [("sim", sim, "Percolación aleatoria"), ("data", real, "Datos: 0N70W, 2000-2025")]:
        fig, ax = plt.subplots(figsize=(10, 6.5))
        for i, L in enumerate(Ls):
            d = df[df["L"] == L].sort_values("p")
            ax.errorbar(d["p"], d[col], yerr=d[f"{col}_err"], color=colors[i], marker=markers[i],
                        markersize=5, capsize=2, label=f"$L = {L}$")
        ax.axvline(p_c, color="gray", linestyle=":", linewidth=2, label=f"$p_c = {p_c}$")

        ax.set_xlim(*x_lim)
        ax.set_ylim(*y_lim)
        ax.set_title(title)
        ax.set_xlabel("$p$")
        ax.set_ylabel(ylabel)
        ax.legend(loc="center left", bbox_to_anchor=(1.01, 0.5))     # Outside, same place in both figures

        fig.savefig(f"{export_dir}/final_{name}_{kind}_th{treshold}.svg")
        fig.savefig(f"{export_dir}/final_{name}_{kind}_th{treshold}.pdf")
        plt.close(fig)
        print(f"Saved {export_dir}/final_{name}_{kind}_th{treshold}.svg and .pdf")
