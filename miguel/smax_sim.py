"""
Random 2D site percolation (square lattice, 4 neighbours, open boundaries).

For each (L, p) computes the ratio R = <S_max>^2 / <S_max^2>,
where S_max is the size of the largest cluster, and saves it to a .csv
"""
import os
import time

import numpy as np
import pandas as pd
import cc3d


# -- SETTINGS
Ls = [32, 64, 128, 256, 512]                                       # Lattice sizes
ps = np.sort(np.append(np.linspace(0.55, 0.64, 19), 0.592746))     # Occupation probabilities, plus p_c
N = 2000            # Realizations per (L, p)
seed = 42           # Seed of the random generator (reproducible results)

export_name = "miguel/results/smax_sim.csv"                         # Output .csv


rng = np.random.default_rng(seed)
os.makedirs(os.path.dirname(export_name), exist_ok=True)

rows = list()

for L in Ls:
    print(f"-- L = {L}")
    t0 = time.perf_counter()

    for p in ps:
        smax = np.zeros(N)

        for k in range(N):
            labels = cc3d.connected_components(rng.random((L, L)) < p, connectivity=4)
            smax[k] = np.bincount(labels.ravel(), minlength=2)[1:].max()     # Skip label 0 (empty sites)

        s1, s2 = smax.sum(), (smax**2).sum()
        mean_smax, mean_smax2 = s1 / N, s2 / N
        R = mean_smax**2 / mean_smax2

        # Jackknife: leave one realization out
        jk_smax = (s1 - smax) / (N - 1)
        jk_smax2 = (s2 - smax**2) / (N - 1)
        jk_R = jk_smax**2 / jk_smax2
        R_err = np.sqrt((N - 1) / N * np.sum((jk_R - jk_R.mean())**2))

        rows.append((L, p, N, mean_smax, mean_smax2, R, R_err))
        print(f"   p = {p:.4f}   R = {R:.4f} +- {R_err:.4f}")

    print(f"\\__ Time for L = {L}: {time.perf_counter() - t0:.1f} s\n")


df = pd.DataFrame(rows, columns=["L", "p", "N", "mean_smax", "mean_smax2", "R", "R_err"])
print(f"Saving data to {export_name}")
df.to_csv(export_name, index=False)
