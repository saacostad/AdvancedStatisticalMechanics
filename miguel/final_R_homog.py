"""
Final figure: R = <S_max>^2 / <S_max^2> vs p in 0N70W, only with the 25 % most homogeneous
windows (filter _homog of smax_data_plot.py), for L = 128, 256, 512.
"""
import os

import matplotlib.pyplot as plt
import pandas as pd

from miguel.styles import paper_style


# -- SETTINGS
all_Ls = [64, 128, 256, 512]    # Same colors and markers as final_R.py
Ls = [128, 256, 512]            # L = 64 has no sub-windows, so no homogeneity filter
p_c = 0.5927            # Reference line
treshold = 30           # Selects the input .csv

data_path = f"miguel/results/crossing_0N70W_homog_th{treshold}.csv"   # From smax_data_plot.py
export_dir = "miguel/results/final"
export_name = f"{export_dir}/final_R_homog_th{treshold}"    # .svg and .pdf

markers = ["o", "s", "^", "D"]      # Same as final_R.py


paper_style()
os.makedirs(export_dir, exist_ok=True)

df = pd.read_csv(data_path)
colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]

fig, ax = plt.subplots(figsize=(9, 6.5))
for L in Ls:
    i = all_Ls.index(L)
    d = df[df["L"] == L].sort_values("p")
    ax.errorbar(d["p"], d["R"], yerr=d["R_err"], color=colors[i], marker=markers[i],
                markersize=5, capsize=2, label=f"$L = {L}$")

ax.axvline(p_c, color="gray", linestyle=":", linewidth=2, label=f"$p_c = {p_c}$")
ax.set_xlabel("$p$")
ax.set_ylabel(r"$R = \langle S_{\max} \rangle^2 / \langle S_{\max}^2 \rangle$")
ax.set_title("0N70W, 25 % de ventanas más homogéneas")
ax.legend(loc="lower right")

fig.savefig(f"{export_name}.svg")
fig.savefig(f"{export_name}.pdf")
print(f"Saved {export_name}.svg and .pdf")
