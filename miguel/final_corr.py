"""
Final figure: two-point correlation C(r) of the forest of 0N70W in 2000 and 2025 (log-log),
with the power law fit C(r) ~ r^(-a) and a reference line of slope -3/2.

Reads the results of correlation.py (C(r) with jackknife errors, and the fit with its error).
"""
import os

import matplotlib.pyplot as plt
import pandas as pd

from miguel.styles import paper_style


# -- SETTINGS
tile = "0N70W"          # Same as correlation.py
treshold = 30           # Same as correlation.py
pixel_km = 0.03         # ~30 m per pixel, for the top axis

data_name = f"miguel/results/correlation_{tile}_th{treshold}"     # .csv and _fit.csv, from correlation.py
export_dir = "miguel/results/final"
export_name = f"{export_dir}/final_corr_th{treshold}"


paper_style()
os.makedirs(export_dir, exist_ok=True)

df = pd.read_csv(f"{data_name}.csv")
fits = pd.read_csv(f"{data_name}_fit.csv")
r = df["r"].to_numpy()

fig, ax = plt.subplots(figsize=(9, 6.5))
for _, f in fits.iterrows():
    year = int(f["year"])
    C, C_err = df[f"C_{year}"].to_numpy(), df[f"C_err_{year}"].to_numpy()

    pos = (r > 0) & (C > 0)
    line, = ax.loglog(r[pos], C[pos], "-", linewidth=2, label=f"{year}:  $a = {f['a']:.2f} \\pm {f['a_err']:.2f}$")
    ax.fill_between(r[pos], (C - C_err)[pos], (C + C_err)[pos], color=line.get_color(), alpha=0.25, linewidth=0)

    # Fitted power law, only on its range
    r_fit = r[(r >= f["r_min"]) & (r <= f["r_max"])]
    ax.loglog(r_fit, f["amp"] * r_fit**(-f["a"]), "--", color="black", linewidth=1.5)

# Reference slope -3/2, through the start of the fit of the last year
r_ref = r[(r >= f["r_min"]) & (r <= f["r_max"])]
ax.loglog(r_ref, f["amp"] * r_ref[0]**(-f["a"]) * (r_ref / r_ref[0])**(-1.5), ":", color="gray", linewidth=2.5,
          label="Referencia $r^{-3/2}$")
ax.loglog([], [], "--", color="black", linewidth=1.5, label="Ajuste $C \\propto r^{-a}$")     # Legend entry only

ax.axvspan(f["r_min"], f["r_max"], color="gray", alpha=0.08)
ax.set_xlabel("$r$ [píxeles de 30 m]")
ax.set_ylabel("$C(r)$")
ax.set_title(f"{tile}: correlación de dos puntos del bosque")
ax.legend(loc="lower left")

# Top axis in km
top = ax.secondary_xaxis("top", functions=(lambda x: x * pixel_km, lambda x: x / pixel_km))
top.set_xlabel("$r$ [km]")

fig.savefig(f"{export_name}.svg")
fig.savefig(f"{export_name}.pdf")
print(f"Saved {export_name}.svg and .pdf")
