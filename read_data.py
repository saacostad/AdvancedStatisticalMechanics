"""
This script is in charge of reading already processed data
"""

import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

import modules.graph_histograms as gh       # To make pretty histograms


# -- READING SETTINGS
coordinates = "10N70W"
year = 25
treshold = 30
anotation = ""

initial_cell = (0, 0)
data_path = f"temporal_results/{coordinates}/{year}/th{treshold}{anotation}.csv"
 


# -- HISTOGRAM SETTING
min_area = 0
max_area = 0

min_perimeter = 0
max_perimeter = 0

percentile = 99.99

lin_bins_area = 50
log_bins_area = 60

lin_bins_perimeter = 50
log_bins_perimeter = 100


# If we want to make it automatically: chooses the limit at the j-th biggest cluster
auto_binning = 1


save_hist = 1
histogram_export_name =f"temporal_results/{coordinates}/{year}/th{treshold}{anotation}.png" 



# Read the data as a pandas dataframe
merged_data = pd.read_csv(data_path, index_col="ID")


print("-- Printing data -- ")
print(merged_data.sort_values("area"))
print(merged_data.sort_values("perimeter"))


print("--  Creating histogram --")

fig, axes = plt.subplots(2, 2, figsize=(12, 4))
# gh.log_hist(axes[0, 0], merged_data["area"], min_area, max_area, "Area", ref_slope=2.05, nbins = log_bins_area)
# gh.log_hist(axes[0, 1], merged_data["perimeter"], min_perimeter, max_perimeter, "Perimeter", ref_slope=2.14, nbins = log_bins_perimeter)


min_area, max_area, alpha_area = gh.powerlaw_ccdf(axes[0, 0], merged_data["area"], percentile, min_area, max_area, "Area", discrete=True)
min_peri, max_peri, alpha_perimeter = gh.powerlaw_ccdf(axes[0, 1], merged_data["perimeter"], percentile, min_perimeter, max_perimeter, "Perimeter", discrete=True)
print(min_area, max_area)
print(min_peri, max_peri)

gh.lin_hist(axes[1, 0], merged_data["area"], min_area, max_area, "Area", ref_slope=[2.05], nbins = lin_bins_area, stimated_slope=alpha_area)
gh.lin_hist(axes[1, 1], merged_data["perimeter"], min_peri, max_peri, "Perimeter", ref_slope=[2.14, 2.05], nbins = lin_bins_perimeter, stimated_slope=alpha_perimeter)
plt.tight_layout()

plt.show()


if save_hist:
    print(f"Saving histogram to {histogram_export_name}")
    fig.savefig(histogram_export_name)
