"""
This script is in charge of reading already processed data
"""

import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

import modules.graph_histograms as gh       # To make pretty histograms


# -- READING SETTINGS
coordinates = "0N70W"
year = 25
treshold = 50

initial_cell = (0, 0)
data_path = f"temporal_results/{coordinates}/{year}/th{treshold}.csv"
 


# -- HISTOGRAM SETTING
min_area = 5e2
max_area = 1.7e6 

min_perimeter = 250
max_perimeter = 50000 

lin_bins_area = 200
log_bins_area = 60

lin_bins_perimeter = 200
log_bins_perimeter = 100

save_hist = 0
histogram_export_name = "temporal_results/trash.png"



# Read the data as a pandas dataframe
merged_data = pd.read_csv(data_path, index_col="ID")


print("-- Printing data -- ")
print(merged_data.sort_values("area"))
print(merged_data.sort_values("perimeter"))


print("--  Creating histogram --")

fig, axes = plt.subplots(2, 2, figsize=(12, 4))
gh.log_hist(axes[0, 0], merged_data["area"], min_area, max_area, "Area", ref_slope=2.05, nbins = log_bins_area)
gh.log_hist(axes[0, 1], merged_data["perimeter"], min_perimeter, max_perimeter, "Perimeter", ref_slope=2.14, nbins = log_bins_perimeter)

gh.lin_hist(axes[1, 0], merged_data["area"], min_area, max_area, "Area", ref_slope=2.05, nbins = lin_bins_area)
gh.lin_hist(axes[1, 1], merged_data["perimeter"], min_perimeter, max_perimeter, "Perimeter", ref_slope=2.14, nbins = lin_bins_perimeter)
plt.tight_layout()

plt.show()


if save_hist:
    print(f"Saving histogram to {histogram_export_name}")
    fig.savefig(histogram_export_name)
