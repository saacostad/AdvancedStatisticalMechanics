"""
This script is in charge of reading already processed data
"""

import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

import modules.graph_histograms as gh       # To make pretty histograms



# -- HISTOGRAM SETTING
min_area = 500
max_area = 10000 

min_perimeter = 100
max_perimeter = 50000 

lin_bins = 100
log_bins = 40

histogram_export_name = "temporal_results/trash.png"



# -- READ THE DATA
# Path to the data
data_path = "temporal_results/59percent_data.csv"

# Read the data as a pandas dataframe
merged_data = pd.read_csv(data_path, index_col="ID")


print("-- Printing data -- ")
print(merged_data.sort_values("area"))
print(merged_data.sort_values("perimeter"))


print("--  Creating histogram --")

fig, axes = plt.subplots(2, 2, figsize=(12, 4))
gh.log_hist(axes[0, 0], merged_data["area"], min_area, max_area, "Area", ref_slope=2.05, nbins = log_bins)
gh.log_hist(axes[0, 1], merged_data["perimeter"], min_perimeter, max_perimeter, "Perimeter", ref_slope=2.14, nbins = log_bins)

gh.lin_hist(axes[1, 0], merged_data["area"], min_area, max_area, "Area", ref_slope=2.05, nbins = lin_bins)
gh.lin_hist(axes[1, 1], merged_data["perimeter"], min_perimeter, max_perimeter, "Perimeter", ref_slope=2.14, nbins = lin_bins)
plt.tight_layout()

plt.show()

print(f"Saving histogram to {histogram_export_name}")
fig.savefig(histogram_export_name)
