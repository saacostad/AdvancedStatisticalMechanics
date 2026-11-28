"""
This script is in charge of the main execution of the project:

1. Process the real data (.tif) images
"""
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd


import modules.data_input as di        # All needed functions to process the .tif images
import modules.data_processing as dp        # All needed functions to process the CHUNKS



"""
----------------------------------------
        READ THE DATA
Important to notice that we have 3 different types of data:
    1. 2000 cover: 0-100% cover per pixer on the year 2000
    2. Loss: 0-25, 0 indicating no loss, >0 indicating a loss of forest in that respective year
    3. Mask: [1,2], indicates wheter the pixel is land or water
"""

coordinates = "0N70W"



N = 1
chunk_size = 40000


chunk_data_list = list()
borders_list = list()
max_ID = 0



data = di.read_coordinates(coordinates, 18, treshold=50, initial_cell = (0, 0), length = chunk_size)

print('WORKING WITH ', data.shape, ' DATA')

for i in range(N):

    horizontal_borders_list = list()
    horizontal_data_list = list()

    for j in range(N):
        temp_data, temp_borders, temp_ID = dp.ChunkAnalysis(dp.CreateChunk(data, (j * chunk_size, i * chunk_size), chunk_size), max_ID, True)
        horizontal_data_list.append(temp_data)
        horizontal_borders_list.append(temp_borders)

        max_ID = temp_ID

    borders_list.append(horizontal_borders_list)
    chunk_data_list.append(horizontal_data_list)


print(chunk_data_list)

# matches_list = list()
#
# # Create all the needed borders
# print("CREATING BORDERS")
# seams = []
# for i in range(N-1):
#     for j in range(N):      # horizontal neighbors: right of (i,j) vs left of (i,j+1)
#         seams.append(dp.BordersCheck(borders_list[i][j][1], borders_list[i+1][j][3]))
#
# for i in range(N):
#     for j in range(N-1):        # vertical neighbors: bottom of (i,j) vs top of (i+1,j)
#         seams.append(dp.BordersCheck(borders_list[i][j][2], borders_list[i][j+1][0]))
#
#
# print(seams)
# seams = np.concatenate(seams)
#
#
# print("CREATING PAIRS")
# pairs = [tuple(p) for p in np.unique(seams[:, :2], axis=0).tolist()]
# matches_list = dp.ConnectedComponents(pairs)                            # Merge all the data of all the borders

# Merge the chunks dataframes
flat_data = [df for row in chunk_data_list for df in row]
merged_data = pd.concat(flat_data, ignore_index=False)


print("-"*30, "\n")
print("DATAFRAME BEFORE")
print(merged_data)
print("\n", "-"*30)

# Change the data according to the borders data
print("MERGIN DATA")
# merged_data = dp.MergeBordersData(merged_data, matches_list, seams, False)

print("MERGED DATA")
input()
print("c...")

print("-"*30, "\n")
print("DATAFRAME AFTER")
print(merged_data)
print("\n", "-"*30)

merged_data.hist(bins = 50, figsize=(12, 4), layout=(1, 3))
plt.tight_layout()
plt.show()


merged_data.to_csv("FIRST_RUN.csv")
