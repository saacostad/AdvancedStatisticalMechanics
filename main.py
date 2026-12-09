"""
This script is in charge of the main execution of the project:

1. Process the real data (.tif) images
"""
import numpy as np
import matplotlib.pyplot as plt
import pandas as pd


import modules.data_input as di             # All needed functions to process the .tif images
import modules.data_processing as dp        # All needed functions to process the CHUNKS
import modules.graph_histograms as gh       # To make pretty histograms


"""
----------------------------------------
        READ THE DATA
Important to notice that we have 3 different types of data:
    1. 2000 cover: 0-100% cover per pixer on the year 2000
    2. Loss: 0-25, 0 indicating no loss, >0 indicating a loss of forest in that respective year
    3. Mask: [1,2], indicates wheter the pixel is land or water
"""


# -- MAIN DATA EXTRACTION SETTINGS
coordinates = "0N70W"
read_data_length = 40000
year = 25
treshold = 70

initial_cell = (0, 0)
data_export_name = "test.csv"

# -- SUBDIVISION SETTINGS
N = 4
chunk_size = int(read_data_length / N)

# -- HISTOGRAM SETTING
min_x = 1
max_x = 100000
histogram_export_name = "Histogram.svg"



# -- Print info
print(f"""
USING COORDINATES IN {coordinates}
\\__ for year 20{year}    
\\__ treshold = {treshold}%
\n""")
print(f"""
Reading data from initial cell {initial_cell}
\\__ Chunk size: {chunk_size}
\\__ # of mini-chunks: {N}
\n""")

# -- Read the data: data is the matrix of forestation, mask is the matrix of permanent water boddies
data, mask = di.read_coordinates(coordinates, year, treshold=treshold, initial_cell = initial_cell, length = read_data_length)


# -- Analyse every chunk separately
print("""
--  Performing analisys of each chunk    --
""")
chunk_data_list = list()
borders_list = list()
max_ID = 0
for i in range(N):

    horizontal_borders_list = list()
    horizontal_data_list = list()

    for j in range(N):

        print(f"-- Data analisis for cell {(j * chunk_size, i * chunk_size)} - {(j * chunk_size + chunk_size, i * chunk_size + chunk_size)}")

        temp_data, temp_borders, temp_ID, percentage = dp.ChunkAnalysis(
                dp.CreateChunk(data, (j * chunk_size, i * chunk_size), chunk_size),     # For the real data
                dp.CreateChunk(mask, (j * chunk_size, i * chunk_size), chunk_size),     # For the mask data
                max_ID, True)

        print(f"Coverage percentage: {percentage}")
        horizontal_data_list.append(temp_data)
        horizontal_borders_list.append(temp_borders)

        max_ID = temp_ID

    borders_list.append(horizontal_borders_list)
    chunk_data_list.append(horizontal_data_list)
print("""
--  Finished single chunk analysis
""")



# -- If N > 1, then we subdivided the chunkzote. Therefore, we have to create the borders data and analyse it
if N > 1:
    matches_list = list()

    # Create all the needed borders
    print(f"""
    --      STARTING DATA MERGING   --  
    \\___ Borders selection (with periodic boundary conditions)
          """)
    seams = []
    for i in range(N):
        for j in range(N):

            print(f"    cell {i+1}/{N} {j+1}/{N}")

            # For any strange reason, this was flipped
            seams.append(dp.BordersCheck(borders_list[i][j][2], borders_list[(i + 1) % N][j][0]))
            seams.append(dp.BordersCheck(borders_list[i][j][1], borders_list[i][(j + 1) % N][3]))
    
    seams = np.concatenate(seams)


    print("\\___ Creating pairs")
    pairs = [tuple(p) for p in np.unique(seams[:, :2], axis=0).tolist()]
    matches_list = dp.ConnectedComponents(pairs)                            # Merge all the data of all the borders


print(f"\\___ Formatting the data")
# -- Merge the chunks dataframes
flat_data = [df for row in chunk_data_list for df in row]
merged_data = pd.concat(flat_data, ignore_index=False)



if N > 1:
    print("-"*30, "\n")
    print("===> DataFrame BEFORE merging")
    print(merged_data)
    print("\n", "-"*30)

    # Change the data according to the borders data
    print("===> MERGIN DATA")
    merged_data = dp.MergeBordersData(merged_data, matches_list, seams, False).drop("adjacent_pairs", axis = 1)
    print("\\__ Data merged")
    print("c...")
else:
    print("===> Calculating the perimeter")
    # If we don't apply the data merging, then we shall find the perimiter by our own
    merged_data["perimeter"] = 4 * merged_data["area"] - 2 * merged_data["adjacent_pairs"]
    merged_data = merged_data.drop("adjacent_pairs", axis = 1)



print("-"*30, "\n")
print("===  RESULTING DATAFRAME ===")
print(merged_data)
print("\n", "-"*30)
print(f"Saving data to {data_export_name}")
merged_data.to_csv(data_export_name)



print("--  Creating histogram --")

fig, axes = plt.subplots(2, 2, figsize=(12, 4))
gh.log_hist(axes[0, 0], merged_data["area"], min_x, max_x, "Area", ref_slope=2.05)
gh.log_hist(axes[0, 1], merged_data["perimeter"], min_x, max_x, "Perimeter", ref_slope=2.14)

gh.lin_hist(axes[1, 0], merged_data["area"], min_x, max_x, "Area", ref_slope=2.05)
gh.lin_hist(axes[1, 1], merged_data["perimeter"], min_x, max_x, "Perimeter", ref_slope=2.14)
plt.tight_layout()

plt.show()

print(f"Saving histogram to {histogram_export_name}")
fig.savefig(histogram_export_name)

