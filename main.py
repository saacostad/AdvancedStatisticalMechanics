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
coordinates = "10N70W"
read_data_length = 40000
year = 25
treshold = 30
anotation = ""

initial_cell = (0, 0)
data_export_name = f"temporal_results/{coordinates}/{year}/th{treshold}{anotation}.csv"


# This is to generate random data and check if our things are working alright
do_random_data = 0
P_random_data = 0.4     # Probability of our random data

# -- SUBDIVISION SETTINGS
N = 16
chunk_size = int(read_data_length / N)

# -- HISTOGRAM SETTING
min_x = 100
max_x = 1000

lin_bins = 100
log_bins = 40

histogram_export_name =f"temporal_results/{coordinates}/th{treshold}.png" 


# If we are using random data, let's just not save anything
if do_random_data:
    data_export_name = None
    histogram_export_name = None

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



if do_random_data:
    rng = np.random.default_rng()     # Random generator
    data = (rng.random((read_data_length, read_data_length)) < P_random_data).astype(np.uint32) 
    mask = np.zeros_like(data)
else:
    # -- Read the data: data is the matrix of forestation, mask is the matrix of permanent water boddies
    data, mask = di.read_coordinates(coordinates, year, treshold=treshold, initial_cell = initial_cell, length = read_data_length)


# -- Analyse every chunk separately
print("""
--  Performing analisys of each chunk    --
""")
chunk_data_list = list()
borders_list = list()
max_ID = 0

interesting_cells = list()

window_edge_borders = list()

for j in range(N):

    horizontal_borders_list = list()
    horizontal_data_list = list()

    for i in range(N):

        print(f"-- Data analisis for cell {(j * chunk_size, i * chunk_size)} - {(j * chunk_size + chunk_size, i * chunk_size + chunk_size)}")

        temp_data, temp_borders, temp_ID, percentage = dp.ChunkAnalysis(
                dp.CreateChunk(data, (j * chunk_size, i * chunk_size), chunk_size),     # For the real data
                dp.CreateChunk(mask, (j * chunk_size, i * chunk_size), chunk_size),     # For the mask data
                max_ID, True)
        
        interesting_flag = abs(percentage*100 - 59.26) < 2.0
        print(f"-- Coverage percentage: {percentage*100:.1f} {" ==> INTERESTING DATA" if interesting_flag else ''}")
        if interesting_flag: interesting_cells.append((j * chunk_size, i * chunk_size, percentage*100))     # Append this cells if it is interesting


        horizontal_data_list.append(temp_data)
        horizontal_borders_list.append(temp_borders)

        max_ID = temp_ID
        

    borders_list.append(horizontal_borders_list)
    chunk_data_list.append(horizontal_data_list)



print(f"""
--  Finished single chunk analysis
""")

print("--      list of interesting cells --")
for cell in interesting_cells:
    print(f"({cell[0]}, {cell[1]})  ==>  {cell[2]:.3f}")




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
            if i + 1 < N:
                seams.append(dp.BordersCheck(borders_list[i][j][2], borders_list[i + 1][j][0]))
            if j + 1 < N:
                seams.append(dp.BordersCheck(borders_list[i][j][1], borders_list[i][j + 1][3]))
    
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
else:
    print("===> Calculating the perimeter")
    # If we don't apply the data merging, then we shall find the perimiter by our own
    merged_data["perimeter"] = 4 * merged_data["area"] - 2 * merged_data["adjacent_pairs"]
    merged_data = merged_data.drop("adjacent_pairs", axis = 1)



print("-"*30, "\n")
print("===  RESULTING DATAFRAME ===")
print(merged_data.sort_values("area"))
print("\n", "-"*30)
print(f"Saving data to {data_export_name}")
if not do_random_data:
    merged_data.to_csv(data_export_name)




#
# print("--  Creating histogram --")
#
# fig, axes = plt.subplots(2, 2, figsize=(12, 4))
# # gh.log_hist(axes[0, 0], merged_data["area"], min_x, max_x, "Area", ref_slope=2.05, nbins = log_bins)
# # gh.log_hist(axes[0, 1], merged_data["perimeter"], min_x, max_x, "Perimeter", ref_slope=2.14, nbins = log_bins)
#
#
# min_area, max_area = gh.powerlaw_ccdf(axes[0, 0], merged_data["area"], 90, 0, 0, "Area", discrete=True)
# min_peri, max_peri = gh.powerlaw_ccdf(axes[0, 1], merged_data["perimeter"], 90, 0, 0, "Perimeter", discrete=True)
#
# print(min_area, max_area)
# print(min_peri, max_peri)
#
# gh.lin_hist(axes[1, 0], merged_data["area"], min_area, max_area, "Area", ref_slope=2.05, nbins = lin_bins)
# gh.lin_hist(axes[1, 1], merged_data["perimeter"], min_peri, max_peri, "Perimeter", ref_slope=2.14, nbins = lin_bins)
# plt.tight_layout()
#
# plt.show()
#
# print(f"Saving histogram to {histogram_export_name}")
# if not do_random_data:
#     fig.savefig(histogram_export_name)
