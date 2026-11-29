import matplotlib.pyplot as plt         # Only needed to excecute tests

import numpy as np
import pandas as pd
from collections import defaultdict     # Important for the union find algorithm
import cc3d                             # Library for 4-neighbour components



#-------------------------------------------------------------------------------------------------------------------------------------------------------
def ConnectedComponents(pairs):
    """ Using the union-find algorithm, this functions takes a set of general tuples
    and returns a list of general tuples with all the related elements """

    parent = {}
    
    def find(x):
        if parent[x] != x:
            parent[x] = find(parent[x])
        return parent[x]

    def union(x, y):
        px, py = find(x), find(y)
        if px != py:
            parent[px] = py

    for t in pairs:
        if not t: continue
        first = t[0]
        if first not in parent: parent[first] = first
        for x in t[1:]:
            if x not in parent: parent[x] = x
            union(first, x)

    groups = defaultdict(list)
    for x in parent:
        groups[find(x)].append(x)
        
    # Sort for deterministic output (optional)
    return [tuple(sorted(g)) for g in groups.values()]

#-------------------------------------------------------------------------------------------------------------------------------------------------------



#-------------------------------------------------------------------------------------------------------------------------------------------------------
def CalculateAdjacentPairs(matrix, ID):
    """ Finds the perimeter of a cluster """
    matrix = matrix == ID                   # Mask all data other than the ID

    horizontal = np.sum(matrix[:, :-1] * matrix[:, 1:])
    vertical = np.sum(matrix[:-1, :] * matrix[1:, :])

    return horizontal + vertical

#-------------------------------------------------------------------------------------------------------------------------------------------------------



#-------------------------------------------------------------------------------------------------------------------------------------------------------
def CreateChunk(data, initial_cord, chunk_size):
    """ This functions takes a 2D numpy array and returns 
        -> A 2D numpy array of the respective chunk of interest
    """
    return data[initial_cord[0]:initial_cord[0]+chunk_size, initial_cord[1]:initial_cord[1]+chunk_size]
#-------------------------------------------------------------------------------------------------------------------------------------------------------



#-------------------------------------------------------------------------------------------------------------------------------------------------------
def CreateChunkData(labels):
    """ Takes the labels of a chunk and returns a dataframe with area and adjacent pairs per cluster """
    n = int(labels.max())

    area = np.bincount(labels.ravel(), minlength=n + 1)[1:]

    # Each pair counted once: right and down neighbours
    h = (labels[:, 1:] == labels[:, :-1]) & (labels[:, 1:] != 0)
    v = (labels[1:, :] == labels[:-1, :]) & (labels[1:, :] != 0)
    adjacent_pairs = (np.bincount(labels[:, 1:][h], minlength=n + 1)
                      + np.bincount(labels[1:, :][v], minlength=n + 1))[1:]

    return pd.DataFrame({
        "ID": np.arange(1, n + 1, dtype=np.uint32),
        "area": area.astype(np.uint32),
        "adjacent_pairs": adjacent_pairs.astype(np.uint32),
    }).set_index("ID")
#-------------------------------------------------------------------------------------------------------------------------------------------------------



#-------------------------------------------------------------------------------------------------------------------------------------------------------
def ExtractBorders(labels):
    """ Extracts the borders of the clustered data: top, right, bottom, left """
    return np.array([np.array(labels[0, :]), np.array(labels[:, -1]), np.array(labels[-1, :]), np.array(labels[:, 0])])
#-------------------------------------------------------------------------------------------------------------------------------------------------------



#-------------------------------------------------------------------------------------------------------------------------------------------------------
def BordersCheck(border1, border2):
    """ Takes 2 aligned borders (numpy arrays) and returns an array with rows (id_a, id_b, n_contacts) """
    mask = (border1 != 0) & (border2 != 0)

    pairs = np.stack((border1[mask], border2[mask]), axis=1).astype(np.uint32)
    uniq, counts = np.unique(pairs, axis=0, return_counts=True)

    return np.column_stack((uniq, counts))          
#-------------------------------------------------------------------------------------------------------------------------------------------------------



#-------------------------------------------------------------------------------------------------------------------------------------------------------
def MergeBordersData(chunk_data, merges, seams, grid=None, row_block=1024):
    """ Merges clusters according to the border relations and adds the seam contacts.

        INPUTS:
        -> chunk_data: DataFrame (index = global ID) with columns area and adjacent_pairs
        -> merges: iterable of groups (output of ConnectedComponents), each a group of related IDs
        -> seams: N x 3 array with rows (id_a, id_b, n_contacts)
        -> grid: optional 2D label array, relabeled IN PLACE (for visualization)

        RETURNS: DataFrame with one row per final cluster: area, adjacent_pairs, perimeter
    """
    ids  = chunk_data.index.to_numpy()
    area = chunk_data["area"].to_numpy()
    adj  = chunk_data["adjacent_pairs"].to_numpy()

    # Lookup table: lut[old_id] = final_id (replaces the Python dict)
    max_id = int(ids.max()) if len(ids) else 0
    if len(seams) > 0:
        max_id = max(max_id, int(seams[:, :2].max()))
    lut_dtype = np.uint32 if max_id < 2**32 else np.int64
    lut = np.arange(max_id + 1, dtype=lut_dtype)
    for g in merges:
        g = np.asarray(tuple(g), dtype=np.int64)
        lut[g] = g.max()

    # Group pieces by final cluster using integer positions
    uniq, inv = np.unique(lut[ids], return_inverse=True)
    n_final = len(uniq)
    area_f = np.bincount(inv, weights=area, minlength=n_final)
    adj_f  = np.bincount(inv, weights=adj,  minlength=n_final)
    del inv

    # Seam contacts: add to the final cluster of id_a
    if len(seams) > 0:
        s_idx = np.searchsorted(uniq, lut[seams[:, 0]])
        adj_f += np.bincount(s_idx, weights=seams[:, 2], minlength=n_final)

    area_f = area_f.astype(np.int64)
    adj_f  = adj_f.astype(np.int64)



    # TODO: this may be broken
    # Relabel the 2D grid in place, block by block (no grid-sized temporaries)
    if grid is not None:
        for r in range(0, grid.shape[0], row_block):
            grid[r:r + row_block] = lut[grid[r:r + row_block]]



    return pd.DataFrame(
        {"area": area_f,
         "adjacent_pairs": adj_f,
         "perimeter": 4 * area_f - 2 * adj_f},
        index=pd.Index(uniq.astype(np.int64), name="ID"),
    )
#-------------------------------------------------------------------------------------------------------------------------------------------------------



#_______________________________________________________________________________________________________________________________________________________
#-------------------------------------------------------------------------------------------------------------------------------------------------------
def ChunkAnalysis(chunk, max_ID, save_map = False):
    """ This function will take a chunk 2D numpy array, and process it. 
        
        INPUTS:
        -> chunk: the binary 2D numpy array
        -> max_ID: the current max ID of the clusters, so every chunk has different IDs

        RETURNS:
        -> A Pandas dataframe with the geometrical data
        -> A list of lists of lists of the borders of the chunk (top, right, bottom, left)
        -> The max_ID of the cluster for the given chunk
    """

    # This borders list has indexes up, right, down, left
    borders_list = list()                               # I will initialize a list of borders for each one of the chunks divisions. 
    chunks_data_list = list()                           # List with the dicts of each chunk's clusters parameters

    #   ------  MAIN FUNCTION
    # Analyse the clusters
    labels = cc3d.connected_components(chunk, connectivity=4)

    chunk_data = CreateChunkData(labels)            # local labels
    chunk_data.index = chunk_data.index + max_ID    # shift to global IDs

    labels = labels.astype(np.int64)                # Big integers to avoid overflow
    labels[labels != 0] += max_ID

    max_ID += len(chunk_data)                       # running total of clusters

    borders = ExtractBorders(labels)

    if save_map:
        chunk[:, :] = labels

    return chunk_data, borders, max_ID
#_______________________________________________________________________________________________________________________________________________________
#-------------------------------------------------------------------------------------------------------------------------------------------------------
            





# ==========================
#   MAIN TEST EXECUTION
# ==========================

if __name__ == "__main__":

    N = 2
    chunk_size = 5

    original_data = np.zeros([N * chunk_size, N * chunk_size])


    p = 0.592746                                        
    p = 0.50                                        

    
    chunk_data_list = list()
    borders_list = list()
    max_ID = 0

    rng = np.random.default_rng(67)

    for i in range(N):

        horizontal_borders_list = list()
        horizontal_data_list = list()

        for j in range(N):
            print("cell: ", i, j)
            data = (rng.random((chunk_size, chunk_size)) < p).astype(np.uint32)

            temp_data, temp_borders, temp_ID = ChunkAnalysis(data, max_ID, True)
            horizontal_data_list.append(temp_data)
            horizontal_borders_list.append(temp_borders)

            max_ID = temp_ID

            original_data[i*chunk_size:(i+1)*chunk_size, j*chunk_size:(j+1)*chunk_size] = data
        
        borders_list.append(horizontal_borders_list)
        chunk_data_list.append(horizontal_data_list)
   
    matches_list = list()

    
    # Create all the needed borders
    seams = []
    for i in range(N):
        for j in range(N):
            # For any strange reason, this was flipped
            seams.append(BordersCheck(borders_list[i][j][2], borders_list[(i + 1) % N][j][0]))
            seams.append(BordersCheck(borders_list[i][j][1], borders_list[i][(j + 1) % N][3]))
    
    seams = np.concatenate(seams)

    pairs = [tuple(p) for p in np.unique(seams[:, :2], axis=0).tolist()]
    matches_list = ConnectedComponents(pairs)                            # Merge all the data of all the borders

    # Merge the chunks dataframes
    flat_data = [df for row in chunk_data_list for df in row]
    merged_data = pd.concat(flat_data, ignore_index=False)
    del flat_data


    print(matches_list)
    plt.imshow(original_data)
    plt.show()

    print("-"*30, "\n")
    print("DATAFRAME BEFORE")
    print(merged_data)
    print("\n", "-"*30)

    # Change the data according to the borders data
    print("MERGIN DATA")
    merged_data = MergeBordersData(merged_data, matches_list, seams, original_data)

    print("-"*30, "\n")
    print("DATAFRAME AFTER")
    print(merged_data)
    print("\n", "-"*30)
    
    merged_data = merged_data.drop("adjacent_pairs", axis = 1)
    

    plt.imshow(original_data)
    plt.show()
