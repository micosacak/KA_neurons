"""UMAP of the 3,003 KA neurons used for display (Fig. 1).

Input (working folder): clust.h5ad (script 02) and pub/ka_clean.h5ad (script 04).
Output: pub/ka_clean_umap.h5ad (the KA cells with the neighbourhood graph and the KA UMAP).

The neighbourhood graph is that of the clustering of all cells (script 02: 15 nearest neighbours on
30 principal components), restricted to the KA cells. The 2D layout of the paper was computed
interactively and its exact settings were not kept. With KA_umap_used_in_paper.csv in the working
folder, this script uses exactly the coordinates of the paper. Without it, the layout is computed
again with sc.tl.umap (random seed 0); it shows the same cells and groups, but the picture will look
different.
"""
import os, warnings
import numpy as np, pandas as pd, scanpy as sc
warnings.filterwarnings("ignore")

C = sc.read("clust.h5ad")
K = sc.read("pub/ka_clean.h5ad")
Cs = C[K.obs_names].copy()

K.obsm["X_pca"] = Cs.obsm["X_pca"]
K.obsp["connectivities"] = Cs.obsp["connectivities"]
K.obsp["distances"] = Cs.obsp["distances"]
K.uns["neighbors"] = Cs.uns["neighbors"]

if os.path.exists("KA_umap_used_in_paper.csv"):
    U = pd.read_csv("KA_umap_used_in_paper.csv", index_col=0)
    missing = K.obs_names.difference(U.index)
    if len(missing):
        raise SystemExit(f"{len(missing)} KA cells are not in KA_umap_used_in_paper.csv")
    K.obsm["X_umap"] = U.loc[K.obs_names, ["UMAP1", "UMAP2"]].to_numpy()
    print("KA UMAP: coordinates of the paper (KA_umap_used_in_paper.csv)")
else:
    sc.tl.umap(K, random_state=0)
    print("KA UMAP: computed again; the layout differs from the paper")

K.write("pub/ka_clean_umap.h5ad")
print("written pub/ka_clean_umap.h5ad:", K.n_obs, "cells")
