"""Build the Daniocell KA object and its sub-clusters (input for 02_replication_DE.py).

Run in the output folder of 01_extract_KA_cells.py (it reads dc_data.mtx, dc_genes.txt and dc_meta.csv):
  python 01b_subcluster_KA_cells.py
Steps:
1. dc.h5ad: clusters glia.30 (KA) and glia.22 (lateral floor plate); X = Daniocell log-normalised values;
   layer 'counts' = expm1(value) x nCount_RNA / 10,000 (rounded), which recovers the stored UMI totals exactly.
2. dc_ka.h5ad: the 333 cells of glia.30, sub-clustered: 10,000 counts per cell, log1p, 2,000 highly variable
   genes, scaling, 15 principal components, 15-nearest-neighbour graph, Leiden resolution 0.8.
   The sub-clustering of the first submission was run interactively; these settings reproduce it with an
   adjusted Rand index of 0.82 (revision/daniocell/r6_daniocell_subcluster_params.py). To use exactly the
   sub-clusters of the paper, keep Daniocell_KA_subclusters_used_in_paper.csv (cell, sub) in this folder:
   its labels are then written to obs 'sub' (the re-derived ones are kept in obs 'sub_rederived').
   Sub-clusters 0, 3 and 4 are KA', 1 and 2 KA''; 5 and 6 are mixed or immature (02_replication_DE.py).
"""
import os, numpy as np, pandas as pd, scipy.sparse as sp, scipy.io, anndata as ad, scanpy as sc
from sklearn.metrics import adjusted_rand_score

X = scipy.io.mmread("dc_data.mtx").tocsr().T.astype(np.float32)        # cells x genes
genes = [g.strip() for g in open("dc_genes.txt")]
meta = pd.read_csv("dc_meta.csv", index_col=0)
A = ad.AnnData(X=X, obs=meta, var=pd.DataFrame(index=genes))
A.var_names_make_unique()
C = X.copy(); C.data = np.expm1(C.data)
C = sp.diags(A.obs["nCount_RNA"].values.astype(float) / 1e4) @ C; C.data = np.round(C.data)
A.layers["counts"] = sp.csr_matrix(C)
A.write("dc.h5ad")
print("dc.h5ad:", A.n_obs, "cells; recovered UMI totals match nCount_RNA:",
      bool(np.allclose(np.asarray(A.layers["counts"].sum(1)).ravel(), A.obs["nCount_RNA"].values, atol=0.5)))

K = A[A.obs["cluster"] == "glia.30"].copy()
B = K.copy(); B.X = B.layers["counts"].copy()
sc.pp.normalize_total(B, target_sum=1e4); sc.pp.log1p(B)
sc.pp.highly_variable_genes(B, n_top_genes=2000)
H = B[:, B.var.highly_variable].copy(); sc.pp.scale(H, max_value=10)
sc.tl.pca(H, n_comps=15, random_state=0)
sc.pp.neighbors(H, n_neighbors=15, n_pcs=15, random_state=0)
sc.tl.leiden(H, resolution=0.8, key_added="sub", random_state=0, flavor="igraph", n_iterations=2, directed=False)
sc.tl.umap(H, random_state=0)
K.obs["sub_rederived"] = H.obs["sub"].astype(str).values
K.obsm["X_umap"] = H.obsm["X_umap"]
if os.path.exists("Daniocell_KA_subclusters_used_in_paper.csv"):
    P = pd.read_csv("Daniocell_KA_subclusters_used_in_paper.csv", index_col=0)
    K.obs["sub"] = P.loc[K.obs_names, "sub"].astype(str).values
    print("using the sub-clusters of the paper; adjusted Rand index with the re-derived ones:",
          round(adjusted_rand_score(K.obs["sub"], K.obs["sub_rederived"]), 3))
else:
    K.obs["sub"] = K.obs["sub_rederived"]
    print("Daniocell_KA_subclusters_used_in_paper.csv not found: using the re-derived sub-clusters")
K.write("dc_ka.h5ad")
print("dc_ka.h5ad:", K.n_obs, "cells;", K.obs["sub"].value_counts().sort_index().to_dict())
