"""Reviewer 2 (point 3): parameters of the Daniocell KA sub-clustering.

The sub-clusters stored in dc_ka.h5ad (obs 'sub') were made in an interactive session whose code was not kept.
This script re-derives the parameters: the 333 cells of Daniocell cluster glia.30 are normalised (10,000 counts
per cell, log1p), highly variable genes are selected, scaled, reduced by PCA, a k-nearest-neighbour graph is
built and Leiden clustering is run over a grid of settings. Each result is compared with the stored
sub-clusters by the adjusted Rand index (ARI). The best setting is then used to write the sub-clusters again.
Outputs: dc_subcluster_parameter_grid.csv, dc_subclusters_rederived.csv
"""
import os, numpy as np, pandas as pd, scanpy as sc
from sklearn.metrics import adjusted_rand_score
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))   # top folder of this code package
DC = os.environ.get("DC_DATA", os.path.join(ROOT, "data", "daniocell"))
OUT = os.environ.get("DC_OUT", os.path.join(ROOT, "revision_out"))
os.makedirs(OUT, exist_ok=True)

K = sc.read_h5ad(os.path.join(DC, "dc_ka.h5ad"))
K.X = K.layers["counts"].copy()
sc.pp.normalize_total(K, target_sum=1e4)
sc.pp.log1p(K)


def subcluster(A, ntop, npc, nn, res):
    B = A.copy()
    sc.pp.highly_variable_genes(B, n_top_genes=ntop)
    B = B[:, B.var.highly_variable].copy()
    sc.pp.scale(B, max_value=10)
    sc.tl.pca(B, n_comps=npc, random_state=0)
    sc.pp.neighbors(B, n_neighbors=nn, n_pcs=npc, random_state=0)
    sc.tl.leiden(B, resolution=res, key_added="l", random_state=0, flavor="igraph", n_iterations=2, directed=False)
    return B.obs.l


rows = []
for ntop in (2000, 3000):
    for npc in (10, 15, 20, 30):
        for nn in (10, 15):
            for res in (0.5, 0.8, 1.0, 1.2):
                lab = subcluster(K, ntop, npc, nn, res)
                rows.append(dict(n_hvg=ntop, n_pcs=npc, n_neighbors=nn, resolution=res, n_clusters=lab.nunique(),
                                 ARI_vs_stored=round(adjusted_rand_score(K.obs["sub"], lab), 3)))
G = pd.DataFrame(rows).sort_values("ARI_vs_stored", ascending=False)
G.to_csv(os.path.join(OUT, "dc_subcluster_parameter_grid.csv"), index=False)
best = G.iloc[0]
print(G.head(5).to_string(index=False))
lab = subcluster(K, int(best.n_hvg), int(best.n_pcs), int(best.n_neighbors), float(best.resolution))
T = pd.DataFrame({"stored_sub": K.obs["sub"].astype(str).values, "rederived": lab.astype(str).values}, index=K.obs_names)
T.to_csv(os.path.join(OUT, "dc_subclusters_rederived.csv"))
print(pd.crosstab(T.stored_sub, T.rederived))
