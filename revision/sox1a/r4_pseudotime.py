"""Reviewer 1 (line 144): pseudotime within each KA subtype.

For each subtype separately: 2,000 highly variable genes, 30 principal components, 15-nearest-neighbour graph,
diffusion map and diffusion pseudotime (DPT; Haghverdi et al., 2016). The root is the 1 dpf cell with the lowest
maturation score (mean log-normalised expression of gad1b, pkd2l1, sv2a and slc32a1). The cells are then
split into ten pseudotime bins of equal size, and the fraction of cells expressing each shared TF is computed
per bin. Because each stage was sequenced as one library, pseudotime is expected to follow stage; the analysis
describes expression along maturation within each subtype, not lineage relationships.
Outputs: pseudotime_cells.csv, pseudotime_TF_bins.csv, pseudotime_stage_correlation.csv
"""
import os, numpy as np, pandas as pd, scanpy as sc
from scipy.stats import spearmanr
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # to find r0_common.py
from r0_common import OUT, STAGES, KA1, KA2, load_ka

GENES = ["gata3", "tal1", "gata2a", "tal2", "sox1a", "sox1b", "id4", "her6", "foxa2", "nkx2.2a"]
MAT = ["gad1b", "pkd2l1", "sv2a", "slc32a1"]
K = load_ka()
K.X = K.layers["counts"].copy()
sc.pp.normalize_total(K, target_sum=1e4)
sc.pp.log1p(K)
cells, bins, cors = [], [], []
for ka in (KA1, KA2):
    S = K[K.obs.ka == ka].copy()
    sc.pp.highly_variable_genes(S, n_top_genes=2000)
    H = S[:, S.var.highly_variable].copy()
    sc.pp.scale(H, max_value=10)
    sc.tl.pca(H, n_comps=30, random_state=0)
    sc.pp.neighbors(H, n_neighbors=15, n_pcs=30, random_state=0)
    sc.tl.diffmap(H)
    mat = np.asarray(S[:, MAT].X.mean(1)).ravel()
    early = np.where(S.obs.stage.values == "1dpf")[0]
    H.uns["iroot"] = int(early[np.argmin(mat[early])])
    sc.tl.dpt(H)
    pt = H.obs.dpt_pseudotime.values
    stage_num = S.obs.stage.map({"1dpf": 1, "2dpf": 2, "3dpf": 3, "5dpf": 5}).astype(float).values
    cors.append(dict(subtype=ka, n_cells=S.n_obs, spearman_pseudotime_stage=round(spearmanr(pt, stage_num).correlation, 3),
                     spearman_pseudotime_maturation=round(spearmanr(pt, mat).correlation, 3)))
    q = pd.qcut(pd.Series(pt).rank(method="first"), 10, labels=False).values
    E = pd.DataFrame((S[:, GENES].layers["counts"] > 0).toarray(), columns=GENES)
    E["bin"] = q
    E["stage"] = S.obs.stage.values
    for b, d in E.groupby("bin"):
        row = dict(subtype=ka, bin=int(b) + 1, n_cells=len(d),
                   main_stage=d.stage.value_counts().idxmax(), pct_main_stage=round(100 * d.stage.value_counts(normalize=True).max(), 1))
        row.update({f"pct_{g}": round(100 * d[g].mean(), 1) for g in GENES})
        bins.append(row)
    cells.append(pd.DataFrame({"subtype": ka, "stage": S.obs.stage.values, "pseudotime": pt, "maturation": mat},
                              index=S.obs_names))
pd.concat(cells).to_csv(os.path.join(OUT, "pseudotime_cells.csv"))
B = pd.DataFrame(bins); B.to_csv(os.path.join(OUT, "pseudotime_TF_bins.csv"), index=False)
C = pd.DataFrame(cors); C.to_csv(os.path.join(OUT, "pseudotime_stage_correlation.csv"), index=False)
pd.set_option("display.width", 250)
print(C.to_string(index=False)); print(B.to_string(index=False))
