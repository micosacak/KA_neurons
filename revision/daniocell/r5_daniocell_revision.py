"""Reviewer 2 (points 3, 4 and 5): Daniocell analyses for the revision.

Inputs (set DC_DATA to the folder that holds them):
  dc_ka.h5ad        Daniocell KA cluster glia.30 (333 cells), layer 'counts', obs 'hpf' and 'sub' (sub-clusters)
  early_le24.h5ad   Daniocell spinal cord cells up to 24 hpf, obs 'cluster' and 'hpf'
  pseudobulk_DE_all_genes.csv  (sox1a:eGFP results, Table S2) in SOX_PUB
(1) Sub-cluster composition and the rule used to assign sub-clusters (point 3).
(2) Assignment with the neuropeptide genes only (point 4): (a) at the sub-cluster level, KA' if sst1.1 is
    detected in >=50% and urp1/urp2 in <=10% of cells, KA'' if urp1 or urp2 in >=50% and sst1.1 in <=10%;
    (b) at the cell level, KA' = sst1.1 detected and neither urp1 nor urp2, KA'' = urp1 or urp2 detected and
    no sst1.1. The stage-paired pseudobulk DESeq2 is repeated with the cell-level labels.
(3) Number of metacells per subtype and developmental window (point 3).
(4) Precursors without selection for TF expression (point 5): all pMN-marker-positive (olig2+, no LFP marker)
    and LFP-marker-positive (nkx2.2a, nkx2.2b, nkx2.9 or foxa2+, no olig2) cells up to 24 hpf, excluding vsx1/vsx2+
    and sim1a+ cells; also excluding the KA cluster, medial floor plate (glia.15) and hindbrain motor neurons
    (glia.11). Two-sided Fisher's exact test.
Outputs in DC_OUT: dc_subcluster_markers.csv, dc_assignment_neuropeptides.csv, dc_deseq_neuropeptide_cells.csv,
  dc_deseq_neuropeptide_keygenes.csv, dc_metacells.csv, precursors_no_TF_selection.csv
"""
import os, warnings, numpy as np, pandas as pd, scanpy as sc
from scipy.stats import fisher_exact, spearmanr
warnings.filterwarnings("ignore")
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))   # top folder of this code package
DC = os.environ.get("DC_DATA", os.path.join(ROOT, "data", "daniocell"))
SOX_PUB = os.environ.get("SOX_PUB", os.path.join(ROOT, "data", "sox1a", "pub"))
OUT = os.environ.get("DC_OUT", os.path.join(ROOT, "revision_out"))
os.makedirs(OUT, exist_ok=True)

K = sc.read_h5ad(os.path.join(DC, "dc_ka.h5ad"))
C = K.layers["counts"]
det = lambda g: np.asarray((C[:, K.var_names.get_loc(g)] > 0).todense()).ravel()
G = ["sst1.1", "urp1", "urp2", "foxa2", "nkx2.2a", "nkx2.2b", "pkd2l1", "gad1b", "elavl3", "sox2"]
D = pd.DataFrame({g: det(g) for g in G}, index=K.obs_names)
D["sub"] = K.obs["sub"].astype(str).values
S = (100 * D.groupby("sub")[G].mean()).round(1)
S["n_cells"] = D.groupby("sub").size()
S["median_hpf"] = K.obs.groupby(K.obs["sub"].astype(str).values).hpf.median()
published = {"0": "KA'", "3": "KA'", "4": "KA'", "1": "KA''", "2": "KA''"}
S["published_label"] = [published.get(s, "unassigned") for s in S.index]


def rule(r):
    uu = max(r["urp1"], r["urp2"])
    if r["sst1.1"] >= 50 and uu <= 10:
        return "KA'"
    if uu >= 50 and r["sst1.1"] <= 10:
        return "KA''"
    return "unassigned"


S["neuropeptide_rule"] = S.apply(rule, axis=1)
S.to_csv(os.path.join(OUT, "dc_subcluster_markers.csv"))
print(S.to_string())

# cell-level neuropeptide assignment
urp = D.urp1 | D.urp2
cell = np.where(D["sst1.1"] & ~urp, "KA'", np.where(urp & ~D["sst1.1"], "KA''", "unassigned"))
K.obs["ka_np"] = cell
K.obs["ka_pub"] = [published.get(s, "unassigned") for s in D["sub"]]
X = pd.crosstab(K.obs.ka_pub, K.obs.ka_np)
X.to_csv(os.path.join(OUT, "dc_assignment_neuropeptides.csv"))
print(X)

# stage-paired pseudobulk with the cell-level labels (same model as in the paper)
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
Kc = K[K.obs.ka_np != "unassigned"].copy()
Kc.obs["bin"] = pd.cut(Kc.obs.hpf, [0, 34, 58, 200], labels=["w1", "w2", "w3"]).astype(str)
grp = Kc.obs.bin + "|" + Kc.obs.ka_np
PB = pd.DataFrame({g: np.asarray(Kc.layers["counts"][(grp == g).values].sum(0)).ravel() for g in sorted(grp.unique())},
                  index=Kc.var_names).T
meta = pd.DataFrame({"bin": [i.split("|")[0] for i in PB.index],
                     "ka": ["KA2" if i.endswith("''") else "KA1" for i in PB.index]}, index=PB.index)
pct = lambda k: np.asarray((Kc.layers["counts"][(Kc.obs.ka_np == k).values] > 0).mean(0)).ravel()
p1, p2 = pct("KA'"), pct("KA''")
keep = (p1 >= 0.05) | (p2 >= 0.05)
dds = DeseqDataSet(counts=PB.loc[:, keep].astype(int), metadata=meta, design="~bin + ka", quiet=True)
dds.deseq2()
st = DeseqStats(dds, contrast=["ka", "KA2", "KA1"], quiet=True)
st.summary()
R = st.results_df
R["pct_KA1"] = (100 * p1[keep]).round(1); R["pct_KA2"] = (100 * p2[keep]).round(1)
R.to_csv(os.path.join(OUT, "dc_deseq_neuropeptide_cells.csv"))
old = pd.read_csv(os.path.join(DC, "daniocell_pseudobulk.csv"), index_col=0)
key = ["foxa2", "nkx2.2a", "nkx2.2b", "foxp2", "gata3", "her6", "sox1a", "gata2a", "tal1", "tal2", "id4", "gad1b", "pkd2l1"]
T = pd.DataFrame({"published_LFC": old.log2FoldChange.reindex(key), "published_padj": old.padj.reindex(key),
                  "neuropeptide_cells_LFC": R.log2FoldChange.reindex(key), "neuropeptide_cells_padj": R.padj.reindex(key),
                  "pct_KA1": R.pct_KA1.reindex(key), "pct_KA2": R.pct_KA2.reindex(key)}).round(4)
T.to_csv(os.path.join(OUT, "dc_deseq_neuropeptide_keygenes.csv"))
sox = pd.read_csv(os.path.join(SOX_PUB, "pseudobulk_DE_all_genes.csv"), index_col=0)
sig = sox[(sox.TF) & (sox.padj < 0.05) & (sox.log2FoldChange.abs() > 1)].index.intersection(R.index)
same = int((np.sign(sox.loc[sig, "log2FoldChange"]) == np.sign(R.loc[sig, "log2FoldChange"])).sum())
print("cells used:", pd.crosstab(Kc.obs.bin, Kc.obs.ka_np).to_dict())
print(T.to_string())
print(f"TFs different in sox1a:eGFP and detected here: {len(sig)}, same direction: {same}, Spearman r = "
      f"{spearmanr(sox.loc[sig, 'log2FoldChange'], R.loc[sig, 'log2FoldChange']).correlation:.2f}")

# metacells per group in the published replication (about three cells per metacell)
L = K[K.obs.ka_pub != "unassigned"]
bins = pd.cut(L.obs.hpf, [0, 34, 58, 200], labels=["18-34 hpf", "36-58 hpf", "60-120 hpf"]).astype(str)
M = pd.crosstab(bins, L.obs.ka_pub)
M3 = (M // 3).clip(lower=2)   # k-means metacells of about three cells per window, as in 03_replication_covariation.py
MC = pd.concat({"cells": M, "metacells": M3}, axis=1)
MC.to_csv(os.path.join(OUT, "dc_metacells.csv"))
print(MC)

# precursors without selection for TF expression
E = sc.read_h5ad(os.path.join(DC, "early", "early_le24.h5ad"))
P = {g: np.asarray(E[:, g].X.todense()).ravel() > 0 for g in
     ["olig2", "nkx2.2a", "nkx2.2b", "nkx2.9", "foxa2", "gata3", "gata2a", "tal1", "tal2", "vsx1", "vsx2", "sim1a"]}
lfp = P["nkx2.2a"] | P["nkx2.2b"] | P["nkx2.9"] | P["foxa2"]
base = ~(P["vsx1"] | P["vsx2"]) & ~P["sim1a"]
cl = E.obs.cluster.astype(str).values
defs = {"no TF selection": base,
        "no TF selection, without KA cluster, medial floor plate and hindbrain motor neurons":
            base & ~np.isin(cl, ["glia.30", "glia.15", "glia.11"])}
rows = []
for name, b in defs.items():
    m1 = P["olig2"] & ~lfp & b
    m2 = lfp & ~P["olig2"] & b
    for g in ["gata3", "tal1", "gata2a", "tal2"]:
        a, n1, c, n2 = int(P[g][m1].sum()), int(m1.sum()), int(P[g][m2].sum()), int(m2.sum())
        OR, p = fisher_exact([[a, n1 - a], [c, n2 - c]])
        rows.append(dict(definition=name, gene=g, pMN_marker_positive=f"{100*a/n1:.0f}% ({a}/{n1})",
                         LFP_marker_positive=f"{100*c/n2:.0f}% ({c}/{n2})", odds_ratio=round(OR, 2), fisher_p=f"{p:.1e}"))
PR = pd.DataFrame(rows)
PR.to_csv(os.path.join(OUT, "precursors_no_TF_selection.csv"), index=False)
pd.set_option("display.width", 250)
print(PR.to_string(index=False))
