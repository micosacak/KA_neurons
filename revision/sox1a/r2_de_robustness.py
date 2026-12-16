"""Reviewers 1 and 2: robustness of the stage-paired pseudobulk comparison.

Runs the same DESeq2 model as in the paper (design ~stage + ka) on
  (a) all 3,003 KA neurons (re-run with the installed PyDESeq2 version),
  (b) without the 1 dpf cells, i.e. only Leiden clusters 5+10 (KA') and 14+24 (KA''),
  (c) without cells flagged as cycling by r1_cell_cycle.py,
and compares the log2 fold changes with the published Table S2.
Outputs: deseq_full.csv, deseq_no1dpf.csv, deseq_nocycling.csv, de_robustness_summary.csv,
         de_robustness_keygenes.csv
"""
import os, numpy as np, pandas as pd
from scipy.stats import spearmanr, pearsonr
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # to find r0_common.py
from r0_common import DATA, OUT, load_ka, deseq_stage_paired

K = load_ka()
pub = pd.read_csv(os.path.join(DATA, "pub", "pseudobulk_DE_all_genes.csv"), index_col=0)
runs = {"full": K, "no1dpf": K[K.obs.stage != "1dpf"].copy()}
cc = os.path.join(OUT, "cellcycle_cells.csv")
if os.path.exists(cc):
    cyc = pd.read_csv(cc, index_col=0)["cycling"]
    runs["nocycling"] = K[~cyc.reindex(K.obs_names).fillna(False).values.astype(bool)].copy()
res = {k: deseq_stage_paired(v, label=k) for k, v in runs.items()}


def sig(R):
    return R[(R.padj < 0.05) & (R.log2FoldChange.abs() > 1)]


rows = []
psig = sig(pub)
for k, R in res.items():
    g = pub.index.intersection(R.index)
    s = sig(R)
    both = psig.index.intersection(s.index)
    same = (np.sign(psig.loc[both, "log2FoldChange"]) == np.sign(s.loc[both, "log2FoldChange"])).sum()
    gs = psig.index.intersection(R.index)
    rows.append(dict(run=k, n_cells=runs[k].n_obs, genes_tested=len(R), sig_genes=len(s),
                     sig_up_KA2=int((s.log2FoldChange > 0).sum()), sig_up_KA1=int((s.log2FoldChange < 0).sum()),
                     published_sig_also_sig=f"{len(both)}/{len(psig)}", same_direction=int(same),
                     pearson_LFC_all=round(pearsonr(pub.loc[g, "log2FoldChange"], R.loc[g, "log2FoldChange"])[0], 3),
                     spearman_LFC_published_sig=round(spearmanr(pub.loc[gs, "log2FoldChange"], R.loc[gs, "log2FoldChange"]).correlation, 3)))
S = pd.DataFrame(rows)
S.to_csv(os.path.join(OUT, "de_robustness_summary.csv"), index=False)
key = ["gata3", "sox1a", "sox1b", "gata2a", "tal1", "tal2", "nkx6.1", "insm1a", "foxa2", "nkx2.2a", "nkx2.2b",
       "foxp2", "sox13", "her6", "id4", "id2b", "hes6", "zbtb16b", "gad1b", "gad2", "slc32a1", "pkd2l1",
       "pkd1l2a", "sst1.1", "urp1", "urp2"]
T = pd.DataFrame({"published_LFC": pub["log2FoldChange"], "published_padj": pub["padj"]}).reindex(key)
for k, R in res.items():
    T[f"{k}_LFC"] = R["log2FoldChange"].reindex(key)
    T[f"{k}_padj"] = R["padj"].reindex(key)
T.round(4).to_csv(os.path.join(OUT, "de_robustness_keygenes.csv"))
pd.set_option("display.width", 250)
print(S.to_string(index=False))
print(T.round(3).to_string())
