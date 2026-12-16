"""Shared helpers for the revision analyses (sox1a:eGFP KA neurons).

Inputs (set KA_DATA to the folder that holds them):
  ka_clean.h5ad   3,003 KA neurons used in the paper (layer 'counts', obs 'stage' and 'ka', var 'tf')
  clust.h5ad      all 21,426 cells after quality control (layer 'counts', obs 'stage' and 'leiden')
Outputs are written to KA_OUT (default: revision_out).
"""
import os, re, warnings
import numpy as np, pandas as pd, scanpy as sc
warnings.filterwarnings("ignore")

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))   # top folder of this code package
DATA = os.environ.get("KA_DATA", os.path.join(ROOT, "data", "sox1a"))
OUT = os.environ.get("KA_OUT", os.path.join(ROOT, "revision_out"))
os.makedirs(OUT, exist_ok=True)
STAGES = ["1dpf", "2dpf", "3dpf", "5dpf"]
KA1, KA2 = "KA'", "KA''"


def load_ka():
    f = os.path.join(DATA, "ka_clean.h5ad")
    if not os.path.exists(f):
        f = os.path.join(DATA, "pub", "ka_clean.h5ad")
    K = sc.read_h5ad(f)
    K.obs["stage"] = K.obs["stage"].astype(str)
    K.obs["ka"] = K.obs["ka"].astype(str)
    return K


def pseudobulk(K, by=("stage", "ka")):
    """Sum raw counts per group; returns DataFrame groups x genes and the group labels."""
    C = K.layers["counts"]
    g = K.obs[list(by)].astype(str).agg("|".join, axis=1)
    PB = pd.DataFrame({k: np.asarray(C[(g == k).values].sum(0)).ravel() for k in sorted(g.unique())},
                      index=K.var_names).T
    return PB


def frac_expr(K, mask):
    C = K.layers["counts"]
    return np.asarray((C[mask] > 0).mean(0)).ravel()


def deseq_stage_paired(K, label="run"):
    """Same model as in the paper: pseudobulk per stage and subtype, design ~stage + ka,
    genes detected in >=5% of cells of either subtype, mitochondrial/haemoglobin genes excluded."""
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    PB = pseudobulk(K)
    meta = pd.DataFrame({"stage": [i.split("|")[0] for i in PB.index],
                         "ka": ["KA2" if i.endswith("''") else "KA1" for i in PB.index]}, index=PB.index)
    p1 = frac_expr(K, (K.obs.ka == KA1).values)
    p2 = frac_expr(K, (K.obs.ka == KA2).values)
    keep = ((p1 >= 0.05) | (p2 >= 0.05)) & ~K.var_names.str.match(r"^(hb[ab]|hbe|mt-)")
    dds = DeseqDataSet(counts=PB.loc[:, keep].astype(int), metadata=meta, design="~stage + ka", quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["ka", "KA2", "KA1"], quiet=True)
    st.summary()
    R = st.results_df.copy()
    R["pct_KA1"] = (100 * p1[keep]).round(1)
    R["pct_KA2"] = (100 * p2[keep]).round(1)
    if "tf" in K.var:
        R["TF"] = K.var["tf"][keep].values
    R.to_csv(os.path.join(OUT, f"deseq_{label}.csv"))
    return R
