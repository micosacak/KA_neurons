"""Reviewer 1: cell-cycle genes in KA neurons.

Scores S-phase and G2/M genes (Tirosh et al., 2016 lists, mapped to zebrafish symbols) in all
sox1a:eGFP cells, and compares KA neurons with the other cells. A cell is called 'cycling' if at
least two of the core proliferation genes (mki67, top2a, pcna, cdk1, ccnb1, mcm2) are detected.
Outputs: cellcycle_summary.csv, cellcycle_cells.csv (per KA cell flag), cellcycle_by_cluster.csv
"""
import os, re, numpy as np, pandas as pd, scanpy as sc
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # to find r0_common.py
from r0_common import DATA, OUT, load_ka

S_GENES = "MCM5 PCNA TYMS FEN1 MCM2 MCM4 RRM1 UNG GINS2 MCM6 CDCA7 DTL PRIM1 UHRF1 CENPU HELLS RFC2 RPA2 NASP RAD51AP1 GMNN WDR76 SLBP CCNE2 UBR7 POLD3 MSH2 ATAD2 RAD51 RRM2 CDC45 CDC6 EXO1 TIPIN DSCC1 BLM CASP8AP2 USP1 CLSPN POLA1 CHAF1B BRIP1 E2F8".split()
G2M_GENES = "HMGB2 CDK1 NUSAP1 UBE2C BIRC5 TPX2 TOP2A NDC80 CKS2 NUF2 CKS1B MKI67 TMPO CENPF TACC3 PIMREG SMC4 CCNB2 CKAP2L CKAP2 AURKB BUB1 KIF11 ANP32E TUBB4B GTSE1 KIF20B HJURP CDCA3 JPT1 CDC20 TTK CDC25C KIF2C RANGAP1 NCAPD2 DLGAP5 CDCA2 CDCA8 ECT2 KIF23 HMMR AURKA PSRC1 ANLN LBR CKAP5 CENPE CTCF NEK2 G2E3 GAS2L3 CBX5 CENPA".split()
CORE = ["mki67", "top2a", "pcna", "cdk1", "ccnb1", "mcm2"]


def to_zf(human, var_names):
    """Zebrafish genes whose symbol equals the human symbol, optionally with an a/b paralogue suffix."""
    vs = pd.Index(var_names)
    out = []
    for h in human:
        pat = re.compile(r"^" + re.escape(h.lower()) + r"(a|b|\.1|\.2)?$")
        out += [v for v in vs if pat.match(v)]
    return sorted(set(out))


A = sc.read_h5ad(os.path.join(DATA, "clust.h5ad"))
A.X = A.layers["counts"].copy()
sc.pp.normalize_total(A, target_sum=1e4)
sc.pp.log1p(A)
s_zf, g2m_zf = to_zf(S_GENES, A.var_names), to_zf(G2M_GENES, A.var_names)
sc.tl.score_genes_cell_cycle(A, s_genes=s_zf, g2m_genes=g2m_zf, random_state=0)
core = [g for g in CORE if g in A.var_names]
ncore = np.asarray((A[:, core].layers["counts"] > 0).sum(1)).ravel()
A.obs["n_core_prolif"] = ncore
A.obs["cycling"] = ncore >= 2

K = load_ka()
ka_lab = pd.Series("other", index=A.obs_names)
ka_lab.loc[K.obs_names] = K.obs["ka"].values
A.obs["group"] = ka_lab.values

rows = []
for grp in ["KA'", "KA''", "other"]:
    for st in ["all", "1dpf", "2dpf", "3dpf", "5dpf"]:
        m = (A.obs.group == grp) & ((A.obs.stage.astype(str) == st) if st != "all" else True)
        o = A.obs[m]
        rows.append(dict(group=grp, stage=st, n_cells=len(o),
                         pct_cycling=round(100 * o.cycling.mean(), 1),
                         pct_mki67=round(100 * float((A[m.values, "mki67"].layers["counts"] > 0).mean()), 1),
                         pct_pcna=round(100 * float((A[m.values, "pcna"].layers["counts"] > 0).mean()), 1),
                         mean_S=round(o.S_score.mean(), 3), mean_G2M=round(o.G2M_score.mean(), 3),
                         pct_phase_S=round(100 * (o.phase == "S").mean(), 1),
                         pct_phase_G2M=round(100 * (o.phase == "G2M").mean(), 1)))
S = pd.DataFrame(rows)
S.to_csv(os.path.join(OUT, "cellcycle_summary.csv"), index=False)
byc = A.obs.groupby("leiden").agg(n=("cycling", "size"), pct_cycling=("cycling", "mean"),
                                   mean_G2M=("G2M_score", "mean")).sort_values("pct_cycling", ascending=False)
byc["pct_cycling"] = (100 * byc.pct_cycling).round(1)
byc.to_csv(os.path.join(OUT, "cellcycle_by_cluster.csv"))
A.obs.loc[K.obs_names, ["stage", "group", "S_score", "G2M_score", "phase", "n_core_prolif", "cycling"]].to_csv(
    os.path.join(OUT, "cellcycle_cells.csv"))
print("S genes used:", len(s_zf), " G2M genes used:", len(g2m_zf), " core:", core)
print(S.to_string(index=False))
print(byc.head(8).to_string())
