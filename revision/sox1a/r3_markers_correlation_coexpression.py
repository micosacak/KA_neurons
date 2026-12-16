"""Reviewers 1 and 2: marker ranking without DESeq2, similarity of expression profiles,
cross-stage comparison and single-cell co-expression of the four shared TFs.

(1) Marker ranking (Reviewer 2, point 2): within each stage, KA'' versus KA' cells are compared with the
    Wilcoxon rank-sum test; the effect size is the AUC (probability that a random KA'' cell has a higher
    value than a random KA' cell) and the log2 ratio of mean normalised expression. Genes are ranked across
    stages as in scran's findMarkers (pval.type='any': 'Top' = best rank in any stage). No significance is
    claimed. Output: markers_wilcoxon_auc.csv (Table S2b), markers_vs_deseq2_summary.csv
(2) Profile correlation (Reviewer 2, point 2): Pearson correlation of mean log-normalised expression
    (2,000 highly variable genes of all cells; and all TFs) between KA' and KA'' of the same stage, and
    between KA neurons and every other Leiden cluster with >=30 cells at that stage.
    Output: profile_correlation.csv, profile_correlation_summary.csv
(3) Cross-stage comparison (Reviewer 1, line 170): correlation of KA' at each stage with KA'' at each
    stage. Output: cross_stage_correlation.csv
(4) Co-expression (Reviewer 2, point 6): fraction of cells in which all four (or at least three) of
    gata2a, gata3, tal1 and tal2 are detected. Output: coexpression_four_TFs.csv
"""
import os, numpy as np, pandas as pd, scanpy as sc
from scipy.stats import mannwhitneyu, spearmanr
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # to find r0_common.py
from r0_common import DATA, OUT, STAGES, KA1, KA2, load_ka

K = load_ka()
K.X = K.layers["counts"].copy()
sc.pp.normalize_total(K, target_sum=1e4)
sc.pp.log1p(K)
deseq = pd.read_csv(os.path.join(DATA, "pub", "pseudobulk_DE_all_genes.csv"), index_col=0)
genes = deseq.index.intersection(K.var_names)          # the 7,789 genes tested in the paper

# ---------- (1) marker ranking ----------
per = {}
for st in STAGES:
    S = K[K.obs.stage == st, genes]
    X = S.X.toarray()
    a = X[(S.obs.ka == KA1).values]
    b = X[(S.obs.ka == KA2).values]
    U, p = mannwhitneyu(b, a, axis=0, alternative="two-sided")
    auc = U / (a.shape[0] * b.shape[0])
    m1 = np.expm1(a).mean(0); m2 = np.expm1(b).mean(0)
    lfc = np.log2((m2 + 0.01) / (m1 + 0.01))
    # genes not detected in either subtype at this stage: no difference (AUC 0.5, p = 1)
    per[st] = pd.DataFrame({"AUC": np.nan_to_num(auc, nan=0.5), "log2FC": lfc, "p": np.nan_to_num(p, nan=1.0)},
                           index=genes)
M = pd.DataFrame(index=genes)
for st, d in per.items():
    M[f"AUC_{st}"] = d.AUC.round(3)
    M[f"log2FC_{st}"] = d.log2FC.round(3)
    M[f"rank_{st}"] = d.p.rank(method="min").astype(int)
M["mean_AUC"] = M[[f"AUC_{s}" for s in STAGES]].mean(1).round(3)
M["mean_log2FC"] = M[[f"log2FC_{s}" for s in STAGES]].mean(1).round(3)
M["Top"] = M[[f"rank_{s}" for s in STAGES]].min(1)
M["direction"] = np.where(M.mean_AUC > 0.5, "higher in KA''", "higher in KA'")
M["DESeq2_log2FC"] = deseq.loc[genes, "log2FoldChange"].round(3)
M["DESeq2_padj"] = deseq.loc[genes, "padj"]
M["TF"] = deseq.loc[genes, "TF"]
M = M.sort_values("mean_AUC", key=lambda s: -(s - 0.5).abs())
M.to_csv(os.path.join(OUT, "markers_wilcoxon_auc.csv"))

sig = deseq[(deseq.padj < 0.05) & (deseq.log2FoldChange.abs() > 1)]
rows = []
for direction, sgn in [("KA''", 1), ("KA'", -1)]:
    for n in (50, 100):
        top_w = M[np.sign(M.mean_AUC - 0.5) == sgn].head(n).index
        top_d = sig[np.sign(sig.log2FoldChange) == sgn].sort_values("padj").head(n).index
        rows.append(dict(higher_in=direction, top_n=n, overlap=len(top_w.intersection(top_d))))
summ = pd.DataFrame(rows)
rho = spearmanr(M.mean_log2FC, M.DESeq2_log2FC).correlation
rho_sig = spearmanr(M.loc[sig.index.intersection(M.index), "mean_log2FC"],
                    M.loc[sig.index.intersection(M.index), "DESeq2_log2FC"]).correlation
summ["spearman_mean_log2FC_vs_DESeq2_all_genes"] = round(rho, 3)
summ["spearman_on_DESeq2_significant"] = round(rho_sig, 3)
summ["DESeq2_sig_same_direction_by_AUC"] = int((np.sign(M.loc[sig.index.intersection(M.index), "mean_AUC"] - 0.5)
                                                == np.sign(sig.loc[sig.index.intersection(M.index), "log2FoldChange"])).sum())
summ["n_DESeq2_sig"] = len(sig)
summ.to_csv(os.path.join(OUT, "markers_vs_deseq2_summary.csv"), index=False)
key = ["gata3", "sox1a", "sox1b", "her6", "gata2a", "tal1", "tal2", "foxa2", "nkx2.2a", "nkx2.2b", "id4", "id2b",
       "hes6", "gad1b", "gad2", "slc32a1", "pkd2l1", "pkd1l2a", "sst1.1", "urp1"]
print(summ.to_string(index=False))
print(M.loc[[g for g in key if g in M.index], ["mean_AUC", "mean_log2FC", "Top", "DESeq2_log2FC"]].to_string())

# ---------- (2) profile correlation with other clusters ----------
A = sc.read_h5ad(os.path.join(DATA, "clust.h5ad"))
A.X = A.layers["counts"].copy()
sc.pp.normalize_total(A, target_sum=1e4)
sc.pp.log1p(A)
sc.pp.highly_variable_genes(A, n_top_genes=2000, batch_key="stage")
hvg = A.var_names[A.var.highly_variable]
tfs = K.var_names[K.var.tf.astype(bool)].intersection(A.var_names)
grp = pd.Series("c" + A.obs.leiden.astype(str).values, index=A.obs_names)
grp.loc[K.obs_names] = K.obs.ka.values
A.obs["grp"] = grp.values
# Leiden clusters made up mainly of KA neurons (their few remaining cells are doublets or cells outside
# the final KA set) are not used as 'other' clusters
inK = pd.Series(A.obs_names.isin(K.obs_names), index=A.obs_names)
frac_ka = inK.groupby(A.obs.leiden.astype(str).values).mean()
ka_cl = {"c" + c for c in frac_ka[frac_ka > 0.5].index}
A.obs.loc[A.obs.grp.isin(ka_cl), "grp"] = "KA_cluster_rest"
print("KA clusters excluded from 'other':", sorted(ka_cl))


def means(st, gs):
    S = A[A.obs.stage.astype(str) == st]
    out = {}
    for g, idx in S.obs.groupby("grp").indices.items():
        if len(idx) >= 30:
            out[g] = np.asarray(S[idx][:, gs].X.mean(0)).ravel()
    return pd.DataFrame(out, index=gs)


rows = []
for st in STAGES:
    for setname, gs in [("2000 HVG", hvg), ("TFs", tfs)]:
        D = means(st, gs)
        if KA1 not in D or KA2 not in D:
            continue
        C = D.corr()
        others = [c for c in D.columns if c not in (KA1, KA2, "KA_cluster_rest")]
        for ka in (KA1, KA2):
            for o in others:
                rows.append(dict(stage=st, genes=setname, ka=ka, other=o, r=round(C.loc[ka, o], 3)))
        rows.append(dict(stage=st, genes=setname, ka=KA1, other=KA2, r=round(C.loc[KA1, KA2], 3)))
R = pd.DataFrame(rows)
R.to_csv(os.path.join(OUT, "profile_correlation.csv"), index=False)
sumr = []
for (st, gsn), d in R.groupby(["stage", "genes"]):
    kk = d[(d.ka == KA1) & (d.other == KA2)].r.iloc[0]
    oth = d[d.other != KA2]
    sumr.append(dict(stage=st, genes=gsn, r_KA1_KA2=kk, best_other_r=oth.r.max(),
                     best_other=oth.loc[oth.r.idxmax(), "other"], median_other_r=round(oth.r.median(), 3),
                     n_other_clusters=oth.other.nunique()))
SR = pd.DataFrame(sumr)
SR.to_csv(os.path.join(OUT, "profile_correlation_summary.csv"), index=False)
print(SR.to_string(index=False))

# ---------- (3) cross-stage comparison ----------
hk = K.var_names.intersection(hvg)
rows = []
for gsn, gs in [("2000 HVG", hk), ("TFs", K.var_names[K.var.tf.astype(bool)])]:
    mean = {}
    for (st, ka), idx in K.obs.groupby(["stage", "ka"]).indices.items():
        mean[(ka, st)] = np.asarray(K[idx][:, gs].X.mean(0)).ravel()
    for s1 in STAGES:
        for s2 in STAGES:
            r = np.corrcoef(mean[(KA1, s1)], mean[(KA2, s2)])[0, 1]
            rows.append(dict(genes=gsn, KA1_stage=s1, KA2_stage=s2, r=round(r, 3)))
X = pd.DataFrame(rows)
X.to_csv(os.path.join(OUT, "cross_stage_correlation.csv"), index=False)
for gsn, d in X.groupby("genes"):
    print(gsn); print(d.pivot(index="KA1_stage", columns="KA2_stage", values="r").to_string())

# ---------- (4) co-expression of the four TFs ----------
four = ["gata2a", "gata3", "tal1", "tal2"]
D = pd.DataFrame((K[:, four].layers["counts"] > 0).toarray(), columns=four, index=K.obs_names)
D["n"] = D[four].sum(1)
rows = []
for (st, ka), idx in K.obs.groupby(["stage", "ka"]).indices.items():
    d = D.iloc[idx]
    rows.append(dict(stage=st, subtype=ka, n_cells=len(d), pct_all4=round(100 * (d.n == 4).mean(), 1),
                     pct_atleast3=round(100 * (d.n >= 3).mean(), 1), pct_atleast2=round(100 * (d.n >= 2).mean(), 1),
                     pct_gata3_tal1=round(100 * (d.gata3 & d.tal1).mean(), 1),
                     pct_gata2a_tal2=round(100 * (d.gata2a & d.tal2).mean(), 1),
                     **{f"pct_{g}": round(100 * d[g].mean(), 1) for g in four}))
CO = pd.DataFrame(rows)
CO.to_csv(os.path.join(OUT, "coexpression_four_TFs.csv"), index=False)
print(CO.to_string(index=False))
