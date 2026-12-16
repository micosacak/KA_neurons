"""Reviewer 1 (DE results): GO enrichment of the genes that differ between KA' and KA'', and the numbers for a
dot plot of the top genes.

GO: Gene Ontology biological-process annotations of zebrafish protein-coding genes from Ensembl BioMart
(Ensembl 116, dataset drerio_gene_ensembl; attributes external_gene_name, go_id, name_1006, namespace_1003;
direct annotations, not propagated to parent terms), given as GO_TSV. Genes higher in KA'' or in KA'
(stage-paired pseudobulk DESeq2, padj < 0.05 and |log2FC| > 1; Table S2) are tested against all genes tested in
the paper (the background) with a one-sided Fisher's exact test, for terms with >= 5 annotated background genes;
P values are adjusted by Benjamini-Hochberg.
Dot plot: for the 15 genes with the lowest padj in each direction (without sst1.1, urp1 and urp2, which were
used to assign the subtypes), the fraction of cells with >= 1 count and the
mean log-normalised expression, per subtype and stage.
Outputs: GO_enrichment_BP.csv, dotplot_top_genes.csv
"""
import os, numpy as np, pandas as pd, scanpy as sc
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # to find r0_common.py
from r0_common import DATA, OUT, STAGES, KA1, KA2, load_ka

GO_TSV = os.environ.get("GO_TSV", os.path.join(os.path.dirname(OUT), "revision_data", "drerio_GO_ensembl.tsv"))
de = pd.read_csv(os.path.join(DATA, "pub", "pseudobulk_DE_all_genes.csv"), index_col=0)
go = pd.read_csv(GO_TSV, sep="\t").dropna()
go = go[go.namespace_1003 == "biological_process"]
bg = set(de.index) & set(go.external_gene_name)
go = go[go.external_gene_name.isin(bg)].drop_duplicates(["external_gene_name", "go_id"])
terms = go.groupby(["go_id", "name_1006"]).external_gene_name.apply(set)
terms = terms[terms.apply(len) >= 5]
sig = de[(de.padj < 0.05) & (de.log2FoldChange.abs() > 1)]
rows = []
for label, genes in [("higher in KA''", set(sig.index[sig.log2FoldChange > 0])),
                     ("higher in KA'", set(sig.index[sig.log2FoldChange < 0]))]:
    g = genes & bg
    res = []
    for (gid, name), s in terms.items():
        a = len(g & s); b = len(g) - a; c = len(s) - a; d = len(bg) - len(g) - c
        OR, p = fisher_exact([[a, b], [c, d]], alternative="greater")
        res.append(dict(set=label, go_id=gid, term=name, n_genes=a, n_set=len(g), n_term_background=len(s),
                        fold=round((a / len(g)) / (len(s) / len(bg)), 2), p=p, genes=",".join(sorted(g & s))))
    R = pd.DataFrame(res)
    R["padj"] = multipletests(R.p, method="fdr_bh")[1]
    rows.append(R.sort_values("p"))
GO = pd.concat(rows)
GO.to_csv(os.path.join(OUT, "GO_enrichment_BP.csv"), index=False)
print("background genes with a BP annotation:", len(bg))
pd.set_option("display.width", 250)
for label, R in GO.groupby("set"):
    print(label, "(n =", R.n_set.iloc[0], "annotated)")
    print(R.head(12)[["term", "n_genes", "fold", "p", "padj"]].to_string(index=False))

# dot plot numbers
K = load_ka()
K.X = K.layers["counts"].copy()
sc.pp.normalize_total(K, target_sum=1e4)
sc.pp.log1p(K)
used = ["sst1.1", "urp1", "urp2"]   # genes used to assign the subtypes are left out of the dot plot
sg = sig.drop(index=[g for g in used if g in sig.index])
top = list(sg[sg.log2FoldChange > 0].sort_values("padj").head(15).index) + \
      list(sg[sg.log2FoldChange < 0].sort_values("padj").head(15).index)
out = []
for ka in (KA1, KA2):
    for st in STAGES:
        S = K[(K.obs.ka == ka) & (K.obs.stage == st), top]
        X = S.X.toarray(); Cn = S.layers["counts"].toarray()
        for i, g in enumerate(top):
            out.append(dict(gene=g, subtype=ka, stage=st, n_cells=S.n_obs, pct_expressing=round(100 * (Cn[:, i] > 0).mean(), 1),
                            mean_log_expr=round(X[:, i].mean(), 3), DESeq2_log2FC=round(de.loc[g, "log2FoldChange"], 2),
                            DESeq2_padj=de.loc[g, "padj"]))
pd.DataFrame(out).to_csv(os.path.join(OUT, "dotplot_top_genes.csv"), index=False)
print("dot plot genes:", top)
