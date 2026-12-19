"""Supplementary figures for the revision, drawn from the tables in revision_out/ (run r1-r7 first).

Fig. S3 (robustness of the KA'/KA'' comparison), six panels:
  A  marker ranking without DESeq2 (Wilcoxon, mean log2 ratio over stages) against the DESeq2 log2FC (Table S2)
  B  DESeq2 log2FC with all cells against the re-run without the 1 dpf cells
  C  fraction of cycling cells per stage (core proliferation genes) in KA', KA'' and all other cells
  D  correlation of mean expression profiles (2,000 variable genes): KA' vs KA'', KA' vs the most similar other
     cluster, and the median over the other clusters
  E  fraction of cells in which at least three, or all four, of gata2a, gata3, tal1 and tal2 are detected
  F  Daniocell precursors up to 24 hpf without selection for the TFs: fraction expressing each TF
Fig. S4 (top genes and GO terms), three panels:
  A  dot plot of the 15 genes with the lowest DESeq2 padj in each direction (sst1.1, urp1, urp2 left out),
     per subtype and stage
  B, C  GO biological-process terms enriched among the genes higher in KA' (B) and in KA'' (C) (top six, FDR < 0.25;
     number of genes at the end of each bar)
Outputs: FigS3_revision_robustness.png, FigS4_revision_dotplot_GO.png (in OUT)
"""
import os, re, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))   # top folder of this code package
OUT = os.environ.get("KA_OUT", os.path.join(ROOT, "revision_out"))
FIG = os.environ.get("FIG_OUT", os.path.join(ROOT, "revision_figures"))
os.makedirs(FIG, exist_ok=True)
C1, C2, GREY = "#3B6FB6", "#D1495B", "#9a9a9a"      # KA', KA'' (as in the paper), other cells
KA1, KA2 = "KA'", "KA''"
L1, L2 = "KA′", "KA″"
STAGES = ["1dpf", "2dpf", "3dpf", "5dpf"]
SL = ["1", "2", "3", "5"]
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "legend.fontsize": 7, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.titlelocation": "left", "legend.frameon": False,
                     "savefig.dpi": 600, "font.family": ["Liberation Sans", "DejaVu Sans"], "mathtext.fontset": "custom", "mathtext.rm": "Liberation Sans", "mathtext.it": "Liberation Sans:italic", "mathtext.bf": "Liberation Sans:bold",  "savefig.bbox": "tight", "pdf.fonttype": 42})
rd = lambda f, **k: pd.read_csv(os.path.join(OUT, f), **k)


def letter(ax, s, dx=-0.2):
    ax.text(dx, 1.08, s, transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom", ha="left")


# ---------------- Fig. S3 ----------------
fig6, ax = plt.subplots(2, 3, figsize=(6.9, 4.9))
fig6.subplots_adjust(wspace=0.62, hspace=0.75)

# A: marker ranking vs DESeq2
M = rd("markers_wilcoxon_auc.csv", index_col=0)
sig = (M.DESeq2_padj < 0.05) & (M.DESeq2_log2FC.abs() > 1)
a = ax[0, 0]
a.scatter(M.DESeq2_log2FC[~sig], M.mean_log2FC[~sig], s=2, c="#d0d0d0", lw=0, rasterized=True)
for sgn, c in [(1, C2), (-1, C1)]:
    m = sig & (np.sign(M.DESeq2_log2FC) == sgn)
    a.scatter(M.DESeq2_log2FC[m], M.mean_log2FC[m], s=3, c=c, lw=0, rasterized=True)
S = rd("markers_vs_deseq2_summary.csv")
a.text(0.04, 0.96, f"Spearman ρ = {S.spearman_mean_log2FC_vs_DESeq2_all_genes[0]:.2f}", transform=a.transAxes,
       va="top", fontsize=7)
a.set_xlabel("DESeq2 log2FC (Table S2)")
a.set_ylabel("Wilcoxon log2 ratio")
a.set_title("Same genes without DESeq2")
a.legend([Line2D([], [], ls="", marker="o", ms=3, c=C2), Line2D([], [], ls="", marker="o", ms=3, c=C1)],
         [f"higher in {L2}", f"higher in {L1}"], loc="lower right", handletextpad=0.1, borderaxespad=0)
letter(a, "A")

# B: without 1 dpf
F = rd("deseq_full.csv", index_col=0); N = rd("deseq_no1dpf.csv", index_col=0)
g = F.index.intersection(N.index)
sF = (F.padj < 0.05) & (F.log2FoldChange.abs() > 1)
b = ax[0, 1]
b.scatter(F.loc[g, "log2FoldChange"], N.loc[g, "log2FoldChange"], s=2, c="#d0d0d0", lw=0, rasterized=True)
for sgn, c in [(1, C2), (-1, C1)]:
    m = [x for x in g if sF[x] and np.sign(F.loc[x, "log2FoldChange"]) == sgn]
    b.scatter(F.loc[m, "log2FoldChange"], N.loc[m, "log2FoldChange"], s=3, c=c, lw=0, rasterized=True)
R = rd("de_robustness_summary.csv").set_index("run")
b.text(0.04, 0.96, f"r = {R.loc['no1dpf', 'pearson_LFC_all']:.2f}\n{R.loc['no1dpf', 'published_sig_also_sig']} kept",
       transform=b.transAxes, va="top", fontsize=7)
b.set_xlabel("log2FC, all cells")
b.set_ylabel("log2FC, without 1 dpf")
b.set_title("Same genes without 1 dpf")
letter(b, "B")

# C: cycling cells
CC = rd("cellcycle_summary.csv")
c = ax[0, 2]
for grp, col, lab in [(KA1, C1, L1), (KA2, C2, L2), ("other", GREY, "other cells")]:
    d = CC[(CC.group == grp) & (CC.stage != "all")].set_index("stage").loc[STAGES]
    c.plot(SL, d.pct_cycling, "-o", c=col, ms=3, lw=1.2)
c.set_ylim(-3, 70)
c.set_xlim(-0.2, 3.2)
c.legend([Line2D([], [], c=k, marker="o", ms=3, lw=1.2) for k in (C1, C2, GREY)], [L1, L2, "other cells"],
         loc="upper right", handlelength=1.5, borderaxespad=0)
c.set_xlabel("Stage (dpf)")
c.set_ylabel("Cycling cells (%)")
c.set_title("Few KA neurons cycle")
letter(c, "C")

# D: profile correlation
P = rd("profile_correlation_summary.csv")
P = P[P.genes == "2000 HVG"].set_index("stage").loc[STAGES]
d = ax[1, 0]
x = np.arange(4)
d.plot(x, P.r_KA1_KA2, "-o", c="k", ms=4, lw=0.8)
d.plot(x, P.best_other_r, "-^", c=GREY, ms=4, lw=0.8)
d.plot(x, P.median_other_r, "-s", c=GREY, mfc="white", mec=GREY, ms=3.5, lw=0.8)
for yv, t, col in [(P.r_KA1_KA2.iloc[-1], f"{L2}", "k"), (P.best_other_r.iloc[-1], "closest\nother", GREY),
                   (P.median_other_r.iloc[-1], "median\nother", GREY)]:
    d.text(3.25, yv, t, va="center", fontsize=7, color=col)
d.set_xticks(x, SL)
d.set_ylim(0.2, 1.0)
d.set_xlim(-0.3, 3.2)
d.set_xlabel("Stage (dpf)")
d.set_ylabel(f"Pearson r with {L1} profile")
d.set_title(f"{L1} and {L2} most alike")
letter(d, "D")

# E: co-expression of the four TFs
E = rd("coexpression_four_TFs.csv")
e = ax[1, 1]
w = 0.38
for i, (ka, col) in enumerate([(KA1, C1), (KA2, C2)]):
    q = E[E.subtype == ka].set_index("stage").loc[STAGES]
    e.bar(x + (i - 0.5) * w, q.pct_atleast3, w, color=col, alpha=0.35, lw=0)
    e.bar(x + (i - 0.5) * w, q.pct_all4, w, color=col, lw=0)
e.set_xticks(x, SL)
e.set_ylim(0, 100)
e.set_xlabel("Stage (dpf)")
e.set_ylabel("Cells (%)")
e.set_title("Most cells detect ≥ 3 TFs")
e.legend([plt.Rectangle((0, 0), 1, 1, fc="#777777"), plt.Rectangle((0, 0), 1, 1, fc="#777777", alpha=0.35)],
         ["all four", "at least three"], loc="upper left", ncol=2, bbox_to_anchor=(0, 1.02), handlelength=1,
         columnspacing=0.8, borderaxespad=0)
letter(e, "E")

# F: Daniocell precursors without TF selection
PR = rd("precursors_no_TF_selection.csv")
PR = PR[PR.definition.str.startswith("no TF selection, without")].set_index("gene").loc[["gata3", "tal1", "gata2a", "tal2"]]
num = lambda s: tuple(int(v) for v in re.search(r"\((\d+)/(\d+)\)", s).groups())
f = ax[1, 2]
xg = np.arange(4)
for i, (colname, col, lab) in enumerate([("pMN_marker_positive", C1, "pMN markers"),
                                         ("LFP_marker_positive", C2, "LFP markers")]):
    k = [num(s) for s in PR[colname]]
    f.bar(xg + (i - 0.5) * w, [100 * a / n for a, n in k], w, color=col, lw=0, label=f"{lab} (n = {k[0][1]})")
f.set_xticks(xg, PR.index, fontstyle="italic")
f.set_ylabel("Precursors expressing (%)")
f.set_title("Precursors without TF selection")
f.legend(loc="upper left", handletextpad=0.4, handlelength=1, borderaxespad=0)
f.set_ylim(0, 7)
letter(f, "F")
fig6.savefig(os.path.join(FIG, "FigS3_revision_robustness.png")); fig6.savefig(os.path.join(FIG, "FigS3_revision_robustness.pdf"))

# ---------------- Fig. S4 (top genes) ----------------
import textwrap


def letter_fig(fig, ax, s):
    fig.canvas.draw()
    bb = ax.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted())
    fig.text(bb.x0, ax.get_position().y1 + 0.035, s, fontsize=9, fontweight="bold", va="bottom", ha="left")


D = rd("dotplot_top_genes.csv")
genes = list(dict.fromkeys(D.gene))
groups = [(ka, st) for ka in (KA1, KA2) for st in STAGES]
fig7 = plt.figure(figsize=(6.55, 5.4))   # 175 mm wide, within the 180 mm limit of Biology Open
outer = fig7.add_gridspec(2, 1, height_ratios=[1.1, 1], hspace=0.75)
top = outer[0].subgridspec(2, 2, width_ratios=[30, 1], height_ratios=[1, 1], wspace=0.05, hspace=0.6)
a7 = fig7.add_subplot(top[:, 0]); lg = fig7.add_subplot(top[0, 1]); cax = fig7.add_subplot(top[1, 1])
vmax = D.mean_log_expr.max()
for j, (ka, st) in enumerate(groups):
    q = D[(D.subtype == ka) & (D.stage == st)].set_index("gene").loc[genes]
    a7.scatter(np.arange(len(genes)), [j] * len(genes), s=q.pct_expressing / 100 * 45, c=q.mean_log_expr,
               cmap="Reds", vmin=0, vmax=vmax, edgecolors="#888888", linewidths=0.3)
a7.set_xticks(np.arange(len(genes)), genes, rotation=90, fontstyle="italic")
a7.set_yticks(range(8), [f"{L1 if ka == KA1 else L2}  {st[0]} dpf" for ka, st in groups])
a7.set_ylim(7.6, -0.6)
a7.set_xlim(-0.7, len(genes) - 0.3)
a7.axvline(14.5, color="#bbbbbb", lw=0.6, ls="--")
a7.axhline(3.5, color="#bbbbbb", lw=0.6)
a7.text(7, -0.9, f"higher in {L2}", ha="center", va="bottom", color=C2, fontsize=8)
a7.text(22, -0.9, f"higher in {L1}", ha="center", va="bottom", color=C1, fontsize=8)
for sp in ("top", "right", "left", "bottom"):
    a7.spines[sp].set_visible(False)
a7.tick_params(length=0)
for i, p in enumerate([25, 50, 100]):
    lg.scatter(0, i, s=p / 100 * 45, c="#d9d9d9", edgecolors="#888888", lw=0.3)
    lg.text(0.9, i, f"{p}%", va="center", fontsize=7)
lg.set_xlim(-0.8, 3); lg.set_ylim(2.6, -1.4); lg.axis("off")
lg.text(-0.8, -1.2, "cells", fontsize=7, va="top")
cb = fig7.colorbar(plt.cm.ScalarMappable(cmap="Reds", norm=plt.Normalize(0, vmax)), cax=cax)
cb.set_label("mean log\nexpression", fontsize=7)

G = rd("GO_enrichment_BP.csv")
SHORT = {"homophilic cell adhesion via plasma membrane adhesion molecules": "homophilic cell adhesion",
         "phospholipase C-activating G protein-coupled receptor signaling pathway": "PLC-activating GPCR signalling",
         "G protein-coupled receptor signaling pathway": "GPCR signalling pathway"}
bot = outer[1].subgridspec(1, 2, wspace=1.3)
axs = []
for k, (lab, col, title) in enumerate([("higher in KA'", C1, f"GO terms, genes higher in {L1}"),
                                       ("higher in KA''", C2, f"GO terms, genes higher in {L2}")]):
    g = G[(G.set == lab) & (G.padj < 0.25)].sort_values("p").head(6)[::-1]
    axg = fig7.add_subplot(bot[0, k])
    axg.barh(range(len(g)), -np.log10(g.padj), color=col, height=0.6)
    axg.set_yticks(range(len(g)), [textwrap.fill(SHORT.get(t, t), 30) for t in g.term])
    for i, n in enumerate(g.n_genes):
        axg.text(-np.log10(g.padj.iloc[i]) + 0.1, i, str(n), va="center", fontsize=7)
    axg.axvline(-np.log10(0.05), color="#bbbbbb", lw=0.6, ls="--")
    axg.set_xlabel("−log10 FDR")
    axg.set_xlim(0, max(-np.log10(g.padj)) * 1.2)
    axg.set_title(title)
    axs.append(axg)
for ax_, l_ in zip([a7] + axs, "ABC"):
    letter_fig(fig7, ax_, l_)
fig7.savefig(os.path.join(FIG, "FigS4_revision_dotplot_GO.png")); fig7.savefig(os.path.join(FIG, "FigS4_revision_dotplot_GO.pdf"))
