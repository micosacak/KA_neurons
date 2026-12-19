"""Fig. S1 of the revised manuscript: (A) analysis workflow; (B-E) selection of KA cells in the sox1a:eGFP data.

Panels B-E follow the original supplementary figure (code by M.I. Cosacak); panel A is new.
usage: python figS1_workflow_KA_selection.py <folder with clust.h5ad and pub/ka_clean_umap.h5ad> <output folder>
Writes FigS1_workflow_KA_selection.png (600 dpi) and .pdf.
"""
import sys, os, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))   # top folder of this code package
DATA = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ROOT, "data", "sox1a")
OUTD = sys.argv[2] if len(sys.argv) > 2 else os.path.join(ROOT, "revision_figures")
os.makedirs(OUTD, exist_ok=True)
plt.rcParams.update({"font.family": ["Liberation Sans", "DejaVu Sans"], "font.size": 7,
                     "axes.titlesize": 8, "axes.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "mathtext.fontset": "custom", "mathtext.rm": "Liberation Sans",
                     "mathtext.it": "Liberation Sans:italic", "mathtext.bfit": "Liberation Sans:italic:bold", "mathtext.default": "regular"})
C1, C2 = "#3B6FB6", "#D1495B"          # KA', KA'' (as in the paper)
F1, F2, FG, EG = "#dbe6f4", "#f6d8dc", "#f0f0f0", "#8c8c8c"
it = lambda g: r"$\mathit{" + g + "}$"   # italic gene names


def letter(fig, ax, s, dx=0.0, dy=0.012):
    p = ax.get_position()
    fig.text(p.x0 + dx, p.y1 + dy, s, fontsize=10, fontweight="bold", va="bottom", ha="left")


fig = plt.figure(figsize=(6.9, 8.0))   # 176 x 207 mm, within the 180 x 210 mm limit of Biology Open
G = fig.add_gridspec(3, 4, height_ratios=[3.0, 3.35, 1.75], hspace=0.28, wspace=0.12,
                     left=0.04, right=0.98, top=0.97, bottom=0.04)

# ---------------- A: workflow ----------------
A = fig.add_subplot(G[0, :]); A.set_xlim(0, 101); A.set_ylim(0, 42); A.axis("off")


def box(x, y, w, h, txt, fc=FG, ec=EG, lw=0.7, bold=False):
    A.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.8", fc=fc, ec=ec, lw=lw))
    A.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=7, linespacing=1.25,
           fontweight="bold" if bold else "normal")


def arrow(x0, y0, x1, y1):
    A.annotate("", xy=(x1, y1), xytext=(x0, y0),
               arrowprops=dict(arrowstyle="-|>", color="#555555", lw=0.7, mutation_scale=7, shrinkA=0, shrinkB=0))


X = dict(c1=(1, 14), c2=(18, 14), c3=(35.5, 16), c4=(55, 13.5), c5=(72, 17.5), m=(92.5, 7.5))
xe = lambda k: X[k][0] + X[k][1]
# headers and separator
A.text(1, 41.2, r"$\mathbfit{sox1a{:}eGFP}$ scRNA-seq, 1–5 dpf (Chen et al., 2023)", fontsize=8, fontweight="bold", va="center")
A.text(1, 20.6, "Daniocell atlas, 3.3–120 hpf (Sur et al., 2023)", fontsize=8, fontweight="bold", va="center")
A.plot([1, 90.5], [21.9, 21.9], color="#cccccc", lw=0.6, ls=(0, (3, 2)))
# top lane (y 24-39)
yT, hT = 24.5, 15
box(*X["c1"][:1], yT, X["c1"][1], hT, "FACS-sorted\nGFP$^{+}$ cells\nof trunk and tail")
box(X["c2"][0], yT, X["c2"][1], hT, "Quality control\nand clustering\n21,426 cells (B)")
box(X["c3"][0], yT, X["c3"][1], hT, "KA clusters\n(" + it("pkd2l1") + " in ≥ 50%\nof cells), doublets\nremoved: 3,003 cells\n(C, D)")
box(X["c4"][0], yT + 7.9, X["c4"][1], 7.1, "KA′ (" + it("sst1.1") + ")\nn = 2,074 (E)", fc=F1, ec=C1)
box(X["c4"][0], yT, X["c4"][1], 7.1, "KA″ (" + it("urp1") + ")\nn = 929 (E)", fc=F2, ec=C2)
hs = 4.6
for i, t in enumerate(["Pseudobulk comparison\nFigs 2, 3; Tables S2, S3", "Metacell co-variation\nFig. 4; Table S4",
                       "Robustness, GO terms\nFigs S3, S4"]):
    box(X["c5"][0], yT + hT - (i + 1) * hs - i * 0.6, X["c5"][1], hs, t, fc="white", ec="#555555")
yc = yT + hT / 2
for a, b in [("c1", "c2"), ("c2", "c3")]:
    arrow(xe(a), yc, X[b][0], yc)
arrow(xe("c3"), yc + 2.5, X["c4"][0], yT + 11.45); arrow(xe("c3"), yc - 2.5, X["c4"][0], yT + 3.55)
arrow(xe("c4"), yc, X["c5"][0], yc)
# bottom lane: two rows (y 11.5-19 and 1-8.5)
r1, r2, h = 11.6, 1.0, 7.6
box(X["c1"][0], r2, X["c1"][1], r1 + h - r2, "Whole embryos\nand larvae,\nno transgenic\nselection")
box(X["c2"][0], r1, X["c2"][1], h, "KA cluster\n(glia.30)\n333 cells")
box(X["c3"][0], r1, X["c3"][1], h, "Sub-clusters assigned\nby " + it("sst1.1") + " or\n" + it("urp1") + "/" + it("urp2"))
box(X["c4"][0], r1 + 3.9, X["c4"][1], 3.7, "KA′, n = 159", fc=F1, ec=C1)
box(X["c4"][0], r1, X["c4"][1], 3.7, "KA″, n = 123", fc=F2, ec=C2)
box(X["c5"][0], r1, X["c5"][1], h, "Replication\nFig. S5; Table S5", fc="white", ec="#555555")
box(X["c2"][0], r2, X["c2"][1], h, "Spinal cord cells\nup to 24 hpf")
box(X["c3"][0], r2, X["c3"][1], h, "Domain markers:\n" + it("olig2") + " or " + it("nkx2.2a/b") + ",\n" + it("nkx2.9") + ", " + it("foxa2"))
box(X["c4"][0], r2 + 3.9, X["c4"][1], 3.7, "pMN-marker$^{+}$", fc=F1, ec=C1)
box(X["c4"][0], r2, X["c4"][1], 3.7, "LFP-marker$^{+}$", fc=F2, ec=C2)
box(X["c5"][0], r2, X["c5"][1], h, "Precursor TFs\nFig. 5; Table S6", fc="white", ec="#555555")
for y in (r1 + h / 2, r2 + h / 2):
    arrow(xe("c1"), y, X["c2"][0], y); arrow(xe("c2"), y, X["c3"][0], y)
    arrow(xe("c3"), y + 1.9, X["c4"][0], y + 1.95); arrow(xe("c3"), y - 1.9, X["c4"][0], y - 1.95)
    arrow(xe("c4"), y, X["c5"][0], y)
# model
box(X["m"][0], r2, X["m"][1], yT + hT - r2, "Working\nmodel\n(Fig. 6)", fc="#e9e9e9", ec="#555555", bold=True)
for y in (yc, r1 + h / 2, r2 + h / 2):
    arrow(xe("c5"), y, X["m"][0], y)

# ---------------- B-E: KA selection (as in the original figure) ----------------
aa = ad.read_h5ad(os.path.join(DATA, "clust.h5ad"))
bb = ad.read_h5ad(os.path.join(DATA, "pub", "ka_clean_umap.h5ad"))
U = aa.obsm["X_umap"]
ka = pd.Series(bb.obs["ka"].astype(str).values, index=bb.obs_names).reindex(aa.obs_names)
expr = lambda A_, g: np.asarray(A_[:, g].X.toarray() if sp.issparse(A_[:, g].X) else A_[:, g].X).ravel()


def clean(ax, xl=True, yl=True):
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel("UMAP1" if xl else ""); ax.set_ylabel("UMAP2" if yl else "")


B = fig.add_subplot(G[1, 0:2])
cl = aa.obs["leiden"].astype(str).values
cats = list(aa.obs["leiden"].cat.categories) if hasattr(aa.obs["leiden"], "cat") else sorted(set(cl), key=int)
cols = list(plt.get_cmap("tab20").colors) + list(plt.get_cmap("tab20b").colors)
for i, c in enumerate(cats):
    m = cl == c
    B.scatter(U[m, 0], U[m, 1], s=0.4, c=[cols[i % len(cols)]], lw=0, rasterized=True)
for c in cats:
    x, y = np.median(U[cl == c], 0)
    B.text(x, y, c, fontsize=7, ha="center", va="center")
B.set_title(f"All cells (n = {aa.n_obs:,}), Leiden clusters"); clean(B, xl=False)
Cx = fig.add_subplot(G[1, 2:4])
Cx.scatter(U[:, 0], U[:, 1], s=0.4, c="lightgrey", lw=0, rasterized=True)
for k, c, nm in [("KA'", C1, "KA′"), ("KA''", C2, "KA″")]:
    m = (ka == k).values
    Cx.scatter(U[m, 0], U[m, 1], s=1.2, c=c, lw=0, label=f"{nm} (n = {m.sum():,})", rasterized=True)
Cx.legend(frameon=False, markerscale=5, loc="upper left", fontsize=7, handletextpad=0.2)
Cx.set_title("Selected KA cells"); clean(Cx, xl=False, yl=False)
axs = []
for i, g in enumerate(["pkd2l1", "pkd1l2a", "sst1.1", "urp1"]):
    ax = fig.add_subplot(G[2, i]); axs.append(ax)
    x = expr(aa, g); o = np.argsort(x)
    s = ax.scatter(U[o, 0], U[o, 1], c=x[o], s=0.3, cmap="Reds", lw=0, vmin=0, vmax=np.percentile(x[x > 0], 99),
                   rasterized=True)
    cax = ax.inset_axes([0.90, 0.52, 0.035, 0.38])
    cb = fig.colorbar(s, cax=cax); cb.ax.tick_params(labelsize=7, length=2); cb.outline.set_linewidth(0.4)
    ax.set_title(g, style="italic"); clean(ax, yl=(i == 0))
for ax, l in [(A, "A"), (B, "B"), (Cx, "C"), (axs[0], "D"), (axs[2], "E")]:
    letter(fig, ax, l, dx=-0.03 if ax is not A else -0.02)
fig.text(axs[3].get_position().x1 - 0.005, axs[3].get_position().y0 - 0.032, "colour: log-normalised expression",
         fontsize=7, ha="right", color="#555555")
fig.savefig(os.path.join(OUTD, "FigS1_workflow_KA_selection.png"), dpi=600, bbox_inches="tight")
fig.savefig(os.path.join(OUTD, "FigS1_workflow_KA_selection.pdf"), dpi=600, bbox_inches="tight")
