"""
R2_03_figure_panels.py

Figure 7B-D and Supplementary Figure S7B and S8D, drawn from the outputs of
R2_01. Supplementary Figure S8A-C are written by R2_01 itself.

Usage: python R2_03_figure_panels.py results/R2 results/R2/figures
Requires numpy, pandas, matplotlib and pyreadr.
"""
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyreadr
from matplotlib.collections import LineCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

IN, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.family": ["Arial", "Liberation Sans"], "svg.fonttype": "none",
                     "text.color": "black", "axes.labelcolor": "black",
                     "xtick.color": "black", "ytick.color": "black"})

# Palette of the original Figure 7
PAL = ["#6A3D9A", "#CAB2D6", "#A6CEE3", "#1F78B4", "#33A02C", "#B2DF8A", "#FDBF6F", "#FF7F00", "#FB9A99", "#E31A1C"]
cmap = LinearSegmentedColormap.from_list("fig7", PAL)
LABEL_EXCLUDE = re.compile(r"^(MT-|MTRNR2L|RPS|RPL|EEF|EIF|HSP|ATP5|TUBB|GNB|SNHG|LINC|A[CLP]\d{6})")


def save(fig, stem):
    fig.savefig(os.path.join(OUT, stem + ".svg"), bbox_inches="tight")
    fig.savefig(os.path.join(OUT, stem + ".png"), dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def roc_xy(truth, prob):
    y = (truth == "PD").astype(int).values
    s = prob.values
    o = np.argsort(-s, kind="mergesort")
    y, s = y[o], s[o]
    d = np.r_[np.where(np.diff(s))[0], len(s) - 1]
    tps = np.cumsum(y)[d]
    fps = (1 + d) - tps
    fpr = np.r_[0, fps / (len(y) - y.sum())]
    tpr = np.r_[0, tps / y.sum()]
    return fpr, tpr, np.trapezoid(tpr, fpr)


def minimal(ax):
    for s in ax.spines.values():
        s.set_visible(False)
    ax.grid(color="#EBEBEB", lw=0.6)
    ax.set_axisbelow(True)
    ax.tick_params(length=0)


# ---------- Figure 7B: dataset-held-out ROC, 20 genes ----------
pred = pyreadr.read_r(os.path.join(IN, "cache", "RF_fold_predictions.rds"))[None]
pred = pred[(pred.design == "main_paired_holdout") & (pred.topN == 20)]
fa = pred[pred.fold == "foldA_train164241_test152042"]
fb = pred[pred.fold == "foldB_train152042_test164241"]
fig, ax = plt.subplots(figsize=(3.6, 3.4))
minimal(ax)
x, y, auc_a = roc_xy(fa.truth.astype(str), fa.prob)
pts = np.column_stack([x, y]).reshape(-1, 1, 2)
lc = LineCollection(np.concatenate([pts[:-1], pts[1:]], axis=1), cmap=cmap.reversed(), linewidths=1.6)
lc.set_array(np.linspace(0, 1, len(pts) - 1))
ax.add_collection(lc)
x2, y2, auc_b = roc_xy(fb.truth.astype(str), fb.prob)
ax.plot(x2, y2, color="black", lw=1.3, ls=(0, (3, 1.5)))
ax.plot([0, 1], [0, 1], ls=(0, (2, 2)), color="black", lw=0.6)
ax.set_xlim(-0.02, 1.02)
ax.set_ylim(-0.02, 1.02)
ax.set_xlabel("False positive rate")
ax.set_ylabel("True positive rate")
h1 = plt.Line2D([], [], color="#E31A1C", lw=1.6, label=f"gse152042 held out, AUC = {auc_a:.3f}")
h2 = plt.Line2D([], [], color="black", lw=1.3, ls=(0, (3, 1.5)), label=f"gse164241 held out, AUC = {auc_b:.3f}")
ax.legend(handles=[h1, h2], loc="lower right", fontsize=7, frameon=False)
ax.set_title("Dataset-held-out ROC (20 genes)", fontsize=10, loc="left")
save(fig, "Fig7B_heldout_ROC")

# ---------- Figure 7C: Gini importance of the final 20-gene panel ----------
panel = pd.read_csv(os.path.join(IN, "RF_FINAL_locked_panel_top20.csv"))
mx = panel.MeanDecreaseGini.max()
n_seg = 200
cols = cmap(np.linspace(0, 1, n_seg))
br = np.linspace(0, mx, n_seg + 1)
fig, ax = plt.subplots(figsize=(3.8, 3.6))
minimal(ax)
ax.grid(axis="y", visible=False)
for i, v in enumerate(panel.MeanDecreaseGini):
    yy = len(panel) - i
    for k in range(n_seg):
        if br[k + 1] <= v:
            ax.add_patch(Rectangle((br[k], yy - 0.4), br[k + 1] - br[k], 0.8, color=cols[k], lw=0))
ax.set_yticks(range(1, len(panel) + 1))
ax.set_yticklabels(panel.gene[::-1], fontsize=7)
ax.set_xlim(0, mx * 1.02)
ax.set_ylim(0.4, len(panel) + 0.6)
ax.set_xlabel("MeanDecreaseGini")
ax.set_title("Final 20-gene panel: RF importance", fontsize=10, loc="left")
save(fig, "Fig7C_final_panel_importance")

# ---------- Figure 7D: volcano plot of the paired-dataset DEG ----------
deg = pyreadr.read_r(os.path.join(IN, "cache", "DEG_FINAL_paired_datasets.rds"))[None]
deg["gene"] = deg.index
p = deg.p_val_adj.copy()
p[p == 0] = p[p > 0].min()
deg["nl"] = -np.log10(p)
deg["sign"] = np.where((deg.p_val_adj < 0.01) & (deg.avg_log2FC > 1), "Up",
                       np.where((deg.p_val_adj < 0.01) & (deg.avg_log2FC < -1), "Down", "NS"))
fig, ax = plt.subplots(figsize=(4.4, 3.4))
minimal(ax)
for s, c in [("NS", "#B3B3B3"), ("Down", "dodgerblue"), ("Up", "firebrick")]:
    d = deg[deg.sign == s]
    ax.scatter(d.avg_log2FC, d.nl, s=2.2, c=c, alpha=0.7, lw=0)
for xv in (-1, 1):
    ax.axvline(xv, ls=(0, (3, 2)), color="black", lw=0.7)
ax.axhline(2, ls=(0, (3, 2)), color="black", lw=0.7)
ax.set_xlabel("Log2 fold change (PD vs Control)")
ax.set_ylabel("-Log10 adjusted P")
lab = deg[~deg.gene.str.match(LABEL_EXCLUDE)]
top = pd.concat([lab[lab.sign == "Up"].nlargest(3, "avg_log2FC"), lab[lab.sign == "Down"].nsmallest(3, "avg_log2FC")])
tb = ax.table(cellText=[[g, f"{v:.2f}", "<0.01"] for g, v in zip(top.gene, top.avg_log2FC)],
              colLabels=["Gene", "Log2FC", "p value"], bbox=[0.50, 0.30, 0.50, 0.40],
              edges="open", colWidths=[0.40, 0.30, 0.30])
tb.auto_set_font_size(False)
tb.set_fontsize(6.5)
for (r, c), cl in tb.get_celld().items():
    cl.set_facecolor("white")
    if r > 0:
        cl.get_text().set_color("firebrick" if r <= 3 else "dodgerblue")
    else:
        cl.get_text().set_fontweight("bold")
# white box behind the inset table, with three horizontal rules
ax.add_patch(Rectangle((0.50, 0.29), 0.50, 0.42, transform=ax.transAxes, facecolor="white", edgecolor="none", zorder=4))
tb.set_zorder(5)
for yy in (0.70, 0.70 - 0.40 / 7, 0.30):
    ax.plot([0.50, 1.0], [yy, yy], transform=ax.transAxes, color="black", lw=0.6, clip_on=False, zorder=6)
ax.set_title("Volcano plot: PD vs Control (paired datasets)", fontsize=10, loc="left")
save(fig, "Fig7D_volcano_paired_datasets")
top[["gene", "avg_log2FC", "p_val_adj"]].to_csv(os.path.join(OUT, "Fig7D_inset_top3_up_down.csv"), index=False)

# ---------- Supplementary Figure S7B: held-out AUC by panel size ----------
fr = pd.read_csv(os.path.join(IN, "RF_fold_results_all.csv"))
groups = [("main_paired_holdout", "gse152042", "gse152042 held out", "#EF5350", None),
          ("sensitivity_train_plus_byrd20", "gse152042", "gse152042 held out, byrd20 controls added to training", "#F6A8A7", "//"),
          ("main_paired_holdout", "gse164241", "gse164241 held out", "#6A3D9A", None),
          ("sensitivity_train_plus_byrd20", "gse164241", "gse164241 held out, byrd20 controls added to training", "#B9A3D1", "//")]
fig, ax = plt.subplots(figsize=(7.5, 5))
w = 0.2
xs = np.arange(4)
for j, (des, ds, label, col, hat) in enumerate(groups):
    d = fr[(fr.design == des) & (fr.test_dataset == ds)].sort_values("topN")
    ax.bar(xs + (j - 1.5) * w, d.auc, w, color=col, edgecolor="black", hatch=hat, label=label, lw=0.8)
ax.axhline(0.5, ls="--", color="black", lw=0.8)
ax.set_xticks(xs)
ax.set_xticklabels(["10", "20", "30", "50"])
ax.set_ylim(0, 1.0)
ax.set_xlabel("Number of features selected within the training dataset")
ax.set_ylabel("Held-out AUC")
ax.spines[["top", "right"]].set_visible(False)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), frameon=False, fontsize=9, ncol=1)
save(fig, "FigS7B_heldout_AUC_by_panel_size")

# ---------- Supplementary Figure S8D: single-cell vs bulk log2FC ----------
cc = pd.read_csv(os.path.join(IN, "GSE16134_per_gene_concordance.csv"))
cc = cc[cc.on_array]
cc["status"] = np.where(cc.concordant, "Significant, concordant",
                        np.where(cc.significant_in_bulk, "Significant, discordant", "Not significant"))
status_col = {"Not significant": "#B3B3B3", "Significant, concordant": "firebrick", "Significant, discordant": "dodgerblue"}
fig, ax = plt.subplots(figsize=(6.5, 6))
ax.axhline(0, ls="--", color="black", lw=0.8)
ax.axvline(0, ls="--", color="black", lw=0.8)
for s, c in status_col.items():
    d = cc[cc.status == s]
    ax.scatter(d.sc_log2FC, d.bulk_log2FC, s=60, c=c, label=s, zorder=3)
# label offsets (points) to avoid overlaps
offsets = {"IGLC2": (-38, 8), "IGHG1": (6, -12), "LAPTM4A": (2, 9), "CD9": (4, -13),
           "MCL1": (4, -13), "JUND": (4, 6), "TNFAIP3": (-20, 9)}
for _, r in cc.iterrows():
    ax.annotate(r.gene, (r.sc_log2FC, r.bulk_log2FC), textcoords="offset points",
                xytext=offsets.get(r.gene, (4, 5)), fontsize=8.5)
ax.set_xlabel("Single-cell log2 fold change (PD vs Control)")
ax.set_ylabel("Bulk log2 fold change (GSE16134)")
ax.spines[["top", "right"]].set_visible(False)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=3, frameon=False, fontsize=9)
save(fig, "FigS8D_concordance_scatter")
