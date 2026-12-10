# -*- coding: utf-8 -*-
"""Figure S1: AUC under the published conformation-level split vs a PDB-grouped split.

A dumbbell per algorithm. The length of the connector is what the grouping costs; for an
algorithm that has learned an energy rule it is short, for one that retrieves sibling
conformations it is long.
"""
import json, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm

ROOT = os.environ.get("AFILTER_VERIFY_ROOT", os.path.expanduser("~/AFilter"))
SRC  = os.environ.get("IN",  os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results", "v46_knn.json"))
OUT  = os.environ.get("OUT", os.path.join(ROOT, "FigureS1.png"))

for p in ("/System/Library/Fonts/Supplemental/Arial.ttf",
          "/System/Library/Fonts/Supplemental/Arial Bold.ttf"):
    if os.path.exists(p): fm.fontManager.addfont(p)
plt.rcParams.update({"font.family": "Arial", "font.size": 9,
                     "axes.linewidth": 0.9, "xtick.major.width": 0.9,
                     "ytick.major.size": 0, "savefig.dpi": 600})

ORDER = ["RandomForest", "GBDT", "AdaBoost", "Naive Bayes", "Decision Tree", "KNN"]
LABEL = {"RandomForest": "Random Forest", "GBDT": "GBDT", "AdaBoost": "AdaBoost",
         "Naive Bayes": "Naive Bayes", "Decision Tree": "Decision Tree",
         "KNN": "k-nearest neighbours"}
CONF, GROUP, HL = "#B4B4B4", "#1A1A1A", "#C0392B"

d = json.load(open(SRC))
fig, axes = plt.subplots(1, 2, figsize=(7.4, 2.5), sharex=True)

for ax, m, title in zip(axes, ("vhh", "vhvl"), ("VHH-Ag", "VHVL-Ag")):
    auc = d[m]["auc"]
    for i, a in enumerate(ORDER):
        y = len(ORDER) - 1 - i
        c, g = auc["conformation_split"][a]["mean"], auc["pdb_grouped_split"][a]["mean"]
        knn = (a == "KNN")
        ax.plot([g, c], [y, y], "-", color=HL if knn else "#9A9A9A",
                lw=2.4 if knn else 1.6, solid_capstyle="round", zorder=1)
        ax.plot(c, y, "o", ms=5.2, mfc=CONF, mec="#6E6E6E", mew=0.7, zorder=3)
        ax.plot(g, y, "o", ms=5.2, mfc=HL if knn else GROUP,
                mec=HL if knn else GROUP, zorder=3)
        ax.text(1.035, y, "%+.3f" % (g - c), transform=ax.get_yaxis_transform(),
                ha="left", va="center", fontsize=7.5, clip_on=False,
                color=HL if knn else "#4A4A4A",
                fontweight="bold" if knn else "normal")
    ax.set_yticks(range(len(ORDER)))
    ax.set_yticklabels([LABEL[a] for a in reversed(ORDER)], fontsize=8.5)
    for lab, a in zip(ax.get_yticklabels(), reversed(ORDER)):
        if a == "KNN": lab.set_color(HL); lab.set_fontweight("bold")
    ax.set_xlim(0.78, 1.0); ax.set_xticks([0.80, 0.85, 0.90, 0.95, 1.00])
    ax.set_ylim(-0.6, len(ORDER) - 0.4)
    ax.set_title(title, fontsize=9.5, pad=6)
    ax.text(1.035, len(ORDER) - 0.45, "\u0394", transform=ax.get_yaxis_transform(),
            ha="left", va="center", fontsize=8, clip_on=False, color="#4A4A4A")
    ax.set_xlabel("Mean AUC", fontsize=9)
    ax.grid(axis="x", color="#E6E6E6", lw=0.6, zorder=0)
    ax.set_axisbelow(True)
    for s in ("top", "right", "left"): ax.spines[s].set_visible(False)

h = [plt.Line2D([], [], ls="", marker="o", ms=5.2, mfc=CONF, mec="#6E6E6E", mew=0.7,
                label="conformation-level split (as published)"),
     plt.Line2D([], [], ls="", marker="o", ms=5.2, mfc=GROUP, mec=GROUP,
                label="split grouped by PDB entry")]
fig.legend(handles=h, loc="lower center", ncol=2, frameon=False, fontsize=8.5,
           bbox_to_anchor=(0.5, -0.045))
fig.tight_layout(rect=(0, 0.045, 1, 1), w_pad=4.0)
fig.savefig(OUT, bbox_inches="tight", facecolor="white")
print("wrote", OUT)
