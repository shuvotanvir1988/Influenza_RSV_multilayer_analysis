#!/usr/bin/env python3

from pathlib import Path
from datetime import datetime, timezone
from itertools import combinations

import hashlib
import json
import shutil
import textwrap

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import matplotlib.font_manager as fm

from matplotlib.ticker import MaxNLocator
from matplotlib.lines import Line2D
from PIL import Image

import argparse
parser=argparse.ArgumentParser()
parser.add_argument('--data', type=Path, default=Path(__file__).resolve().parent)
parser.add_argument('--out', type=Path, default=Path(__file__).resolve().parent/'artwork')
args=parser.parse_args()
OUT=args.out
OUT.mkdir(parents=True, exist_ok=True)
(OUT/'provenance').mkdir(exist_ok=True)
def write_json(p,x): p.write_text(json.dumps(x,indent=2)+'\n')
A=pd.read_csv(args.data/'FIGURE6A_SEASONAL_PLOTTING_DATA.tsv',sep="\t")
Bplot=pd.read_csv(args.data/'FIGURE6B_EXTERNAL_PLOTTING_DATA.tsv',sep="\t")
C=pd.read_csv(args.data/'FIGURE6C_RNASEQ_PLOTTING_DATA.tsv',sep="\t")
D=pd.read_csv(args.data/'FIGURE6D_FUNCTIONAL_PLOTTING_DATA.tsv',sep="\t")
print("=== 7. REGISTER PUBLICATION FONT ===")

font_dir = Path("/mnt/c/Windows/Fonts")

for name in [
    "arial.ttf",
    "arialbd.ttf",
    "ariali.ttf",
    "arialbi.ttf"
]:
    p = font_dir / name

    if p.exists():
        fm.fontManager.addfont(str(p))

family = "Arial" if any(f.name == "Arial" for f in fm.fontManager.ttflist) else "Liberation Sans"
font = fm.findfont(family, fallback_to_default=False)

print("Publication font:", font)

plt.rcParams.update({
    "font.family": family,
    "font.size": 8,
    "axes.labelsize": 10,
    "xtick.labelsize": 9,
    "ytick.labelsize": 8,
    "axes.linewidth": 0.7,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.facecolor": "white",
    "figure.facecolor": "white"
})

BLUE = "#306A96"
DARKBLUE = "#17476C"
ORANGE = "#B45B25"
GREY = "#333333"
LIGHT = "#E1E5E8"
BLACK = "#161616"

fig = plt.figure(figsize=(7, 10.5), dpi=150)

def txt(x, y, value, **kwargs):

    return fig.text(
        x, y, value,
        color=kwargs.pop("color", BLACK),
        **kwargs
    )

def heading(letter, title, x, y):

    txt(
        x, y, letter,
        fontsize=14,
        fontweight="bold",
        va="top"
    )

    txt(
        x + 0.045, y - 0.002,
        title,
        fontsize=10,
        fontweight="bold",
        va="top"
    )

print("=== 8. GENERATE FOUR-PANEL ARTWORK ===")

# ============================================================
# PANEL A
# ============================================================

heading("A", "Seasonal influenza RNA-seq", 0.025, 0.975)

txt(
    0.065, 0.928,
    "Frozen 170 genes; labels: concordant / evaluable",
    fontsize=8
)

axA = fig.add_axes([0.11, 0.665, 0.30, 0.225])

y = np.arange(len(A))

axA.barh(
    y, A["evaluable"],
    color=LIGHT,
    height=0.58
)

axA.barh(
    y, A["direction_concordant"],
    color="#81AECA",
    height=0.58
)

axA.barh(
    y, A["significant_concordant"],
    color=DARKBLUE,
    height=0.58
)

axA.set_yticks(y)
axA.set_yticklabels(A["season"].astype(str))

axA.set_xlim(0, 170)
axA.set_xticks([0, 50, 100, 150])
axA.set_xlabel("Number of genes")

axA.invert_yaxis()
axA.spines[["top", "right", "left"]].set_visible(False)
axA.tick_params(axis="y", length=0)

for i, r in A.iterrows():

    axA.text(
        173, i,
        f"{r['direction_concordant']}/{r['evaluable']}",
        va="center",
        fontsize=8,
        clip_on=False
    )

from matplotlib.patches import Patch

fig.legend(
    handles=[
        Patch(facecolor=LIGHT, label="Evaluable"),
        Patch(facecolor="#81AECA", label="Concordant"),
        Patch(facecolor=DARKBLUE, label="FDR < 0.05 and concordant")
    ],
    loc="upper left",
    bbox_to_anchor=(0.066, 0.613),
    fontsize=8,
    frameon=False,
    borderaxespad=0
)

txt(
    0.065, 0.535,
    "Concordance with original discovery effects.",
    fontsize=8,
    color=GREY
)

# ============================================================
# PANEL B
# ============================================================

heading("B", "External-cohort evidence", 0.515, 0.975)

txt(
    0.55, 0.932,
    "Significant and concordant / evaluable",
    fontsize=7.5
)

txt(
    0.83, 0.899, "170 genes",
    fontsize=8, fontweight="normal",
    ha="center"
)

txt(
    0.945, 0.899, "Strict 118",
    fontsize=8, fontweight="normal",
    ha="center"
)

nrows = len(Bplot)
row_height = min(0.039, 0.345 / nrows)

def model_desc(value):

    value = str(value)

    mapping = {
        "PRIMARY_MEAN_RESPONSE": "Primary mean",
        "TIME_WEIGHTED_120H": "Time weighted 120 h",
        "EXPLORATORY_UNADJUSTED": "Exploratory",
        "EXPLORATORY_SEX_ADJUSTED": "Exploratory + sex"
    }

    return mapping.get(
        value,
        value.replace("_", " ").capitalize()
    )

for i, row in Bplot.iterrows():

    ypos = 0.875 - i * row_height

    label = (
        f"{row['dataset']} {row['study']}\n"
        f"{model_desc(row['model'])}"
    )

    fs = 8

    color = "#333333" if row["exploratory"] else BLACK

    txt(
        0.55, ypos,
        label,
        fontsize=fs,
        va="center",
        color=color,
        linespacing=1.0
    )

    for suffix, xpos in [
        ("170", 0.83),
        ("118", 0.945)
    ]:

        numerator = int(row[f"significant_concordant_{suffix}"])
        denominator = int(row[f"evaluable_{suffix}"])

        txt(
            xpos, ypos,
            f"{numerator}/{denominator}" if denominator else "N/E",
            fontsize=8,
            ha="center",
            va="center",
            color=color if row["exploratory"] else BLUE
        )

    fig.add_artist(
        Line2D(
            [0.55, 0.98],
            [ypos - row_height / 2] * 2,
            transform=fig.transFigure,
            color="#DDDDDD",
            linewidth=0.45
        )
    )

txt(
    0.55, 0.505,
    "GSE157240: exploratory; expression-scale gate unresolved.\n"
    "N/E: not evaluable. All 16 contexts in source tables.",
    fontsize=8,
    color=GREY,
    va="bottom"
)

# ============================================================
# PANEL C
# ============================================================

heading("C", "RSV RNA-seq model sensitivity", 0.025, 0.49)

txt(
    0.065, 0.445,
    "GSE155925: 159 evaluable genes",
    fontsize=8
)

txt(
    0.065, 0.411,
    "Model",
    fontweight="bold",
    fontsize=7.5
)

txt(
    0.26, 0.411,
    "Concordant",
    fontweight="normal",
    ha="center",
    fontsize=7.5
)

txt(
    0.375, 0.411,
    "Spearman ρ",
    fontweight="normal",
    ha="center",
    fontsize=7.2
)

txt(
    0.47, 0.411,
    "P",
    fontweight="normal",
    ha="center",
    fontsize=7.5
)

model_labels = {
    "M0_unadjusted": "M0  Unadjusted",
    "M1_age": "M1  Age",
    "M2_batch": "M2  Batch",
    "M3_full": "M3  Full"
}

for i, row in C.iterrows():

    yy = 0.379 - i * 0.049

    col = (
        BLUE if row["model"] == "M1_age"
        else BLACK
    )

    txt(
        0.065, yy,
        model_labels[row["model"]],
        fontsize=8,
        color=col,
        va="center"
    )

    txt(
        0.26, yy,
        f"{int(row['direction_concordant'])}/{int(row['evaluable'])}",
        fontsize=8,
        ha="center",
        color=col,
        va="center"
    )

    txt(
        0.375, yy,
        f"{row['spearman_rho']:.3f}",
        fontsize=8,
        ha="center",
        color=col,
        va="center"
    )

    p = float(row["spearman_p"])

    ptext = (
        f"{p:.2e}" if p < 0.001
        else f"{p:.3f}"
    )

    txt(
        0.47, yy,
        ptext,
        fontsize=8,
        ha="center",
        color=col,
        va="center"
    )

    fig.add_artist(
        Line2D(
            [0.065, 0.49],
            [yy - 0.023] * 2,
            transform=fig.transFigure,
            color="#D7D7D7",
            linewidth=0.55
        )
    )

txt(
    0.065, 0.171,
    "Historical result reproduced in M1 (age-adjusted).",
    fontsize=8,
    color=BLUE
)

txt(
    0.065, 0.144,
    "Correlation not supported by the fully adjusted model.",
    fontsize=8,
    color=BLACK
)

txt(
    0.065, 0.077,
    "External comparisons use original infection-associated\n"
    "effects, not independently replicated IFN-conditional effects.",
    fontsize=8,
    color=GREY,
    va="bottom"
)

# ============================================================
# PANEL D
# ============================================================

heading("D", "Functional-screen associations", 0.515, 0.49)

txt(
    0.55, 0.446,
    "Genome-wide Spearman correlations",
    fontsize=7.5
)

axD = fig.add_axes([0.732, 0.157, 0.225, 0.254])

contexts = D["display_context"].drop_duplicates().tolist()

assert len(contexts) == 9

positions = {
    context: i
    for i, context in enumerate(contexts)
}

styles = {
    "ALL": (BLUE, -0.13),
    "EXCLUDE_IFN224": (ORANGE, 0.13)
}

for _, row in D.iterrows():

    color, offset = styles[row["scope"]]

    yy = positions[row["display_context"]] + offset
    sig = bool(row["significant"])

    axD.scatter(
        row["spearman_rho"],
        yy,
        color=color,
        marker="*" if sig else "o",
        s=48 if sig else 14,
        linewidths=0.25,
        edgecolors="white",
        zorder=3
    )

limit = max(
    0.05,
    float(D["spearman_rho"].abs().max()) * 1.16
)

axD.set_xlim(-limit, limit)
axD.set_ylim(-0.6, len(contexts) - 0.4)

axD.axvline(
    0, color="#A8A8A8",
    linewidth=0.8,
    zorder=0
)

axD.set_yticks(range(len(contexts)))
axD.set_yticklabels(contexts, fontsize=8)
axD.invert_yaxis()

if limit < 0.061:
    axD.set_xticks([-0.04, 0, 0.04])
else:
    axD.xaxis.set_major_locator(MaxNLocator(4))

axD.set_xlabel("Spearman ρ")
axD.spines[["top", "right"]].set_visible(False)
axD.tick_params(axis="y", length=0)

legend_handles = [
    Line2D(
        [], [], marker="o", linestyle="none",
        color=BLUE, markersize=4,
        label="All eligible genes"
    ),
    Line2D(
        [], [], marker="o", linestyle="none",
        color=ORANGE, markersize=4,
        label="Exclude IFN224"
    ),
    Line2D(
        [], [], marker="*", linestyle="none",
        color=BLACK, markersize=7,
        label="FDR < 0.05"
    )
]

fig.legend(
    handles=legend_handles,
    loc="upper left",
    bbox_to_anchor=(0.55, 0.111),
    fontsize=8,
    frameon=False,
    borderaxespad=0,
    ncol=2,
    columnspacing=0.8,
    handletextpad=0.4
)

txt(
    0.55, 0.046,
    "6/18 significant; all in RSV GPL6884 (|ρ| < 0.05).\n"
    "Architecture enrichment: 0/63 significant tests.",
    fontsize=8,
    va="bottom",
    color=BLACK
)

print("=== 9. TEXT GEOMETRY AUDIT ===")

fig.canvas.draw()
renderer = fig.canvas.get_renderer()

texts = list(fig.texts)

for ax in fig.axes:

    texts.extend(ax.texts)

    if ax.axison:

        texts.extend([
            ax.xaxis.label,
            ax.yaxis.label,
            ax.title
        ])

        texts.extend(ax.get_xticklabels())
        texts.extend(ax.get_yticklabels())

for legend in fig.legends:
    texts.extend(legend.get_texts())

boxes = []

for t in texts:

    if not t.get_visible() or not t.get_text().strip():
        continue

    bb = t.get_window_extent(renderer)

    if bb.width > 0 and bb.height > 0:
        boxes.append((t.get_text(), bb))

W, H = fig.canvas.get_width_height()

out_of_canvas = [
    label for label, bb in boxes
    if (
        bb.x0 < -1 or bb.y0 < -1 or
        bb.x1 > W + 1 or bb.y1 > H + 1
    )
]

overlaps = []

for (label1, a), (label2, b) in combinations(boxes, 2):

    xx = min(a.x1, b.x1) - max(a.x0, b.x0)
    yy = min(a.y1, b.y1) - max(a.y0, b.y0)

    if xx > 2 and yy > 2 and xx * yy > 12:

        overlaps.append({
            "text1": label1,
            "text2": label2,
            "overlap_pixels2": float(xx * yy)
        })

geometry = {
    "text_objects": len(boxes),
    "out_of_canvas": len(out_of_canvas),
    "out_of_canvas_text": out_of_canvas,
    "overlapping_text_pairs": overlaps
}

write_json(
    OUT / "provenance/TEXT_GEOMETRY_AUDIT.json",
    geometry
)

print(json.dumps(geometry,indent=2))
for ext in ('pdf','svg','png'):
    fig.savefig(OUT/f'Figure6.{ext}',dpi=600 if ext=='png' else 150)
