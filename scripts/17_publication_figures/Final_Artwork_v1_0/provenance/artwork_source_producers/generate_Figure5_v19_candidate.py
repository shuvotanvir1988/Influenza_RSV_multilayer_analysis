#!/usr/bin/env python3

from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import re
import shutil
import textwrap

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import MaxNLocator
from matplotlib.text import Text
from matplotlib.lines import Line2D
from PIL import Image

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "candidate"
for sub in ["figures", "provenance"]: (OUT/sub).mkdir(parents=True, exist_ok=True)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
manifest = (ROOT/'data/CANONICAL_FREEZE_SHA256.txt').read_text().splitlines()
verified = []
for line in manifest:
    digest, rel = line.split(maxsplit=1)
    if rel.startswith('tables/'):
        p = ROOT/'data'/Path(rel).name
        assert sha(p)==digest, p
        verified.append(p.name)
assert len(verified)==10
print('Frozen tables verified:',len(verified))
def load(name): return pd.read_csv(ROOT/'data'/name,sep='\t')
def wrap(s,n=17): return "\n".join(textwrap.wrap(str(s),width=n))
a=load('FIGURE5A_CELLULAR_PLOTTING_DATA.tsv')
b=load('FIGURE5B_RETENTION_PLOTTING_DATA.tsv')
c13=load('FIGURE5C_FOCUSED13_PLOTTING_DATA.tsv')
paired=load('FIGURE5D_PAIRED378_PLOTTING_DATA.tsv')
assert len(c13)==13 and len(paired)==378
fdr_col='FDR'
effects=['flu_delta','rsv_delta','delta_activity_10558','flu_vs_rsv_delta']
fdrs=['flu_FDR','rsv_FDR','FDR_10558','flu_vs_rsv_FDR']
print("=== 7. REGISTER PUBLICATION FONT ===")

font_dir = Path("/mnt/c/Windows/Fonts")

for name in ["arial.ttf", "arialbd.ttf",
             "ariali.ttf", "arialbi.ttf"]:

    p = font_dir / name

    if p.exists():
        fm.fontManager.addfont(str(p))

family = "Arial" if any(f.name == "Arial" for f in fm.fontManager.ttflist) else "Liberation Sans"
font = fm.findfont(family, fallback_to_default=False)

plt.rcParams.update({
    "font.family": family,
    "font.size": 8,
    "axes.titlesize": 9,
    "axes.labelsize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
    "axes.linewidth": 0.7,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "axes.unicode_minus": False
})

print("Publication font:", font)

print("=== 8. GENERATE ALL FOUR PANELS ===")

fig = plt.figure(figsize=(7, 10.5), dpi=150)

blue = "#28669B"
orange = "#C65D21"
grey = "#777777"

# Explicit axes positions provide room for labels and legends.
axA = fig.add_axes([0.24, 0.68, 0.22, 0.24])
cbA = fig.add_axes([0.25, 0.585, 0.19, 0.012])

axB = fig.add_axes([0.56, 0.60, 0.42, 0.32])

axC = fig.add_axes([0.15, 0.17, 0.31, 0.31])
cbC = fig.add_axes([0.17, 0.105, 0.27, 0.012])

axD = fig.add_axes([0.59, 0.17, 0.32, 0.28])

def panel(letter, x, y, title):
    fig.text(x, y, letter, fontsize=14, fontweight="bold")
    fig.text(x + 0.055, y, title,
             fontsize=11, fontweight="bold")

panel("A", 0.025, 0.96, "Estimated cellular abundance")
panel("B", 0.525, 0.96, "Covariate sensitivity")
panel("C", 0.025, 0.525, "Inferred TF activity")
panel("D", 0.525, 0.525, "Matched regulon enrichment")

cmap = plt.get_cmap("RdBu_r").copy()
cmap.set_bad("#E8E8E8")

def heatmap(ax, values, labels, columns, cax, unit,
            fdr=None):

    values = np.asarray(values, dtype=float)

    limit = float(np.nanmax(np.abs(values)))
    limit = max(limit, 1e-8)

    im = ax.pcolormesh(
        np.ma.masked_invalid(values),
        cmap=cmap,
        norm=TwoSlopeNorm(
            vmin=-limit, vcenter=0, vmax=limit
        ),
        edgecolors="white",
        linewidth=0.35,
        shading="flat"
    )

    ax.set_xlim(0, values.shape[1])
    ax.set_ylim(values.shape[0], 0)

    ax.set_xticks(np.arange(values.shape[1]) + 0.5)
    ax.set_yticks(np.arange(values.shape[0]) + 0.5)

    ax.set_xticklabels(columns, rotation=90, fontsize=8)
    ax.set_yticklabels(labels, fontsize=8)

    ax.xaxis.tick_top()
    ax.tick_params(length=0, pad=3)

    if fdr is not None:
        for i, j in np.argwhere(
            np.isfinite(fdr) & (fdr < 0.05)
        ):
            ax.text(
                j + 0.5, i + 0.5, "*",
                ha="center", va="center",
                fontsize=8,
                color=(
                    "white"
                    if np.dot(
                        np.where(
                            np.array(cmap(im.norm(values[i, j]))[:3]) <= 0.04045,
                            np.array(cmap(im.norm(values[i, j]))[:3]) / 12.92,
                            ((np.array(cmap(im.norm(values[i, j]))[:3]) + 0.055)
                             / 1.055) ** 2.4
                        ),
                        [0.2126, 0.7152, 0.0722]
                    ) < 0.179
                    else "black"
                )
            )

    for spine in ax.spines.values():
        spine.set_visible(False)

    cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.set_ticks([-limit, 0, limit])
    cb.set_ticklabels([
        f"{-limit:.2g}", "0", f"{limit:.2g}"
    ])
    cb.ax.tick_params(labelsize=8, length=2)
    cb.set_label(unit, fontsize=8, labelpad=2)

    return limit

# Panel A: use the recorded effect, not estimated proportions.
am = a.pivot(
    index="cell_population",
    columns="context",
    values="effect"
)

af = a.pivot(
    index="cell_population",
    columns="context",
    values="FDR"
).reindex(index=am.index, columns=am.columns)

def compact_context(s):
    s = str(s)
    s = re.sub("InfluenzaA|Influenza A", "IAV", s,
               flags=re.I)
    s = re.sub("control", "Ctrl", s, flags=re.I)
    s = re.sub("acute", "", s, flags=re.I)
    s = s.replace("GPL", "").replace("_", " ")
    return " ".join(s.split())


desired_order = [
    "6884 Influenza vs Ctrl 6884",
    "6884 RSV vs Ctrl 6884",
    "10558 RSV vs Ctrl 10558",
    "6884 Influenza vs RSV 6884"
]

column_lookup = {
    compact_context(x): x for x in am.columns
}

assert set(column_lookup) == set(desired_order)

ordered_columns = [
    column_lookup[x] for x in desired_order
]

am = am.loc[:, ordered_columns]
af = af.loc[:, ordered_columns]

limit_A = heatmap(
    axA, am.to_numpy(),
    [wrap(x, 22) for x in am.index],
    [compact_context(x) for x in am.columns],
    cbA, "Model coefficient",
    af.to_numpy() if fdr_col else None
)

# Move comparison labels below the heatmap to avoid title collision.
axA.xaxis.tick_bottom()
axA.tick_params(axis="x", labelsize=8, pad=2)

compact_A = {
    "10558 RSV vs Ctrl 10558": "RSV\nvs Ctrl\n10558",
    "6884 Influenza vs RSV 6884": "IAV\nvs RSV\n6884",
    "6884 Influenza vs Ctrl 6884": "IAV\nvs Ctrl\n6884",
    "6884 RSV vs Ctrl 6884": "RSV\nvs Ctrl\n6884"
}

labels_A = [
    compact_A[compact_context(x)]
    for x in am.columns
]

axA.set_xticklabels(
    labels_A,
    rotation=0,
    fontsize=8,
    ha="center"
)


# Provide a separate lower position for the colorbar if necessary.
cbA.set_position([0.25, 0.595, 0.19, 0.012])

# Panel B: retain exact counts, rather than infer retention percentages.
axB.axis("off")

bb = b.pivot(
    index=["contrast", "model"],
    columns="stratum",
    values=["primary_retained", "adjusted_retained"]
)

models = list(bb.index)

contrast_map = {
    "flu": "IAV",
    "rsv6884": "RSV 6884",
    "rsv10558": "RSV 10558",
    "flu_vs_rsv": "IAV vs RSV"
}

axB.text(0.60, 1.00, "Genome-wide",
         ha="center", fontweight="normal",
         transform=axB.transAxes, fontsize=8)

axB.text(0.88, 1.00, "Frozen 170",
         ha="center", fontweight="normal",
         transform=axB.transAxes, fontsize=8)

for x, label in [(0.51, "P"), (0.68, "A"),
                 (0.82, "P"), (0.96, "A")]:
    axB.text(x, 0.91, label, ha="center",
             transform=axB.transAxes, fontsize=8)

def count_text(v):
    return "NA" if pd.isna(v) else f"{int(v):,}"

for i, (contrast, model) in enumerate(models):

    y = 0.82 - i * (0.68 / max(len(models), 1))

    label = contrast_map.get(contrast, contrast)

    axB.text(
        0.0, y, f"{label}\n{model}", va="center",
        transform=axB.transAxes, fontsize=8
    )

    values = [
        bb.loc[(contrast, model),
               ("primary_retained", "GENOME_WIDE")],
        bb.loc[(contrast, model),
               ("adjusted_retained", "GENOME_WIDE")],
        bb.loc[(contrast, model),
               ("primary_retained", "ALL_170")],
        bb.loc[(contrast, model),
               ("adjusted_retained", "ALL_170")]
    ]

    for x, val, color in zip(
        [0.51, 0.68, 0.82, 0.96],
        values,
        [grey, blue, grey, blue]
    ):
        axB.text(
            x, y, count_text(val), ha="center",
            va="center", color=color,
            transform=axB.transAxes, fontsize=8
        )

    axB.plot(
        [0, 1], [y - 0.06, y - 0.06],
        color="#D9D9D9", lw=0.5,
        transform=axB.transAxes
    )

axB.text(
    0, 0.01, "P: primary model; A: adjusted model",
    transform=axB.transAxes, fontsize=8
)

# Panel C: historical pathogen-biased set.
# The complete union of 42 is retained in the source-data table.
labels_C = [
    f"{r.TF} +" if r.frozen37 else str(r.TF)
    for r in c13.itertuples()
]

limit_C = heatmap(
    axC,
    c13[effects].to_numpy(dtype=float),
    labels_C,
    ["IAV", "RSV 6884", "RSV 10558", "IAV vs RSV"],
    cbC,
    "Difference in inferred TF activity",
    c13[fdrs].to_numpy(dtype=float)
)

fig.text(
    0.15, 0.028,
    "+ Member of the frozen 37-regulator set\n"
    "* FDR < 0.05 (panels A and C)",
    fontsize=8
)

axC.set_xticklabels(
    ["IAV", "RSV\n6884", "RSV\n10558", "IAV\nvs RSV"],
    rotation=0,
    fontsize=8,
    ha="center"
)

# Panel D: include every paired matched-enrichment test.
x = paired["enrichment_ratio_ALL"].to_numpy(dtype=float)
y = paired["enrichment_ratio_EXCLUDE_IFN224"].to_numpy(dtype=float)

vmin = min(float(x.min()), float(y.min()), 1.0)
vmax = max(float(x.max()), float(y.max()), 1.0)

pad = max((vmax - vmin) * 0.07, 0.01)
lims = (vmin - pad, vmax + pad)

axD.axvline(1, color="#BBBBBB", lw=0.7)
axD.axhline(1, color="#BBBBBB", lw=0.7)
axD.plot(lims, lims, "--", lw=0.8, color=grey)

for source, group in paired.groupby("source", sort=True):

    color = blue if "IAV" in source.upper() else orange
    label = "IAV screen" if "IAV" in source.upper() else "RSV screen"

    axD.scatter(
        group["enrichment_ratio_ALL"],
        group["enrichment_ratio_EXCLUDE_IFN224"],
        s=13, color=color, edgecolor="white",
        linewidth=0.25, label=label
    )

axD.set_xlim(lims)
axD.set_ylim(lims)

candidate_ticks = MaxNLocator(4).tick_values(*lims)

visible_ticks = [
    float(v) for v in candidate_ticks
    if lims[0] <= v <= lims[1]
]

assert len(visible_ticks) >= 2

axD.set_xticks(visible_ticks)
axD.set_yticks(visible_ticks)

axD.set_xlim(lims)
axD.set_ylim(lims)

axD.set_xlabel("Enrichment ratio: all genes")
axD.set_ylabel("Ratio after IFN224 exclusion")

axD.spines[["top", "right"]].set_visible(False)

axD.legend(
    loc="upper left",
    frameon=False,
    fontsize=8,
    markerscale=1.2
)

fig.text(
    0.59, 0.47,
    "42 regulators; 378 paired tests\n"
    "0/756 tests significant at FDR < 0.05",
    fontsize=8
)

fig.text(
    0.54, 0.065,
    "10,000 degree-matched permutations per test.\n"
    "Paired scopes are not independent tests of replication.",
    fontsize=8
)

print("=== 9. AUDIT TEXT GEOMETRY ===")

fig.canvas.draw()
renderer = fig.canvas.get_renderer()

boxes = []
outside = []

for obj in fig.findobj(Text):

    if not obj.get_visible() or not obj.get_text().strip():
        continue

    box = obj.get_window_extent(renderer)

    if box.width <= 0 or box.height <= 0:
        continue

    # Ignore locator-generated ticks that are not displayed.
    ax = obj.axes
    if ax is not None:
        ignored = False
        for axis in [ax.xaxis, ax.yaxis]:
            lo, hi = sorted(axis.get_view_interval())
            for tick in axis.get_major_ticks():
                if obj is tick.label1 or obj is tick.label2:
                    if not lo - 1e-8 <= tick.get_loc() <= hi + 1e-8:
                        ignored = True
        if ignored:
            continue

    boxes.append((obj.get_text(), box))

    if (
        box.x0 < -1 or box.y0 < -1
        or box.x1 > fig.bbox.width + 1
        or box.y1 > fig.bbox.height + 1
    ):
        outside.append(obj.get_text())

overlap_pairs = []

for i, (t1, b1) in enumerate(boxes):
    for t2, b2 in boxes[i+1:]:

        w = min(b1.x1, b2.x1) - max(b1.x0, b2.x0)
        h = min(b1.y1, b2.y1) - max(b1.y0, b2.y0)

        if w > 2 and h > 2 and w*h > 15:
            overlap_pairs.append({
                "text1": t1,
                "text2": t2,
                "overlap_pixels2": float(w*h)
            })

geometry = {
    "text_objects": len(boxes),
    "out_of_canvas": len(outside),
    "out_of_canvas_text": outside,
    "overlapping_text_pairs": overlap_pairs
}

(OUT / "provenance/TEXT_GEOMETRY_AUDIT.json").write_text(
    json.dumps(geometry, indent=2) + "\n"
)

print(json.dumps(geometry, indent=2))


for ext in ['pdf','svg','png']:
    fig.savefig(OUT/'figures'/('Figure5.'+ext),dpi=600,facecolor='white')
fig.savefig(ROOT/'preview.png',dpi=150,facecolor='white')
