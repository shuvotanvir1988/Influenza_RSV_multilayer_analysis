from pathlib import Path
from datetime import datetime, timezone
from itertools import combinations
import hashlib
import json
import shutil

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.colors import (
    LinearSegmentedColormap,
    Normalize,
    TwoSlopeNorm
)
from matplotlib.lines import Line2D
from matplotlib.colors import to_rgb

def opaque_on_white(color, alpha):
    rgb = np.asarray(to_rgb(color), dtype=float)
    return tuple(alpha * rgb + (1.0 - alpha))
from matplotlib.text import Text
from matplotlib.ticker import FixedLocator

from PIL import Image

ROOT = Path.cwd()
PREP = ROOT / "runtime_test_logs/P3-04-F04-B"

OUT = (
    ROOT / "results/session45_publication_revision/"
    "Figure4_SUBMISSION_v3"
)

assert not OUT.exists(), (
    "Output directory already exists; "
    "preserve previous generation."
)

for folder in [
    "figures", "tables", "provenance", "scripts"
]:
    (OUT / folder).mkdir(
        parents=True, exist_ok=True
    )

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(
            lambda: f.read(1048576), b""
        ):
            h.update(block)
    return h.hexdigest()

def boolean(s):
    x = s.astype(str).str.lower()
    assert x.isin(["true", "false"]).all()
    return x.eq("true")

def load(name):
    return pd.read_csv(
        PREP / name,
        sep="\t",
        low_memory=False
    )

print("=== 2. VERIFY SCIENTIFIC AUTHORITIES ===")

registry = load(
    "FIGURE4_SOURCE_AUTHORITY_REGISTRY.tsv"
)

assert len(registry) == 22

for r in registry.itertuples(index=False):
    assert sha(ROOT / r.path) == r.sha256, r.role

print("Scientific authorities: 22/22 PASS")

B1 = (
    ROOT / "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

protected = pd.read_csv(
    B1 / "PROTECTED_SOURCE_SHA256.tsv",
    sep="\t"
)

assert len(protected) == 4

for r in protected.itertuples(index=False):
    assert sha(ROOT / r.path) == r.sha256

print("Protected discovery sources: 4/4 PASS")

prep_summary = json.loads(
    (PREP / "FINAL_SUMMARY.json").read_text()
)

assert prep_summary[
    "figure_generation_authorized"
]

assert prep_summary[
    "status"
] == "FIGURE4_PANEL_PREPARATION_PASS"

print("=== 3. LOAD EXACT PLOTTING DATA ===")

names = [
    "FIGURE4A_IFN220_SAMPLE_DATA.tsv",
    "FIGURE4A_GROUP_SUMMARY.tsv",
    "FIGURE4B_RETENTION_DATA.tsv",
    "FIGURE4B_GENE_LEVEL_EVIDENCE.tsv",
    "FIGURE4C_ROBUST_CANDIDATES.tsv",
    "FIGURE4D_FOCUSED_PLOTTING_DATA.tsv",
    "FIGURE4D_COMPLETE_FOCUSED_EVIDENCE.tsv"
]

for name in names:
    shutil.copy2(
        PREP / name,
        OUT / "tables" / name
    )

    assert sha(PREP / name) == sha(
        OUT / "tables" / name
    )

a = load(names[0])
b = load(names[2])
c = load(names[4])
d = load(names[5])

assert len(a) == 241
assert len(b) == 24
assert len(c) == 12
assert len(d) == 36

c["strict_priority_candidate"] = boolean(
    c.strict_priority_candidate
)

d["FDR05"] = boolean(d.FDR05)

assert c.strict_priority_candidate.sum() == 10

print("Plotting tables: 7/7 byte-identical PASS")

print("=== 4. REGISTER PUBLICATION FONT ===")

font_paths = [
    "/mnt/c/Windows/Fonts/arial.ttf",
    "/mnt/c/Windows/Fonts/arialbd.ttf",
    "/mnt/c/Windows/Fonts/ariali.ttf",
    "/mnt/c/Windows/Fonts/arialbi.ttf"
]

for name in font_paths:
    p = Path(name)
    if p.is_file():
        fm.fontManager.addfont(str(p))

font = fm.findfont(
    fm.FontProperties(family="Arial"),
    fallback_to_default=False
)

assert Path(font).is_file()

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 8,
    "font.weight": "normal",
    "axes.labelsize": 9,
    "axes.labelweight": "bold",
    "axes.linewidth": 0.75,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "xtick.major.width": 0.65,
    "ytick.major.width": 0.65,
    "xtick.major.size": 3,
    "ytick.major.size": 3,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "axes.unicode_minus": True,
    "savefig.facecolor": "white",
    "figure.facecolor": "white"
})

INK = "#172B3A"
NAVY = "#123A60"
BLUE = "#0072B2"
RED = "#B83E3E"
TEAL = "#007D73"
PURPLE = "#73529B"
GRAY = "#52616B"
LIGHT = "#E8EDF1"

print("Publication font: Arial")

print("=== 5. GENERATE FOUR-PANEL ARTWORK ===")

fig = plt.figure(
    figsize=(7.0, 8.5),
    dpi=150,
    facecolor="white"
)

def heading(letter, title, x, y):
    fig.text(
        x, y, letter,
        fontsize=13,
        fontweight="bold",
        color=INK,
        va="center"
    )
    fig.text(
        x + 0.037, y, title,
        fontsize=10.2,
        fontweight="bold",
        color=INK,
        va="center"
    )

def clean(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(colors=INK)
    ax.xaxis.label.set_color(INK)
    ax.yaxis.label.set_color(INK)

def bold_ticks(ax):
    for t in (
        ax.get_xticklabels()
        + ax.get_yticklabels()
    ):
        t.set_fontweight("bold")

# ==================================================
# PANEL A — IFN220 SAMPLE DISTRIBUTIONS
# ==================================================

heading(
    "A", "Platform-specific IFN response",
    0.035, 0.968
)

ax_a = fig.add_axes([
    0.105, 0.735, 0.855, 0.175
])

positions = [1, 2, 3, 4, 5, 6.65, 7.65]

labels = [
    "Healthy\n(n=31)",
    "IAV\n(n=16)",
    "RSV\n(n=107)",
    "RSV recovery\n(n=21)",
    "HRV\n(n=30)",
    "Healthy\n(n=8)",
    "RSV\n(n=28)"
]

colors = [
    GRAY, RED, BLUE,
    TEAL, PURPLE, GRAY, BLUE
]

rng = np.random.default_rng(20261201)

for i, (pos, color) in enumerate(
    zip(positions, colors), 1
):
    values = a.loc[
        a.display_order.eq(i),
        "IFN220_score"
    ].to_numpy()

    ax_a.boxplot(
        values,
        positions=[pos],
        widths=0.49,
        patch_artist=True,
        showfliers=False,
        manage_ticks=False,
        boxprops={
            "facecolor": "white",
            "edgecolor": color,
            "linewidth": 1.1
        },
        medianprops={
            "color": color,
            "linewidth": 1.6
        },
        whiskerprops={
            "color": color,
            "linewidth": 0.9
        },
        capprops={
            "color": color,
            "linewidth": 0.9
        }
    )

    jitter = rng.uniform(
        -0.19, 0.19, len(values)
    )

    ax_a.scatter(
        pos + jitter,
        values,
        s=7,
        color=opaque_on_white(color, 0.65),
        alpha=1.0,
        edgecolors="none",
        zorder=3
    )

ax_a.axhline(
    0, color="#A0AAB2",
    linewidth=0.65,
    linestyle="--",
    zorder=0
)

ax_a.axvline(
    5.82, color="#B8C2C9",
    linewidth=0.8,
    linestyle=":"
)

ax_a.set_xlim(0.4, 8.25)
ax_a.set_ylim(
    min(-2.65, float(a.IFN220_score.min()) - 0.15),
    max(3.25, float(a.IFN220_score.max()) + 0.15)
)

ax_a.set_xticks(positions)
ax_a.set_xticklabels(labels)

ax_a.set_yticks([-2, -1, 0, 1, 2, 3])
ax_a.set_ylabel("IFN220 score")

ax_a.text(
    3, 1.055, "GPL6884",
    transform=ax_a.get_xaxis_transform(),
    ha="center",
    fontsize=8.5,
    fontweight="bold",
    color=NAVY
)

ax_a.text(
    7.15, 1.055, "GPL10558",
    transform=ax_a.get_xaxis_transform(),
    ha="center",
    fontsize=8.5,
    fontweight="bold",
    color=NAVY
)

clean(ax_a)
bold_ticks(ax_a)

# ==================================================
# PANEL B — CONDITIONAL RETENTION
# ==================================================

heading(
    "B", "Retention after IFN conditioning",
    0.035, 0.653
)

ax_b = fig.add_axes([
    0.225, 0.430, 0.735, 0.175
])

strata = [
    "ALL_170",
    "Shared core",
    "Influenza-amplified",
    "RSV-amplified",
    "WITHIN_IFN224",
    "OUTSIDE_IFN224"
]

stratum_labels = [
    "All 170 genes",
    "Shared core",
    "IAV-amplified",
    "RSV-amplified",
    "Within IFN224",
    "Outside IFN224"
]

contrasts = [
    "flu", "rsv6884",
    "rsv10558", "flu_vs_rsv"
]

contrast_labels = [
    "IAV / healthy",
    "RSV / healthy\nGPL6884",
    "RSV / healthy\nGPL10558",
    "IAV / RSV"
]

matrix = np.full((6, 4), np.nan)
annotations = {}

for i, stratum in enumerate(strata):
    for j, contrast in enumerate(contrasts):

        q = b[
            b.stratum.eq(stratum)
            & b.contrast.eq(contrast)
        ]

        assert len(q) == 1

        r = q.iloc[0]

        denominator = int(r.original_FDR05)
        retained = int(r.retained)

        if denominator:
            matrix[i, j] = (
                100 * retained / denominator
            )

            annotations[i, j] = (
                f"{retained}/{denominator}"
            )

        else:
            annotations[i, j] = "N/A"

retention_cmap = (
    LinearSegmentedColormap.from_list(
        "retention",
        ["#EDF7F4", "#8ACBC0", TEAL]
    )
)

retention_cmap.set_bad("#D6DBDF")

im_b = ax_b.imshow(
    np.ma.masked_invalid(matrix),
    cmap=retention_cmap,
    norm=Normalize(0, 100),
    aspect="auto",
    interpolation="nearest"
)

for (i, j), label in annotations.items():

    value = matrix[i, j]

    color = (
        "white"
        if np.isfinite(value) and value >= 70
        else INK
    )

    ax_b.text(
        j, i, label,
        ha="center", va="center",
        fontsize=8,
        fontweight="bold",
        color=color
    )

ax_b.set_xticks(range(4))
ax_b.set_xticklabels(contrast_labels)

ax_b.set_yticks(range(6))
ax_b.set_yticklabels(stratum_labels)

ax_b.axhline(
    3.5,
    color=NAVY,
    linewidth=1.25,
    zorder=5
)

ax_b.xaxis.tick_top()

ax_b.tick_params(
    axis="both",
    length=0,
    pad=5
)

ax_b.set_xticks(
    np.arange(-0.5, 4, 1),
    minor=True
)

ax_b.set_yticks(
    np.arange(-0.5, 6, 1),
    minor=True
)

ax_b.grid(
    which="minor",
    color="white",
    linewidth=1.2
)

ax_b.tick_params(
    which="minor",
    bottom=False,
    left=False
)

for spine in ax_b.spines.values():
    spine.set_visible(False)

bold_ticks(ax_b)

cax_b = fig.add_axes([
    0.225, 0.404, 0.255, 0.010
])

cb_b = fig.colorbar(
    im_b,
    cax=cax_b,
    orientation="horizontal",
    ticks=[0, 50, 100]
)

cb_b.ax.tick_params(
    labelsize=7,
    length=2,
    pad=2
)

cb_b.outline.set_linewidth(0.5)

fig.text(
    0.505, 0.408,
    "Retention (%) among originally significant genes",
    fontsize=7.3,
    color=INK,
    va="center"
)

fig.text(
    0.505, 0.393,
    "N/A: no originally significant genes",
    fontsize=7,
    color=GRAY,
    va="center"
)

# ==================================================
# PANEL C — ROBUST DIRECT-CONTRAST CANDIDATES
# ==================================================

heading(
    "C", "Robust pathogen contrasts",
    0.035, 0.353
)

ax_c = fig.add_axes([
    0.155, 0.105, 0.295, 0.217
])

c = c.sort_values(
    "logFC_adjusted",
    ascending=False
).reset_index(drop=True)

for i, r in enumerate(
    c.itertuples(index=False)
):

    if r.frozen_gene_symbol == "TIMD4":
        ax_c.axhspan(
            i - 0.48,
            i + 0.48,
            facecolor="#E4F1F8",
            edgecolor="none",
            zorder=0
        )

    color = (
        RED if r.logFC_adjusted > 0
        else BLUE
    )

    color = opaque_on_white(
        color,
        1.0 if r.strict_priority_candidate else 0.55
    )

    alpha = 1.0

    # Sample-exclusion range, not a CI.

    ax_c.hlines(
        i - 0.23,
        r.minimum_logFC,
        r.maximum_logFC,
        color=color,
        linewidth=1.65,
        alpha=alpha,
        zorder=2
    )

    ax_c.vlines(
        [r.minimum_logFC, r.maximum_logFC],
        i - 0.30,
        i - 0.16,
        color=color,
        linewidth=0.9,
        zorder=2
    )

    ax_c.scatter(
        r.primary_logFC,
        i - 0.23,
        marker="o",
        s=16,
        facecolor="white",
        edgecolor=color,
        linewidth=1,
        alpha=alpha,
        zorder=3
    )

    ax_c.scatter(
        r.logFC_adjusted,
        i + 0.23,
        marker="D",
        s=15,
        facecolor=color,
        edgecolor=color,
        alpha=alpha,
        zorder=3
    )

ax_c.axvline(
    0,
    color="#A5AFB7",
    linewidth=0.75,
    linestyle="--"
)

gene_labels = [
    r.frozen_gene_symbol + (
        "" if r.strict_priority_candidate
        else "†"
    )
    for r in c.itertuples(index=False)
]

ax_c.set_yticks(range(12))
ax_c.set_yticklabels(gene_labels)

ax_c.set_ylim(11.65, -0.65)
effect_min = min(
    float(c.minimum_logFC.min()),
    float(c.logFC_adjusted.min())
)

effect_max = max(
    float(c.maximum_logFC.max()),
    float(c.logFC_adjusted.max())
)

ax_c.set_xlim(
    min(-1.35, effect_min - 0.06),
    max(1.05, effect_max + 0.06)
)

ax_c.xaxis.set_major_locator(
    FixedLocator([-1, -0.5, 0, 0.5, 1])
)

ax_c.set_xlabel(
    "IAV vs RSV log2 FC",
    labelpad=4
)

clean(ax_c)
bold_ticks(ax_c)

for tick in ax_c.get_yticklabels():
    if tick.get_text() == "TIMD4":
        tick.set_color(BLUE)
        tick.set_fontweight("bold")

legend_handles = [
    Line2D(
        [0], [0],
        color=GRAY,
        marker="o",
        markerfacecolor="white",
        linewidth=1.1,
        markersize=4,
        label="IFN220 + sample-exclusion range"
    ),
    Line2D(
        [0], [0],
        color=GRAY,
        marker="D",
        linestyle="none",
        markersize=4,
        label="IFN220 + composition PC3"
    )
]

fig.legend(
    handles=legend_handles,
    loc="lower left",
    bbox_to_anchor=(0.055, 0.029),
    frameon=False,
    fontsize=6.9,
    handlelength=1.8,
    borderaxespad=0,
    labelspacing=0.4
)

fig.text(
    0.055, 0.016,
    "† Mapping-limited; ranges are not CIs.",
    fontsize=6.7,
    color=GRAY
)

# ==================================================
# PANEL D — FOCUSED MODEL SENSITIVITY
# ==================================================

heading(
    "D", "Focused model sensitivity",
    0.505, 0.353
)

ax_d = fig.add_axes([
    0.675, 0.105, 0.285, 0.217
])

genes = ["IFI27", "IFI44", "TIMD4"]

models = [
    "Original",
    "IFN220",
    "IFN220 + PC3"
]

d_rows = [
    (gene, contrast)
    for gene in genes
    for contrast in contrasts
]

matrix_d = np.zeros((12, 3))
stars = {}

for i, (gene, contrast) in enumerate(d_rows):

    for j, model in enumerate(models):

        q = d[
            d.gene.eq(gene)
            & d.contrast.eq(contrast)
            & d.model.eq(model)
        ]

        assert len(q) == 1

        r = q.iloc[0]

        matrix_d[i, j] = r.logFC

        stars[i, j] = (
            "*" if r.FDR05 else ""
        )

limit = float(
    np.max(np.abs(matrix_d))
)

assert limit > 0

effect_cmap = (
    LinearSegmentedColormap.from_list(
        "signed_effect",
        [
            "#073B75",
            "#0072B2",
            "#FFFFFF",
            "#D44B43",
            "#8B1424"
        ]
    )
)

im_d = ax_d.imshow(
    matrix_d,
    cmap=effect_cmap,
    norm=TwoSlopeNorm(
        vmin=-limit,
        vcenter=0,
        vmax=limit
    ),
    aspect="auto",
    interpolation="nearest"
)

for i in range(12):
    for j in range(3):

        value = matrix_d[i, j]

        rgba = effect_cmap(
            im_d.norm(value)
        )

        rgb = np.asarray(rgba[:3])

        linear = np.where(
            rgb <= 0.04045,
            rgb / 12.92,
            ((rgb + 0.055) / 1.055) ** 2.4
        )

        luminance = float(
            np.dot(
                linear,
                [0.2126, 0.7152, 0.0722]
            )
        )

        color = (
            "white"
            if luminance < 0.179
            else "#111111"
        )

        ax_d.text(
            j, i,
            f"{value:.1f}{stars[i,j]}",
            ha="center",
            va="center",
            fontsize=7.2,
            fontweight="bold",
            color=color
        )

short_contrasts = {
    "flu": "IAV",
    "rsv6884": "RSV¹",
    "rsv10558": "RSV²",
    "flu_vs_rsv": "IAV/RSV"
}

ax_d.set_yticks(range(12))

ax_d.set_yticklabels([
    short_contrasts[contrast]
    for gene, contrast in d_rows
])

ax_d.set_xticks(range(3))

ax_d.set_xticklabels([
    "Original",
    "IFN220",
    "+PC3"
])

ax_d.xaxis.tick_top()

ax_d.tick_params(
    axis="both",
    length=0,
    pad=3
)

for i, gene in enumerate(genes):

    ax_d.text(
        -0.59,
        i * 4 + 1.5,
        gene,
        transform=ax_d.get_yaxis_transform(),
        rotation=0,
        ha="center",
        va="center",
        fontsize=8,
        fontweight="bold",
        color=BLUE if gene == "TIMD4" else INK
    )

for boundary in [3.5, 7.5]:

    ax_d.axhline(
        boundary,
        color=INK,
        linewidth=1.1
    )

ax_d.set_xticks(
    np.arange(-0.5, 3, 1),
    minor=True
)

ax_d.set_yticks(
    np.arange(-0.5, 12, 1),
    minor=True
)

ax_d.grid(
    which="minor",
    color="white",
    linewidth=0.7
)

ax_d.tick_params(
    which="minor",
    bottom=False,
    left=False
)

for spine in ax_d.spines.values():
    spine.set_visible(False)

bold_ticks(ax_d)

cax_d = fig.add_axes([
    0.690, 0.072, 0.255, 0.010
])

cb_d = fig.colorbar(
    im_d,
    cax=cax_d,
    orientation="horizontal",
    ticks=[-5, 0, 5]
)

cb_d.ax.tick_params(
    labelsize=7,
    length=2,
    pad=2
)

cb_d.outline.set_linewidth(0.5)

fig.text(
    0.8175, 0.039,
    "log2 FC; * FDR < 0.05",
    fontsize=7.1,
    ha="center",
    color=INK
)

fig.text(
    0.8175, 0.025,
    "¹ GPL6884; ² GPL10558",
    fontsize=6.8,
    ha="center",
    color=GRAY
)

fig.text(
    0.8175, 0.012,
    "Single-pathogen contrasts vs healthy",
    fontsize=6.7,
    ha="center",
    color=GRAY
)

# ==================================================
# TEXT GEOMETRY AUDIT
# ==================================================

print("=== 6. TEXT GEOMETRY AUDIT ===")

assert a.IFN220_score.between(
    *ax_a.get_ylim()
).all()

assert c.minimum_logFC.ge(
    ax_c.get_xlim()[0]
).all()

assert c.maximum_logFC.le(
    ax_c.get_xlim()[1]
).all()

assert c.logFC_adjusted.between(
    *ax_c.get_xlim()
).all()

fig.canvas.draw()

renderer = fig.canvas.get_renderer()

canvas_width, canvas_height = (
    fig.canvas.get_width_height()
)

objects = []

for t in fig.findobj(match=Text):

    if not t.get_visible():
        continue

    if not t.get_text().strip():
        continue

    bbox = t.get_window_extent(renderer)

    if bbox.width <= 0 or bbox.height <= 0:
        continue

    objects.append((t.get_text(), bbox))

outside = []

for label, bbox in objects:

    if (
        bbox.x0 < -0.5
        or bbox.y0 < -0.5
        or bbox.x1 > canvas_width + 0.5
        or bbox.y1 > canvas_height + 0.5
    ):
        outside.append(label)

overlaps = []

for (s1, b1), (s2, b2) in combinations(
    objects, 2
):

    w = min(b1.x1, b2.x1) - max(
        b1.x0, b2.x0
    )

    h = min(b1.y1, b2.y1) - max(
        b1.y0, b2.y0
    )

    if w > 1.5 and h > 1.5:

        overlaps.append({
            "text_1": s1,
            "text_2": s2,
            "overlap_width_px": float(w),
            "overlap_height_px": float(h)
        })

geometry = {
    "text_objects": len(objects),
    "out_of_canvas": len(outside),
    "out_of_canvas_text": outside,
    "overlapping_text_pairs": overlaps
}

(
    OUT / "provenance/"
    "TEXT_GEOMETRY_AUDIT.json"
).write_text(
    json.dumps(geometry, indent=2) + "\n"
)

print(json.dumps(geometry, indent=2))

# ==================================================
# EXPORT ALL PUBLICATION FORMATS
# ==================================================

print("=== 7. EXPORT ARTWORK ===")

stem = "Figure4_SUBMISSION_v3_IFN_conditioning"

exports = []

for fmt in [
    "pdf", "svg", "eps", "png", "tiff"
]:

    p = OUT / "figures" / f"{stem}.{fmt}"

    fig.savefig(
        p,
        format=fmt,
        dpi=300 if fmt == "eps" else 600,
        facecolor="white",
        transparent=False
    )

    record = {
        "format": fmt,
        "path": str(p.relative_to(OUT)),
        "export_dpi": 300 if fmt == "eps" else 600
    }

    if fmt in ["png", "tiff"]:

        with Image.open(p) as image:
            rgb = image.convert("RGB")

        kwargs = {"dpi": (600, 600)}

        if fmt == "tiff":
            kwargs["compression"] = "tiff_lzw"

        rgb.save(p, **kwargs)

        with Image.open(p) as image:

            assert image.mode == "RGB"

            assert image.size == (4200, 5100)

            assert all(
                abs(x - 600) < 0.1
                for x in image.info["dpi"]
            )

            if fmt == "tiff":
                assert image.info[
                    "compression"
                ] == "tiff_lzw"

            record.update({
                "pixels": list(image.size),
                "mode": image.mode,
                "dpi": [float(x) for x in image.info["dpi"]]
            })

    record.update({
        "bytes": p.stat().st_size,
        "sha256": sha(p),
        "below_15_MB": (
            p.stat().st_size < 15000000
        )
    })

    exports.append(record)

    print(json.dumps(record))

plt.close(fig)

pd.DataFrame(exports).to_csv(
    OUT / "provenance/"
    "ARTWORK_EXPORT_REGISTRY.tsv",
    sep="\t",
    index=False
)

# ==================================================
# FINAL SCIENTIFIC INTEGRITY
# ==================================================

print("=== 8. REVERIFY SCIENTIFIC INTEGRITY ===")

for r in registry.itertuples(index=False):
    assert sha(ROOT / r.path) == r.sha256

for r in protected.itertuples(index=False):
    assert sha(ROOT / r.path) == r.sha256

for name in names:
    assert sha(PREP / name) == sha(
        OUT / "tables" / name
    )

shutil.copy2(
    PREP / "FIGURE4_PANEL_SELECTION_PROTOCOL.json",
    OUT / "provenance/"
    "FIGURE4_PANEL_SELECTION_PROTOCOL.json"
)

registry.to_csv(
    OUT / "provenance/SOURCE_SHA256.tsv",
    sep="\t",
    index=False
)

shutil.copy2(
    Path(__file__),
    OUT / "scripts" / Path(__file__).name
)

technical_pass = (
    len(outside) == 0
    and len(overlaps) == 0
    and all(
        r["below_15_MB"] for r in exports
    )
)

summary = {
    "status": (
        "GENERATION_PASS_VISUAL_REVIEW_PENDING"
        if technical_pass
        else "GENERATION_COMPLETE_CORRECTION_REQUIRED"
    ),
    "figure": 4,
    "version": "v3",
    "panels": 4,
    "width_inches": 7.0,
    "height_inches": 8.5,
    "font": "Arial",
    "raster_dpi": 600,
    "EPS_embedded_raster_dpi": 300,
    "artwork_formats": 5,
    "scientific_sources_verified": 22,
    "protected_sources_verified": 4,
    "identical_plotting_tables": 7,
    "scientific_sources_modified": 0,
    "new_statistical_analyses": 0,
    "IFN220_samples": 241,
    "clinical_groups": 7,
    "retention_cells": 24,
    "robust_candidates": 12,
    "strict_candidates": 10,
    "focused_effect_FDR_cells": 36,
    "three_contrast_retained": 2,
    "outside_IFN224_three_contrast_retained": 0,
    "effect_color_limit": limit,
    "effect_values_clipped": 0,
    "sample_exclusion_ranges_are_CIs": False,
    "biological_IFN_independence_claim": False,
    "causal_claim": False,
    "independent_TIMD4_validation_claim": False,
    "text_objects": len(objects),
    "overlapping_text_pairs": len(overlaps),
    "out_of_canvas": len(outside),
    "visual_acceptance": False,
    "github_synchronized": False,
    "created_utc": datetime.now(
        timezone.utc
    ).isoformat(),
    "exports": exports
}

(
    OUT / "provenance/FINAL_SUMMARY.json"
).write_text(
    json.dumps(summary, indent=2) + "\n"
)

print("\n=== FINAL SUMMARY ===")
print(json.dumps(summary, indent=2))

print("\nOUTPUT:", OUT)

