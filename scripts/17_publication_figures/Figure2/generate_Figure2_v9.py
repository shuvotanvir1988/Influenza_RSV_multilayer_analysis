#!/usr/bin/env python3

from pathlib import Path
import argparse
import hashlib
import json
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.colors import (
    TwoSlopeNorm,
    LinearSegmentedColormap
)
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator, FixedLocator
from matplotlib.text import Text
from PIL import Image

parser = argparse.ArgumentParser()

parser.add_argument(
    "--root",
    type=Path,
    default=Path.home() / "Influenza_RSV_Project"
)

parser.add_argument(
    "--output",
    type=Path,
    default=None
)

args = parser.parse_args()

ROOT = args.root.resolve()

OUT = args.output or (
    ROOT / "results/session45_publication_revision/"
    "Figure2_SUBMISSION_v9"
)

OUT = OUT.resolve()

FIG = OUT / "figures"
TAB = OUT / "tables"
PROV = OUT / "provenance"

for p in [FIG, TAB, PROV]:
    p.mkdir(parents=True, exist_ok=True)

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()

print("=== 1. VERIFY SCIENTIFIC SOURCES ===")

recovery = json.loads(
    (ROOT / "runtime_test_logs/P3-04-F02-A/"
     "FINAL_SUMMARY.json").read_text()
)

assert recovery["status"] == "FIGURE2_SOURCE_RECOVERY_PASS"

sources = {}

def verify(path, expected):
    p = ROOT / path
    assert p.is_file(), p
    assert sha(p) == expected, p
    sources[str(path)] = expected
    print("VERIFIED:", path)
    return p

protected = pd.read_csv(
    ROOT / "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0/"
    "PROTECTED_SOURCE_SHA256.tsv",
    sep="\t"
)

assert len(protected) == 4

for r in protected.itertuples(index=False):
    verify(r.path, r.sha256)

de_tables = {}

for record in recovery["original_DE_tables"]:

    p = verify(
        record["path"],
        record["sha256"]
    )

    d = pd.read_csv(
        p,
        sep="\t",
        low_memory=False
    )

    assert len(d) == record["rows"]
    assert d["gene_symbol"].notna().all()
    assert d["gene_symbol"].is_unique

    assert np.isfinite(
        d[["logFC", "adj.P.Val"]].to_numpy()
    ).all()

    assert d["adj.P.Val"].between(0, 1).all()

    de_tables[p.name] = d

flu = de_tables[
    "GPL6884_InfluenzaA_vs_control_full_DE.tsv"
].copy()

rsv1 = de_tables[
    "GPL6884_RSV_acute_vs_control_full_DE.tsv"
].copy()

rsv2 = de_tables[
    "GPL10558_RSV_acute_vs_control_full_DE.tsv"
].copy()

direct = de_tables[
    "GPL6884_InfluenzaA_vs_RSVacute_full_DE.tsv"
].copy()

arch_path = (
    ROOT / "results/figure2_influenza_centered/"
    "frozen_submission_v5/tables/"
    "Figure2C_v8_replicated_170_gene_architecture.tsv"
)

arch = pd.read_csv(arch_path, sep="\t")

expected_counts = {
    "Shared core": 130,
    "Influenza-amplified": 37,
    "RSV-amplified": 3
}

assert len(arch) == 170
assert arch["gene_symbol"].is_unique

assert (
    arch["architecture_class"].value_counts().to_dict()
    == expected_counts
)

sig = flu["adj.P.Val"] < 0.05

assert int(sig.sum()) == 3501

assert int(
    (sig & flu["logFC"].abs().ge(0.5)).sum()
) == 1934

assert int(
    (sig & flu["logFC"].abs().ge(1.0)).sum()
) == 323

print("Scientific source verification: PASS")

print("\n=== 2. BUILD EXACT PLOTTING DATA ===")

plot = arch.copy()

for name, table in [
    ("IAV", flu),
    ("RSV_GPL6884", rsv1),
    ("RSV_GPL10558", rsv2),
    ("IAV_vs_RSV", direct)
]:

    sub = table[
        ["gene_symbol", "logFC", "adj.P.Val"]
    ].rename(columns={
        "logFC": name + "_logFC",
        "adj.P.Val": name + "_FDR"
    })

    plot = plot.merge(
        sub,
        on="gene_symbol",
        how="left",
        validate="one_to_one"
    )

assert len(plot) == 170
assert not plot.isna().any().any()

assert np.allclose(
    plot["flu_logFC"],
    plot["IAV_logFC"],
    rtol=0,
    atol=1e-10
)

assert np.allclose(
    plot["rsv6884_logFC"],
    plot["RSV_GPL6884_logFC"],
    rtol=0,
    atol=1e-10
)

assert np.allclose(
    plot["flu_FDR"],
    plot["IAV_FDR"],
    rtol=0,
    atol=1e-12
)

assert np.allclose(
    plot["rsv6884_FDR"],
    plot["RSV_GPL6884_FDR"],
    rtol=0,
    atol=1e-12
)

for col in [
    "IAV_FDR",
    "RSV_GPL6884_FDR",
    "RSV_GPL10558_FDR"
]:
    assert plot[col].lt(0.05).all()

for col in [
    "RSV_GPL6884_logFC",
    "RSV_GPL10558_logFC"
]:
    assert (
        np.sign(plot["IAV_logFC"])
        == np.sign(plot[col])
    ).all()

classes = list(expected_counts)

plot["class_order"] = (
    plot["architecture_class"]
    .map(dict(zip(classes, range(3))))
)

plot = plot.sort_values(
    ["class_order", "IAV_logFC", "gene_symbol"],
    ascending=[True, False, True]
).reset_index(drop=True)

plot["heatmap_row"] = np.arange(1, 171)

plot.to_csv(
    TAB / "FIGURE2_FROZEN170_PLOTTING_DATA.tsv",
    sep="\t",
    index=False
)

flu["minuslog10FDR"] = -np.log10(
    flu["adj.P.Val"].clip(
        lower=np.nextafter(0, 1)
    )
)

flu["plot_class"] = np.select(
    [
        sig & flu["logFC"].ge(0.5),
        sig & flu["logFC"].le(-0.5),
        sig
    ],
    [
        "Positive effect >= 0.5",
        "Negative effect <= -0.5",
        "FDR significant, smaller effect"
    ],
    default="Not FDR significant"
)

flu.to_csv(
    TAB / "FIGURE2A_VOLCANO_PLOTTING_DATA.tsv.gz",
    sep="\t",
    index=False,
    compression={
        "method": "gzip",
        "mtime": 0
    }
)

print("Volcano features:", len(flu))
print("Frozen architecture genes:", len(plot))
print("Cross-platform RSV records:", len(plot))
print("Heatmap dimensions: 170 x 4")

print("\n=== 3. REGISTER PUBLICATION FONT ===")

font_dir = Path("/mnt/c/Windows/Fonts")

for name in [
    "arial.ttf",
    "arialbd.ttf",
    "ariali.ttf",
    "arialbi.ttf"
]:
    p = font_dir / name
    if p.is_file():
        fm.fontManager.addfont(str(p))

font_path = fm.findfont(
    fm.FontProperties(family="Arial"),
    fallback_to_default=False
)

assert Path(font_path).is_file()

print("Selected font:", font_path)

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 9,
    "font.weight": "normal",
    "axes.labelsize": 10,
    "axes.labelweight": "bold",
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 8,
    "axes.linewidth": 1.0,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.cal": "Arial",
    "mathtext.sf": "Arial",
    "mathtext.tt": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white"
})

CORE = "#007D73"
FLU = "#B83E3E"
RSV = "#0072B2"
GRAY = "#AEB7C0"
DARK = "#233746"

colors = {
    "Shared core": CORE,
    "Influenza-amplified": FLU,
    "RSV-amplified": RSV
}

markers = {
    "Shared core": "o",
    "Influenza-amplified": "^",
    "RSV-amplified": "D"
}

print("\n=== 4. GENERATE FOUR-PANEL ARTWORK ===")

fig = plt.figure(
    figsize=(7.0, 8.5),
    dpi=150
)

# Fixed canvas positions preserve physical dimensions.

axA = fig.add_axes([0.12, 0.65, 0.34, 0.235])
axB = fig.add_axes([0.63, 0.65, 0.32, 0.235])
axC = fig.add_axes([0.12, 0.17, 0.34, 0.30])
axD = fig.add_axes([0.655, 0.145, 0.305, 0.325])

def heading(x, y, letter, title):

    fig.text(
        x, y, letter,
        fontsize=15,
        fontweight="bold",
        color=DARK,
        ha="left",
        va="center"
    )

    fig.text(
        x + 0.045, y, title,
        fontsize=10.5,
        fontweight="bold",
        color=DARK,
        ha="left",
        va="center"
    )

heading(
    0.025, 0.965, "A",
    "Influenza A response"
)

heading(
    0.525, 0.965, "B",
    "RSV replication"
)

heading(
    0.025, 0.515, "C",
    "Pathogen amplification"
)

heading(
    0.525, 0.515, "D",
    "Expression architecture"
)

# --------------------------------------------------
# PANEL A: Original influenza A differential expression
# --------------------------------------------------

volcano_styles = [
    ("Not FDR significant", GRAY, 3),
    ("FDR significant, smaller effect", "#64748B", 4),
    ("Negative effect <= -0.5", RSV, 6),
    ("Positive effect >= 0.5", FLU, 6)
]

for name, color, size in volcano_styles:

    sub = flu[flu["plot_class"].eq(name)]

    axA.scatter(
        sub["logFC"],
        sub["minuslog10FDR"],
        s=size,
        color=color,
        linewidths=0,
        rasterized=False
    )

axA.axhline(
    -np.log10(0.05),
    color=DARK,
    lw=0.8,
    ls="--"
)

for x in [-0.5, 0.5]:
    axA.axvline(
        x,
        color=DARK,
        lw=0.7,
        ls="--"
    )

axA.set_xlabel("log$_2$ fold change")
axA.set_ylabel(r"$-\log_{10}$ FDR")

axA.text(
    0.03, 0.96,
    "3,501 FDR < 0.05",
    transform=axA.transAxes,
    fontsize=8.5,
    fontweight="bold",
    va="top",
    ha="left",
    zorder=10,
    bbox={
        "facecolor": "white",
        "edgecolor": "none",
        "pad": 2.0
    }
)

# Label the most significant original feature.
top = flu.sort_values("adj.P.Val").iloc[0]

axA.annotate(
    top["gene_symbol"],
    xy=(top["logFC"], top["minuslog10FDR"]),
    xytext=(-8, -10),
    textcoords="offset points",
    ha="right",
    va="top",
    fontsize=8.5,
    fontweight="bold",
    arrowprops={
        "arrowstyle": "-",
        "lw": 0.7,
        "color": DARK
    }
)

axA.margins(x=0.10, y=0.10)


volcano_handles = [
    Line2D(
        [], [], marker="o", linestyle="none",
        color=FLU, markersize=4,
        label=r"FDR < 0.05, log$_2$FC >= 0.5"
    ),
    Line2D(
        [], [], marker="o", linestyle="none",
        color=RSV, markersize=4,
        label=r"FDR < 0.05, log$_2$FC <= -0.5"
    ),
    Line2D(
        [], [], marker="o", linestyle="none",
        color="#64748B", markersize=4,
        label="Significant, smaller effect"
    ),
    Line2D(
        [], [], marker="o", linestyle="none",
        color=GRAY, markersize=4,
        label="Not significant"
    )
]

axA.legend(
    handles=volcano_handles,
    loc="lower center",
    bbox_to_anchor=(0.5, 1.015),
    ncol=2,
    frameon=False,
    fontsize=6.8,
    handlelength=0.7,
    handletextpad=0.35,
    columnspacing=0.65,
    borderaxespad=0,
    labelspacing=0.4
)


# --------------------------------------------------
# PANELS B/C: Frozen gene architecture
# --------------------------------------------------

def architecture_scatter(ax, xcol, ycol):

    for cls in classes:

        sub = plot[
            plot["architecture_class"].eq(cls)
        ]

        ax.scatter(
            sub[xcol],
            sub[ycol],
            color=colors[cls],
            marker=markers[cls],
            s=15 if cls == "Shared core" else 24,
            edgecolors="white",
            linewidths=0.25,
            zorder=3
        )

    vals = plot[[xcol, ycol]].to_numpy()

    lo = min(0, vals.min()) - 0.25
    hi = max(0, vals.max()) + 0.25

    ax.plot(
        [lo, hi],
        [lo, hi],
        color="#667085",
        lw=0.9,
        ls="--",
        zorder=1
    )

    ax.axhline(0, color="#AAB2B9", lw=0.6)
    ax.axvline(0, color="#AAB2B9", lw=0.6)

    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)

    ax.set_aspect("equal", adjustable="box")

    ax.text(
        0.04, 0.96,
        "n = 170",
        transform=ax.transAxes,
        fontsize=8.5,
        fontweight="bold",
        va="top"
    )

architecture_scatter(
    axB,
    "RSV_GPL6884_logFC",
    "RSV_GPL10558_logFC"
)

axB.set_xlabel("GPL6884 log$_2$FC")
axB.set_ylabel("GPL10558 log$_2$FC")

architecture_scatter(
    axC,
    "RSV_GPL6884_logFC",
    "IAV_logFC"
)

axC.set_xlabel("RSV log$_2$FC")
axC.set_ylabel("Influenza A log$_2$FC")

# --------------------------------------------------
# PANEL D: Complete 170-gene effect-size heatmap
# --------------------------------------------------

heat_cols = [
    "IAV_logFC",
    "RSV_GPL6884_logFC",
    "RSV_GPL10558_logFC",
    "IAV_vs_RSV_logFC"
]

matrix = plot[heat_cols].to_numpy()

vmax = float(np.abs(matrix).max())

assert vmax > 0

heatmap_cmap = LinearSegmentedColormap.from_list(
    "publication_diverging",
    [
        "#073B75",
        "#0072B2",
        "#FFFFFF",
        "#D44B43",
        "#8B1424"
    ],
    N=256
)

im = axD.imshow(
    matrix,
    cmap=heatmap_cmap,
    norm=TwoSlopeNorm(
        vmin=-vmax,
        vcenter=0,
        vmax=vmax
    ),
    aspect="auto",
    interpolation="nearest",
    rasterized=False
)

axD.set_xticks(range(4))

axD.set_xticklabels(
    [
        "IAV",
        "RSV\n6884",
        "RSV\n10558",
        "IAV vs\nRSV"
    ],
    rotation=0,
    ha="center",
    va="top",
    rotation_mode="default"
)

axD.set_yticks([])
axD.tick_params(axis="x", length=0, pad=4, labelsize=8)

# Architecture class strip.

strip = fig.add_axes(
    [0.633, 0.145, 0.012, 0.325]
)

strip.imshow(
    plot["class_order"].to_numpy()[:, None],
    cmap=matplotlib.colors.ListedColormap(
        [CORE, FLU, RSV]
    ),
    vmin=0,
    vmax=2,
    aspect="auto",
    interpolation="nearest"
)

strip.axis("off")

for y in [129.5, 166.5]:

    axD.axhline(
        y,
        color="white",
        lw=1.2
    )

axD.text(
    -0.09,
    64.5,
    "130",
    transform=axD.get_yaxis_transform(),
    ha="right",
    va="center",
    color=CORE,
    fontsize=8.5,
    fontweight="bold"
)

axD.text(
    -0.09,
    148,
    "37",
    transform=axD.get_yaxis_transform(),
    ha="right",
    va="center",
    color=FLU,
    fontsize=8.5,
    fontweight="bold"
)

axD.text(
    -0.09,
    168,
    "3",
    transform=axD.get_yaxis_transform(),
    ha="right",
    va="center",
    color=RSV,
    fontsize=8.5,
    fontweight="bold"
)

cax = fig.add_axes(
    [0.715, 0.065, 0.185, 0.013]
)

cb = fig.colorbar(
    im,
    cax=cax,
    orientation="horizontal",
    ticks=[-vmax, 0, vmax]
)

cb.ax.set_xticklabels([
    f"{-vmax:.2f}",
    "0",
    f"{vmax:.2f}"
])

cb.ax.tick_params(labelsize=8, length=2)

cb.set_label(
    "log$_2$FC",
    fontsize=8.5,
    labelpad=1
)

# --------------------------------------------------
# Shared architecture legend
# --------------------------------------------------

handles = [
    Line2D(
        [], [],
        marker=markers[cls],
        linestyle="none",
        markerfacecolor=colors[cls],
        markeredgecolor=colors[cls],
        color=colors[cls],
        markersize=5.5,
        label=f"{cls} ({expected_counts[cls]})"
    )
    for cls in classes
]

fig.legend(
    handles=handles,
    loc="center",
    bbox_to_anchor=(0.5, 0.565),
    ncol=3,
    frameon=False,
    fontsize=8.5,
    handlelength=1.1,
    columnspacing=1.2,
    prop={
        "family": "Arial",
        "size": 8.5,
        "weight": "bold"
    }
)

for ax in [axA, axB, axC]:

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.xaxis.set_major_locator(
        MaxNLocator(nbins=5)
    )

    ax.yaxis.set_major_locator(
        MaxNLocator(nbins=5)
    )

    ax.tick_params(
        axis="both",
        width=0.9,
        length=3
    )

    for axis, limits in [
        (ax.xaxis, ax.get_xlim()),
        (ax.yaxis, ax.get_ylim())
    ]:

        lo, hi = sorted(limits)

        ticks = axis.get_majorticklocs()

        visible_ticks = [
            float(t) for t in ticks
            if lo <= t <= hi
        ]

        axis.set_major_locator(
            FixedLocator(visible_ticks)
        )

for ax in [axA, axB, axC, axD, cax]:

    for tick in (
        ax.get_xticklabels()
        + ax.get_yticklabels()
    ):
        tick.set_fontweight("bold")

# --------------------------------------------------
# Automated text geometry review
# --------------------------------------------------

print("\n=== 5. TEXT GEOMETRY AUDIT ===")

fig.canvas.draw()

renderer = fig.canvas.get_renderer()

objects = []

for t in fig.findobj(match=Text):

    if not t.get_visible():
        continue

    if t.axes is not None:
        if not t.axes.get_visible():
            continue

    if not t.get_text().strip():
        continue

    bb = t.get_window_extent(renderer)

    if bb.width <= 0 or bb.height <= 0:
        continue

    objects.append((t.get_text(), bb))

overlaps = []
outside = []

for i, (name, a) in enumerate(objects):

    if (
        a.x0 < -1 or a.y0 < -1
        or a.x1 > fig.bbox.width + 1
        or a.y1 > fig.bbox.height + 1
    ):
        outside.append(name)

    for name2, b in objects[i+1:]:

        iw = min(a.x1, b.x1) - max(a.x0, b.x0)
        ih = min(a.y1, b.y1) - max(a.y0, b.y0)

        if iw > 1 and ih > 1:

            overlaps.append({
                "text1": name,
                "text2": name2,
                "overlap_pixels2": float(iw * ih)
            })

geometry = {
    "text_objects": len(objects),
    "out_of_canvas": len(outside),
    "out_of_canvas_text": outside,
    "overlapping_text_pairs": overlaps
}

(PROV / "TEXT_GEOMETRY_AUDIT.json").write_text(
    json.dumps(geometry, indent=2) + "\n"
)

print(json.dumps(geometry, indent=2))

# --------------------------------------------------
# Export publication artwork
# --------------------------------------------------

print("\n=== 6. EXPORT ARTWORK ===")

stem = "Figure2_SUBMISSION_v9_gene_architecture"

exports = []

for ext in ["pdf", "svg", "eps", "png", "tiff"]:

    p = FIG / f"{stem}.{ext}"

    kwargs = {
        "dpi": 600,
        "facecolor": "white",
        "transparent": False
    }

    if ext == "tiff":

        kwargs["pil_kwargs"] = {
            "compression": "tiff_lzw"
        }

    fig.savefig(p, **kwargs)

    record = {
        "format": ext,
        "path": str(p.relative_to(OUT)),
        "bytes": p.stat().st_size,
        "sha256": sha(p),
        "below_15_MB": p.stat().st_size < 15000000
    }

    if ext in {"png", "tiff"}:

        with Image.open(p) as image:

            dpi = image.info.get("dpi", (0, 0))

            rgb = image.convert("RGB")

            if image.mode != "RGB":

                options = {"dpi": (600, 600)}

                if ext == "tiff":
                    options["compression"] = "tiff_lzw"

                rgb.save(p, **options)

        with Image.open(p) as image:

            assert image.size == (4200, 5100)
            assert image.mode == "RGB"

            dpi = image.info.get("dpi", (0, 0))

            assert all(
                abs(float(v) - 600) < 0.1
                for v in dpi
            )

            record.update({
                "pixels": list(image.size),
                "dpi": [float(v) for v in dpi],
                "mode": image.mode,
                "bytes": p.stat().st_size,
                "sha256": sha(p),
                "below_15_MB":
                    p.stat().st_size < 15000000
            })

    exports.append(record)

    print(json.dumps(record))

plt.close(fig)

pd.DataFrame(exports).to_csv(
    PROV / "ARTWORK_EXPORT_REGISTRY.tsv",
    sep="\t",
    index=False
)

print("\n=== 7. REVERIFY SCIENTIFIC INTEGRITY ===")

for path, expected in sources.items():

    assert sha(ROOT / path) == expected

pd.DataFrame([
    {"path": p, "sha256": h}
    for p, h in sorted(sources.items())
]).to_csv(
    PROV / "SOURCE_SHA256.tsv",
    sep="\t",
    index=False
)

geometry_pass = (
    len(overlaps) == 0
    and len(outside) == 0
)

size_pass = all(
    r["below_15_MB"]
    for r in exports
)

summary = {
    "status": (
        "GENERATION_PASS_VISUAL_REVIEW_PENDING"
        if geometry_pass and size_pass
        else "GENERATION_COMPLETE_CORRECTION_REQUIRED"
    ),
    "figure": 2,
    "version": "v9",
    "panels": 4,
    "width_inches": 7.0,
    "height_inches": 8.5,
    "raster_dpi": 600,
    "font": "Arial",
    "artwork_formats": len(exports),
    "all_exports_below_15_MB": size_pass,
    "protected_sources_verified": 4,
    "scientific_sources_verified": len(sources),
    "scientific_sources_modified": 0,
    "new_DE_models": 0,
    "frozen_architecture": len(plot),
    "architecture_classes": expected_counts,
    "volcano_features": len(flu),
    "influenza_FDR_significant": int(sig.sum()),
    "heatmap_rows": len(plot),
    "heatmap_columns": heat_cols,
    "heatmap_scale": "Original log2 fold change",
    "heatmap_color_limit": vmax,
    "heatmap_normalization": "Linear symmetric",
    "heatmap_palette": "publication_diverging",
    "heatmap_values_clipped": 0,
    "revision_type": "Cosmetic only",
    "text_objects": len(objects),
    "overlapping_text_pairs": len(overlaps),
    "out_of_canvas": len(outside),
    "visual_acceptance": False,
    "github_synchronized": False,
    "exports": exports
}

(PROV / "FINAL_SUMMARY.json").write_text(
    json.dumps(summary, indent=2) + "\n"
)

files = sorted(
    p for p in OUT.rglob("*")
    if p.is_file()
    and p.name != "OUTPUT_SHA256.txt"
)

(PROV / "OUTPUT_SHA256.txt").write_text(
    "".join(
        f"{sha(p)}  {p.relative_to(OUT)}\n"
        for p in files
    )
)

print("\n=== FINAL SUMMARY ===")
print(json.dumps(summary, indent=2))

print("\n=== FIGURE 2 v9 GENERATION COMPLETE ===")
print("OUTPUT:", OUT)

