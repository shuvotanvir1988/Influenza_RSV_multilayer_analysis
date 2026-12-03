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
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch
from matplotlib.text import Text
from matplotlib.ticker import MultipleLocator
from PIL import Image

ROOT = Path.cwd()

PREV = ROOT / "runtime_test_logs/P3-04-F03-B"

OUT = (
    ROOT / "results/session45_publication_revision/"
    "Figure3_SUBMISSION_v9"
)

FIG = OUT / "figures"
TAB = OUT / "tables"
PROV = OUT / "provenance"

for p in [FIG, TAB, PROV]:
    p.mkdir(parents=True, exist_ok=True)

STEM = "Figure3_SUBMISSION_v9_signature_pathways"

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()

def read(p):
    return pd.read_csv(
        p, sep="\t", low_memory=False
    )

def write(d, name):
    d.to_csv(TAB / name, sep="\t", index=False)

print("=== 2. VERIFY SCIENTIFIC SOURCES ===")

sources = read(
    PREV / "FIGURE3_SOURCE_AUTHORITY_REGISTRY.tsv"
)

assert len(sources) == 34

for r in sources.itertuples(index=False):
    p = ROOT / r.path
    assert p.is_file(), p
    assert sha(p) == r.sha256, p

protected = read(
    ROOT / "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0/"
    "PROTECTED_SOURCE_SHA256.tsv"
)

assert len(protected) == 4

for r in protected.itertuples(index=False):
    assert sha(ROOT / r.path) == r.sha256

print("Scientific authorities: 34/34 PASS")
print("Protected sources: 4/4 PASS")

print("\n=== 3. BUILD EXACT PANEL DATA ===")

a = read(
    PREV / "FIGURE3A_PUBLISHED_SIGNATURE_DATA.tsv"
)

b = read(
    PREV / "FIGURE3B_IFN_PARTITION_DATA.tsv"
)

c = read(
    PREV / "FIGURE3C_HALLMARK_DISPLAY_CANDIDATES.tsv"
).sort_values("display_order")

d = read(
    PREV /
    "RECOVERED_Figure3_SUBMISSION_v4_leading_edge_recurrence.tsv"
)

assert len(a) == 9
assert len(b) == 12
assert len(c) == 12
assert len(d) == 13

assert a["count"].sum() == 170
assert b["count"].sum() == 170

assert c.pathway.is_unique
assert d.leading_edge_gene.is_unique

assert d.pathways_containing_gene.ge(4).all()

assert dict(
    d.pathways_containing_gene.value_counts()
) == {4: 11, 5: 1, 6: 1}

assert int(
    d.loc[
        d.leading_edge_gene.eq("TRIM25"),
        "pathways_containing_gene"
    ].iloc[0]
) == 6

assert int(
    d.loc[
        d.leading_edge_gene.eq("ISG15"),
        "pathways_containing_gene"
    ].iloc[0]
) == 5

# Verify the original recurrence source and producer.
# Preserve the exact historical selection.

old = (
    ROOT / "results/figure3_influenza_centered/"
    "frozen_submission_v4"
)

old_table = (
    old / "tables/"
    "Figure3_SUBMISSION_v4_leading_edge_recurrence.tsv"
)

pd.testing.assert_frame_equal(
    d.reset_index(drop=True),
    read(old_table).reset_index(drop=True)
)

rec_path = (
    ROOT / "results/DS001_GSE38900/"
    "pathway_analysis/tables/robustness_audit/"
    "DS001_GSE38900_corrected_leading_edge_gene_recurrence.tsv"
)

rec = read(rec_path)

required = {
    "leading_edge_gene",
    "pathways_containing_gene",
    "median_pathway_NES"
}

assert required.issubset(rec.columns)

for row in d.itertuples(index=False):

    match = rec.loc[
        rec.leading_edge_gene.eq(row.leading_edge_gene)
        & rec.pathways_containing_gene.eq(
            row.pathways_containing_gene
        )
        & np.isclose(
            rec.median_pathway_NES,
            row.median_pathway_NES,
            rtol=1e-12,
            atol=1e-12
        )
    ]

    assert len(match) >= 1, row.leading_edge_gene

print("Historical leading-edge records: 13/13 PASS")

# Recover the exact original selection expression
# for provenance and subsequent legend verification.

producer = (
    old / "scripts/"
    "generate_Figure3_SUBMISSION_v4.py"
)

lines = producer.read_text().splitlines()

selection_excerpt = "\n".join(
    f"{i+1:04d}: {lines[i]}"
    for i in range(277, min(292, len(lines)))
)

print("\nOriginal recurrence selection:")
print(selection_excerpt)

(PROV / "HISTORICAL_RECURRENCE_SELECTION.txt").write_text(
    selection_excerpt + "\n"
)

d = d.sort_values(
    [
        "pathways_containing_gene",
        "median_pathway_NES",
        "leading_edge_gene"
    ],
    ascending=[False, False, True]
).reset_index(drop=True)

contrasts = [
    "IAV_vs_Healthy",
    "RSV6884_vs_Healthy",
    "RSV10558_vs_Healthy",
    "IAV_vs_RSV"
]

complete = read(
    PREV / "VERIFIED_COMPLETE_GSEA_RESULTS.tsv.gz"
)

hallmark = complete.loc[
    complete.collection.eq("Hallmark")
]

for contrast in contrasts:

    ref = hallmark.loc[
        hallmark.contrast.eq(contrast),
        ["pathway", "NES", "padj"]
    ]

    check = c.merge(
        ref, on="pathway", validate="one_to_one"
    )

    assert len(check) == 12

    assert np.allclose(
        check[f"{contrast}_NES"],
        check.NES,
        rtol=1e-12
    )

    assert np.allclose(
        check[f"{contrast}_FDR"],
        check.padj,
        rtol=1e-12
    )

print("Hallmark NES/FDR cells: 48/48 PASS")

write(a, "FIGURE3A_PUBLISHED_SIGNATURE_DATA.tsv")
write(b, "FIGURE3B_IFN_PARTITION_DATA.tsv")
write(c, "FIGURE3C_HALLMARK_DATA.tsv")
write(d, "FIGURE3D_LEADING_EDGE_DATA.tsv")

print("\n=== 4. REGISTER PUBLICATION FONT ===")

font_dir = Path("/mnt/c/Windows/Fonts")

for name in [
    "arial.ttf", "arialbd.ttf",
    "ariali.ttf", "arialbi.ttf"
]:
    p = font_dir / name
    assert p.is_file(), p
    font_manager.fontManager.addfont(str(p))

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 9,
    "axes.labelsize": 10,
    "axes.labelweight": "bold",
    "axes.linewidth": 0.8,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "axes.unicode_minus": True,
    "mathtext.fontset": "dejavusans"
})

INK = "#172B3A"
BLUE = "#0072B2"
RED = "#B83E3E"
TEAL = "#007D73"
GOLD = "#D99B32"
PURPLE = "#73529B"
ORANGE = "#B36B00"
GRAY = "#DCE2E8"

plt.rcParams["text.color"] = INK
plt.rcParams["axes.labelcolor"] = INK
plt.rcParams["xtick.color"] = INK
plt.rcParams["ytick.color"] = INK

print("Publication font: Arial")

print("\n=== 5. GENERATE FOUR-PANEL ARTWORK ===")

fig = plt.figure(figsize=(7, 8.5), dpi=150)

axA = fig.add_axes([0.17, 0.735, 0.30, 0.19])
axB = fig.add_axes([0.66, 0.735, 0.30, 0.19])

axC = fig.add_axes([0.245, 0.145, 0.265, 0.365])
axD = fig.add_axes([0.66, 0.16, 0.30, 0.35])

cax = fig.add_axes([0.275, 0.077, 0.205, 0.014])

def heading(letter, title, x, y):

    fig.text(
        x, y, letter,
        fontsize=15,
        fontweight="bold",
        ha="left", va="center"
    )

    fig.text(
        x + 0.038, y, title,
        fontsize=10.5,
        fontweight="bold",
        ha="left", va="center"
    )

heading("A", "Published signature overlap", 0.035, 0.96)
heading("B", "IFN reference membership", 0.525, 0.96)
heading("C", "Hallmark pathway responses", 0.035, 0.56)
heading("D", "IFN leading-edge recurrence", 0.525, 0.56)

classes = [
    "Shared core",
    "Influenza-amplified",
    "RSV-amplified"
]

short_classes = [
    "Core (130)",
    "IAV amp. (37)",
    "RSV amp. (3)"
]

def stacked_panel(ax, data, categories, colors):

    for i, cls in enumerate(classes):

        sub = data.loc[
            data.architecture.eq(cls)
        ].set_index("category")

        left = 0.0
        narrow_segments = []

        for category, color in zip(categories, colors):

            row = sub.loc[category]

            pct = float(row.percentage)
            count = int(row["count"])

            if count:

                ax.barh(
                    i, pct,
                    left=left,
                    height=0.42,
                    color=color,
                    edgecolor="white",
                    linewidth=0.55
                )

                if pct >= 11:

                    ax.text(
                        left + pct/2, i, str(count),
                        ha="center", va="center",
                        fontsize=8.5,
                        fontweight="bold",
                        color=(
                            INK if color in [GRAY, GOLD]
                            else "white"
                        )
                    )

                else:

                    narrow_segments.append(
                        (count, color)
                    )

            left += pct

        assert np.isclose(left, 100)

        # Narrow-segment counts appear beneath their
        # corresponding bar in legend-category order.
        # The colored backgrounds identify membership.

        for k, (count, color) in enumerate(narrow_segments):

            ax.text(
                4 + 16*k,
                i + 0.34,
                str(count),
                ha="center",
                va="center",
                fontsize=7.5,
                fontweight="bold",
                color=(
                    INK if color in [GRAY, GOLD]
                    else "white"
                ),
                bbox={
                    "boxstyle": "round,pad=0.15",
                    "facecolor": color,
                    "edgecolor": "none"
                }
            )

    ax.set_xlim(0, 100)
    ax.set_ylim(2.65, -0.50)

    ax.set_yticks(range(3))
    ax.set_yticklabels(
        short_classes, fontweight="bold"
    )

    ax.set_xticks([0, 50, 100])
    ax.set_xlabel("Genes (%)", labelpad=3)

    ax.tick_params(axis="y", length=0)

    for s in ["top", "right", "left"]:
        ax.spines[s].set_visible(False)

a_categories = [
    "STRICT_PRIOR_SIGNATURE_MATCH",
    "MAPPED_NON_STRICT_MATCH_ONLY",
    "NO_MATCH_IN_RECOVERED_SIGNATURES"
]

a_colors = [TEAL, GOLD, GRAY]

stacked_panel(
    axA, a, a_categories, a_colors
)

b_categories = [
    "IFN_ALPHA_ONLY",
    "IFN_GAMMA_ONLY",
    "IFN_ALPHA_GAMMA_SHARED",
    "OUTSIDE_IFN224"
]

b_colors = [BLUE, ORANGE, PURPLE, GRAY]

stacked_panel(
    axB, b, b_categories, b_colors
)

def legend(items, x, y):

    fig.legend(
        handles=[
            Patch(
                facecolor=color,
                edgecolor="none",
                label=label
            )
            for color, label in items
        ],
        loc="upper left",
        bbox_to_anchor=(x, y),
        bbox_transform=fig.transFigure,
        frameon=False,
        fontsize=8,
        handlelength=1.2,
        handleheight=0.9,
        labelspacing=0.55,
        borderaxespad=0
    )

legend([
    (TEAL, "Strict published match"),
    (GOLD, "Non-strict match only"),
    (GRAY, "No recovered match")
], 0.08, 0.675)

legend([
    (BLUE, "IFN-alpha only"),
    (ORANGE, "IFN-gamma only"),
    (PURPLE, "Both references"),
    (GRAY, "Outside IFN224")
], 0.57, 0.675)

# Panel C: original NES and original FDR.
# No normalization or clipping of numerical values.

nes = c[
    [f"{x}_NES" for x in contrasts]
].to_numpy(float)

q = c[
    [f"{x}_FDR" for x in contrasts]
].to_numpy(float)

assert nes.shape == (12, 4)
assert np.isfinite(nes).all()
assert np.isfinite(q).all()

limit = float(np.abs(nes).max())

cmap = LinearSegmentedColormap.from_list(
    "publication_diverging",
    [
        "#073B75",
        "#0072B2",
        "#FFFFFF",
        "#D44B43",
        "#8B1424"
    ]
)

im = axC.imshow(
    nes,
    cmap=cmap,
    vmin=-limit,
    vmax=limit,
    aspect="auto",
    interpolation="nearest"
)

labels = {
    "HALLMARK_INTERFERON_ALPHA_RESPONSE":
        "IFN-alpha response",
    "HALLMARK_INTERFERON_GAMMA_RESPONSE":
        "IFN-gamma response",
    "HALLMARK_E2F_TARGETS":
        "E2F targets",
    "HALLMARK_G2M_CHECKPOINT":
        "G2M checkpoint",
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB":
        "TNF/NF-kB signaling",
    "HALLMARK_IL6_JAK_STAT3_SIGNALING":
        "IL6/JAK/STAT3",
    "HALLMARK_OXIDATIVE_PHOSPHORYLATION":
        "Oxidative phosph.",
    "HALLMARK_MYC_TARGETS_V1":
        "MYC targets V1",
    "HALLMARK_HEME_METABOLISM":
        "Heme metabolism",
    "HALLMARK_KRAS_SIGNALING_UP":
        "KRAS signaling up",
    "HALLMARK_COAGULATION":
        "Coagulation",
    "HALLMARK_MYC_TARGETS_V2":
        "MYC targets V2"
}

assert set(c.pathway).issubset(labels)

axC.set_yticks(range(len(c)))
axC.set_yticklabels(
    [labels[p] for p in c.pathway],
    fontweight="bold",
    fontsize=8.5
)

axC.set_xticks(range(4))
axC.set_xticklabels(
    ["IAV", "RSV\n6884", "RSV\n10558", "IAV vs\nRSV"],
    rotation=0,
    fontsize=8,
    fontweight="bold"
)

axC.tick_params(length=0)

for i in range(nes.shape[0]):
    for j in range(nes.shape[1]):

        value = nes[i, j]

        marker = "*" if q[i, j] < 0.05 else ""

        axC.text(
            j, i,
            f"{value:.1f}{marker}",
            ha="center", va="center",
            fontsize=7.4,
            fontweight="bold",
            color=(
                "white"
                if (
                    0.2126 * cmap(im.norm(value))[0]
                    + 0.7152 * cmap(im.norm(value))[1]
                    + 0.0722 * cmap(im.norm(value))[2]
                ) < 0.53
                else INK
            )
        )

category_sequence = c["category"].tolist()

separator_positions = [
    i - 0.5
    for i in range(1, len(category_sequence))
    if category_sequence[i] != category_sequence[i-1]
]

for y in separator_positions:
    axC.axhline(
        y,
        color=INK,
        linewidth=1.0,
        zorder=5
    )

separator_audit = pd.DataFrame([
    {
        "row": i + 1,
        "pathway": c.iloc[i]["pathway"],
        "category": category_sequence[i],
        "separator_before": (
            i > 0
            and category_sequence[i] != category_sequence[i-1]
        )
    }
    for i in range(len(c))
])

separator_audit.to_csv(
    PROV / "HALLMARK_SEPARATOR_AUDIT.tsv",
    sep="\t",
    index=False
)

print("Hallmark separator positions:", separator_positions)

axC.set_xticks(
    np.arange(-0.5, 4, 1), minor=True
)

axC.set_yticks(
    np.arange(-0.5, 12, 1), minor=True
)

axC.grid(
    which="minor",
    color="white",
    linewidth=0.4
)

axC.tick_params(
    which="minor", length=0
)

cb = fig.colorbar(
    im,
    cax=cax,
    orientation="horizontal",
    ticks=[-3, 0, 3]
)

cb.ax.tick_params(labelsize=8, length=2)
cb.set_label("NES", fontsize=9, labelpad=1)

fig.text(
    0.035, 0.035,
    "* FDR < 0.05; first three contrasts vs healthy",
    fontsize=7.5,
    ha="left"
)

# Panel D: preserve original leading-edge recurrence.

y = np.arange(len(d))

axD.barh(
    y,
    d.pathways_containing_gene,
    height=0.65,
    color=BLUE,
    edgecolor="#174A70",
    linewidth=0.45
)

axD.set_yticks(y)

axD.set_yticklabels(
    d.leading_edge_gene,
    fontweight="bold",
    fontsize=9
)

axD.invert_yaxis()
axD.set_xlim(0, 6.9)
axD.set_xticks([0, 2, 4, 6])

axD.set_xlabel(
    "Pathways containing gene",
    fontsize=9,
    labelpad=5
)

for i, n in enumerate(d.pathways_containing_gene):

    axD.text(
        n + 0.13, i, str(n),
        ha="left", va="center",
        fontsize=8.5,
        fontweight="bold"
    )

axD.tick_params(axis="y", length=0)
axD.set_axisbelow(True)

axD.grid(
    axis="x",
    color="#DCE2E8",
    linewidth=0.55
)

for s in ["top", "right", "left"]:
    axD.spines[s].set_visible(False)

fig.text(
    0.66, 0.085,
    "Reactome IFN pathways\nIAV vs healthy; recurrence >= 4",
    fontsize=7.5,
    ha="left"
)

print("\n=== 6. TEXT GEOMETRY AUDIT ===")

fig.canvas.draw()

renderer = fig.canvas.get_renderer()

width, height = fig.canvas.get_width_height()

objects = []
outside = []
overlaps = []

for t in fig.findobj(Text):

    if not t.get_visible():
        continue

    if not t.get_text().strip():
        continue

    if t.axes is not None and not t.axes.get_visible():
        continue

    bbox = t.get_window_extent(renderer)

    if bbox.width <= 0 or bbox.height <= 0:
        continue

    objects.append((t.get_text(), bbox))

    if (
        bbox.x0 < -0.5
        or bbox.y0 < -0.5
        or bbox.x1 > width + 0.5
        or bbox.y1 > height + 0.5
    ):
        outside.append(t.get_text())

for (s1, b1), (s2, b2) in combinations(objects, 2):

    dx = min(b1.x1, b2.x1) - max(b1.x0, b2.x0)
    dy = min(b1.y1, b2.y1) - max(b1.y0, b2.y0)

    if dx > 0.5 and dy > 0.5:

        overlaps.append({
            "text1": s1,
            "text2": s2,
            "overlap_pixels2": float(dx * dy)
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

print("\n=== 7. EXPORT ARTWORK ===")

exports = []

for fmt in ["pdf", "svg", "eps", "png", "tiff"]:

    p = FIG / f"{STEM}.{fmt}"

    kwargs = {
        "dpi": 600,
        "facecolor": "white"
    }

    if fmt == "tiff":
        kwargs["pil_kwargs"] = {
            "compression": "tiff_lzw"
        }

    fig.savefig(p, **kwargs)

    if fmt in ["png", "tiff"]:

        with Image.open(p) as image:

            if image.mode != "RGB":
                rgb = image.convert("RGB")
            else:
                rgb = None

        if rgb is not None:

            save_kwargs = {"dpi": (600, 600)}

            if fmt == "tiff":
                save_kwargs["compression"] = "tiff_lzw"

            rgb.save(p, **save_kwargs)
            rgb.close()

    record = {
        "format": fmt,
        "path": str(p.relative_to(OUT)),
        "bytes": p.stat().st_size,
        "sha256": sha(p),
        "below_15_MB": p.stat().st_size < 15000000
    }

    if fmt in ["png", "tiff"]:

        with Image.open(p) as image:

            record.update({
                "pixels": list(image.size),
                "mode": image.mode,
                "dpi": [
                    float(x)
                    for x in image.info.get("dpi", (0, 0))
                ]
            })

            assert image.size == (4200, 5100)
            assert image.mode == "RGB"

            assert all(
                abs(v - 600) < 0.1
                for v in record["dpi"]
            )

    exports.append(record)
    print(json.dumps(record))

plt.close(fig)

pd.DataFrame(exports).to_csv(
    PROV / "ARTWORK_EXPORT_REGISTRY.tsv",
    sep="\t", index=False
)

print("\n=== 8. REVERIFY SCIENTIFIC INTEGRITY ===")

for r in sources.itertuples(index=False):
    assert sha(ROOT / r.path) == r.sha256

for r in protected.itertuples(index=False):
    assert sha(ROOT / r.path) == r.sha256

additional = pd.DataFrame([
    {
        "role": "Historical_recurrence_source",
        "path": str(rec_path.relative_to(ROOT)),
        "sha256": sha(rec_path),
        "bytes": rec_path.stat().st_size,
        "rows": len(rec)
    }
])

pd.concat(
    [sources, additional],
    ignore_index=True
).to_csv(
    PROV / "SOURCE_SHA256.tsv",
    sep="\t", index=False
)

size_pass = all(
    r["below_15_MB"] for r in exports
)

technical_pass = (
    size_pass
    and not outside
    and not overlaps
)

summary = {
    "status": (
        "GENERATION_PASS_VISUAL_REVIEW_PENDING"
        if technical_pass
        else "GENERATION_COMPLETE_CORRECTION_REQUIRED"
    ),
    "figure": 3,
    "version": "v9",
    "panels": 4,
    "width_inches": 7.0,
    "height_inches": 8.5,
    "raster_dpi": 600,
    "font": "Arial",
    "artwork_formats": len(exports),
    "all_exports_below_15_MB": size_pass,
    "scientific_sources_verified": len(sources),
    "protected_sources_verified": len(protected),
    "scientific_sources_modified": 0,
    "new_statistical_analyses": 0,
    "new_GSEA_models": 0,
    "frozen_architecture": 170,
    "strict_published_matches": 48,
    "IFN224_members": 47,
    "outside_IFN224": 123,
    "Hallmark_pathways": len(c),
    "Hallmark_NES_FDR_cells": 48,
    "leading_edge_genes": len(d),
    "leading_edge_threshold": 4,
    "NES_color_limit": limit,
    "NES_values_clipped": 0,
    "same_cohort_benchmarking": True,
    "independent_validation_claim": False,
    "biological_IFN_independence_claim": False,
    "novel_gene_claim": False,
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

(PROV / "FINAL_SUMMARY.json").write_text(
    json.dumps(summary, indent=2) + "\n"
)

manifest = PROV / "OUTPUT_SHA256.txt"

files = sorted(
    p for p in OUT.rglob("*")
    if p.is_file() and p != manifest
)

manifest.write_text(
    "".join(
        f"{sha(p)}  {p.relative_to(OUT)}\n"
        for p in files
    )
)

print("\n=== FINAL SUMMARY ===")
print(json.dumps(summary, indent=2))

print("\n=== FIGURE 3 v9 GENERATION COMPLETE ===")
print("OUTPUT:", OUT)
