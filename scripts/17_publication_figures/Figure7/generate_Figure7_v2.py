from pathlib import Path
from datetime import datetime, timezone

import hashlib
import json
import shutil

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import matplotlib.font_manager as fm

from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.text import Text
from PIL import Image

R = Path.cwd()
LOG = R / "runtime_test_logs/P3-04-F07-BCD"

O = (
    R / "results/session45_publication_revision/"
    "Figure7_SUBMISSION_v2"
)

H = (
    R / "logs/session44/B2-D-FREEZE/"
    "BLOCK2D_FINAL_FREEZE_v1.0/evidence/"
    "B2-D-II-B/historical_evidence"
)

SOURCES = {
    "protein_gene": H / (
        "PROTEOMIC/"
        "Influenza-P01_frozen84_gene_level_validation_v1.0.tsv"
    ),
    "protein_assay": H / (
        "PROTEOMIC/"
        "Influenza-P01_frozen84_assay_level_validation_v1.0.tsv"
    ),
    "protein_summary": H / (
        "PROTEOMIC/"
        "Influenza-P01_frozen84_validation_summary_v1.0.tsv"
    ),
    "cell_gene": H / (
        "CELLULAR/"
        "GSE283746_frozen170_celltype_validation_master.tsv.gz"
    ),
    "cell_summary": H / (
        "CELLULAR/"
        "GSE283746_frozen170_celltype_validation_summary.tsv"
    )
}

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()

def read(p):
    return pd.read_csv(p, sep="\t", low_memory=False)

def bool_col(s):
    values = s.astype(str).str.lower().str.strip()
    assert values.isin(["true", "false", "1", "0"]).all()
    return values.isin(["true", "1"])

print("=== 2. LOAD SCIENTIFIC AUTHORITIES ===")

hashes = {}

for k, p in SOURCES.items():
    assert p.is_file(), p
    hashes[k] = sha(p)
    print("VERIFIED:", p.name)

protein = read(SOURCES["protein_gene"])
assay = read(SOURCES["protein_assay"])
ps = read(SOURCES["protein_summary"])
cell = read(SOURCES["cell_summary"])
cm = read(SOURCES["cell_gene"])

assert len(protein) == 84
assert protein.gene_symbol.nunique() == 84
assert len(assay) == 99
assert len(cell) == 44
assert len(cm) == 1870

assert len(ps[ps.group == "ALL_84"]) == 1
overall = ps[ps.group == "ALL_84"].iloc[0]

assert int(overall.n_genes) == 84
assert int(overall.n_direction_concordant) == 54
assert int(overall.concordant_FDR) == 22
assert int(overall.discordant_FDR) == 6

print("Proteomic genes:", len(protein))
print("Proteomic assay records:", len(assay))

print("=== 3. PREPARE ALL FOUR PANELS ===")

coverage = pd.DataFrame({
    "class": [
        "Shared core",
        "IAV-amplified",
        "RSV-amplified",
        "All genes"
    ],
    "architecture_total": [130, 37, 3, 170],
    "measured": [
        int(ps.loc[ps.group == "shared_core", "n_genes"].iloc[0]),
        int(ps.loc[ps.group == "influenza_amplified", "n_genes"].iloc[0]),
        int(ps.loc[ps.group == "RSV_amplified", "n_genes"].iloc[0]),
        84
    ]
})

assert coverage.measured.tolist() == [71, 12, 1, 84]

coverage["not_measured"] = (
    coverage.architecture_total - coverage.measured
)

protein["direction_concordant"] = bool_col(
    protein.gene_direction_concordant
)

protein["strong_support"] = (
    protein.validation_category.astype(str)
    .eq("PROTEIN_CONCORDANT_FDR")
)

protein["all_assays_significant"] = bool_col(
    protein.all_assays_FDR05
)

assert protein.direction_concordant.sum() == 54

x = protein.transcript_logFC.to_numpy(dtype=float)
y = protein.protein_median_logFC.to_numpy(dtype=float)

assert np.isfinite(x).all()
assert np.isfinite(y).all()

rho_audit, p_audit = spearmanr(x, y)

rho_matches = bool(
    np.isclose(rho_audit, float(overall.spearman_rho))
)

print("Protein coverage:")
print(coverage.to_string(index=False))

print("Frozen protein Spearman rho:", overall.spearman_rho)
print("Plotted-scale correlation agrees:", rho_matches)

c = cell.loc[cell["class"] == "ALL_170"].copy()

assert len(c) == 11
assert c.cell_type.nunique() == 11

c = c.sort_values(
    ["evaluable", "cell_type"],
    ascending=[False, True]
).reset_index(drop=True)

c["significant_concordant"] = (
    c.FDR05_and_both_microarray_direction
)

c["other_concordant"] = (
    c.direction_matches_both -
    c.significant_concordant
)

c["other_evaluable"] = (
    c.evaluable -
    c.direction_matches_both
)

c["not_evaluable"] = 170 - c.evaluable

columns = [
    "significant_concordant",
    "other_concordant",
    "other_evaluable",
    "not_evaluable"
]

assert (c[columns] >= 0).all().all()
assert (c[columns].sum(axis=1) == 170).all()

matrix = c[
    ["spearman_rho_GPL6884", "spearman_rho_GPL10558"]
].to_numpy(dtype=float)

assert matrix.shape == (11, 2)
assert np.isfinite(matrix).all()

print(c[[
    "cell_type",
    "evaluable",
    "direction_matches_both",
    "significant_concordant"
]].to_string(index=False))

print("=== 4. REGISTER PUBLICATION FONT ===")

for name in ["arial.ttf", "arialbd.ttf"]:
    p = Path("/mnt/c/Windows/Fonts") / name
    assert p.exists(), p
    fm.fontManager.addfont(str(p))

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 8,
    "axes.labelsize": 8,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.7,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.facecolor": "white",
    "figure.facecolor": "white"
})

BLUE = "#24618A"
DARK_BLUE = "#174668"
LIGHT_BLUE = "#89B5CA"
GRAY = "#DCE1E4"
PALE = "#F0F0F0"
ORANGE = "#BD642B"

print("=== 5. GENERATE FOUR-PANEL FIGURE ===")

fig = plt.figure(figsize=(7, 8.5), dpi=150)

def heading(letter, title, x, y):
    fig.text(x, y, letter, fontsize=13,
             fontweight="bold", va="top")
    fig.text(x + 0.045, y, title, fontsize=9.5,
             fontweight="bold", va="top")

heading("A", "Proteomic coverage", 0.025, 0.975)
heading("B", "Transcript–protein correspondence", 0.505, 0.975)
heading("C", "Cellular expression correlations", 0.025, 0.515)
heading("D", "Cellular concordance", 0.505, 0.515)


# PANEL A — NORMALIZED PROTEOMIC COVERAGE

axA = fig.add_axes([0.175, 0.670, 0.285, 0.215])

a = coverage.copy()

a["coverage_pct"] = (
    100 * a.measured / a.architecture_total
)

yy = np.arange(len(a))

axA.barh(
    yy, np.full(len(a), 100),
    color="#DCE4E9", height=0.58,
    linewidth=0
)

axA.barh(
    yy, a.coverage_pct,
    color=BLUE, height=0.58,
    linewidth=0
)

for i, row in a.iterrows():

    axA.text(
        104, i,
        f"{row.measured}/{row.architecture_total}",
        va="center", ha="left",
        fontsize=7.3,
        fontweight="bold"
    )

    axA.text(
        row.coverage_pct / 2, i,
        f"{row.coverage_pct:.0f}%",
        ha="center", va="center",
        color="white", fontsize=7,
        fontweight="bold"
    )

axA.set_yticks(yy, a["class"])
axA.invert_yaxis()
axA.set_xlim(0, 125)

axA.set_xticks(
    [0, 25, 50, 75, 100],
    ["0", "25", "50", "75", "100"]
)

axA.set_xlabel("Proteomic coverage (%)")
axA.tick_params(axis="y", length=0)

axA.spines["left"].set_visible(False)

fig.legend(
    handles=[
        Patch(facecolor=BLUE, label="Measured"),
        Patch(facecolor="#DCE4E9", label="Not measured")
    ],
    loc="upper left",
    bbox_to_anchor=(0.095, 0.625),
    frameon=False,
    fontsize=7.5,
    ncol=2
)

fig.text(
    0.075, 0.910,
    "84 of 170 genes measured",
    fontsize=8.5, fontweight="bold",
    color=DARK_BLUE
)

fig.text(
    0.075, 0.578,
    "Influenza plasma proteomics",
    fontsize=7.5, color="#555555"
)

# PANEL B — TRANSCRIPT–PROTEIN EFFECTS

axB = fig.add_axes([0.610, 0.670, 0.325, 0.215])

for concordant, color in [(True, BLUE), (False, ORANGE)]:
    for signif, marker in [(False, "o"), (True, "*")]:

        m = (
            protein.direction_concordant.eq(concordant)
            & protein.all_assays_significant.eq(signif)
        )

        axB.scatter(
            protein.loc[m, "transcript_logFC"],
            protein.loc[m, "protein_median_logFC"],
            color=color,
            marker=marker,
            s=34 if signif else 15,
            edgecolors="white",
            linewidths=0.35,
            zorder=4
        )

xmin, xmax = axB.get_xlim()
ymin, ymax = axB.get_ylim()

from matplotlib.patches import Rectangle

for xa, xb, ya, yb, color in [
    (xmin, 0, ymin, 0, "#EAF2F7"),
    (0, xmax, 0, ymax, "#EAF2F7"),
    (xmin, 0, 0, ymax, "#FAF0E9"),
    (0, xmax, ymin, 0, "#FAF0E9")
]:

    axB.add_patch(
        Rectangle(
            (xa, ya), xb-xa, yb-ya,
            facecolor=color, edgecolor="none",
            zorder=0
        )
    )

axB.set_xlim(xmin, xmax)
axB.set_ylim(ymin, ymax)

axB.axhline(
    0, color="#929292",
    linewidth=0.65, zorder=2
)

axB.axvline(
    0, color="#929292",
    linewidth=0.65, zorder=2
)

axB.set_xlabel("Discovery RNA logFC")
axB.set_ylabel("Median protein logFC")

fig.text(
    0.545, 0.910,
    "54/84 directionally concordant",
    fontsize=8.5,
    fontweight="bold",
    color=DARK_BLUE
)

fig.legend(
    handles=[
        Line2D([0], [0], marker="o",
               linestyle="", color=BLUE,
               label="Concordant", markersize=5),
        Line2D([0], [0], marker="o",
               linestyle="", color=ORANGE,
               label="Discordant", markersize=5)
    ],
    loc="upper left",
    bbox_to_anchor=(0.54, 0.625),
    frameon=False,
    fontsize=7.3,
    ncol=2
)

fig.legend(
    handles=[
        Line2D([0], [0], marker="*",
               linestyle="", color="#333333",
               label="All assays FDR < 0.05",
               markersize=7)
    ],
    loc="upper left",
    bbox_to_anchor=(0.54, 0.600),
    frameon=False,
    fontsize=7.3
)

fig.text(
    0.545, 0.550,
    "Blood RNA and plasma protein are\n"
    "different molecular compartments.",
    fontsize=7.2,
    color="#555555"
)

# PANEL C — CELLULAR CORRELATIONS

axC = fig.add_axes([0.200, 0.155, 0.245, 0.310])

im = axC.imshow(
    matrix,
    cmap="Blues",
    vmin=0,
    vmax=1,
    aspect="auto",
    interpolation="nearest"
)

assert (matrix >= 0).all()
assert (matrix <= 1).all()

axC.set_xticks(
    [0, 1], ["GPL6884", "GPL10558"]
)

axC.set_yticks(
    np.arange(len(c)), c.cell_type
)

axC.tick_params(length=0)
axC.xaxis.tick_top()

for i in range(matrix.shape[0]):
    for j in range(matrix.shape[1]):

        v = matrix[i, j]

        rgba = im.cmap(im.norm(v))

        luminance = (
            0.2126 * rgba[0]
            + 0.7152 * rgba[1]
            + 0.0722 * rgba[2]
        )

        axC.text(
            j, i, f"{v:.2f}",
            ha="center", va="center",
            fontsize=7.5,
            fontweight="bold",
            color="white" if luminance < 0.54 else "#111111"
        )

axC.set_xticks(
    np.arange(-0.5, 2, 1), minor=True
)

axC.set_yticks(
    np.arange(-0.5, len(c), 1), minor=True
)

axC.grid(
    which="minor",
    color="white",
    linewidth=0.85
)

axC.tick_params(which="minor", length=0)

for spine in axC.spines.values():
    spine.set_visible(False)

cb = fig.add_axes([0.205, 0.112, 0.230, 0.013])

bar = fig.colorbar(
    im, cax=cb, orientation="horizontal"
)

bar.set_ticks([0, 0.5, 1])
bar.set_label("Spearman ρ", fontsize=7.5)
bar.ax.tick_params(labelsize=7)

fig.text(
    0.075, 0.055,
    "GSE283746: RSV versus healthy.",
    fontsize=7.3, color="#555555"
)

# PANEL D — CELLULAR CONCORDANCE

axD = fig.add_axes([0.700, 0.155, 0.255, 0.310])

positions = np.arange(len(c))
left = np.zeros(len(c))

categories = [
    ("significant_concordant", "#174668"),
    ("other_concordant", "#77AEC6"),
    ("other_evaluable", "#B9C5CC"),
    ("not_evaluable", "#F1F2F3")
]

for name, color in categories:

    values = c[name].to_numpy()

    axD.barh(
        positions, values,
        left=left,
        height=0.72,
        color=color,
        edgecolor="white",
        linewidth=0.4
    )

    left += values

for i, n in enumerate(c.significant_concordant):

    axD.text(
        n/2, i, str(int(n)),
        ha="center", va="center",
        color="white",
        fontsize=7,
        fontweight="bold"
    )

axD.set_xlim(0, 170)
axD.set_xticks([0, 50, 100, 150])
axD.set_ylim(len(c)-0.5, -0.5)

axD.set_yticks(positions, c.cell_type)
axD.tick_params(axis="y", length=0)
axD.set_xlabel("Number of genes")

axD.spines["left"].set_visible(False)

legend = [
    Patch(facecolor="#174668",
          label="FDR < 0.05 and concordant"),
    Patch(facecolor="#77AEC6",
          label="Other concordant"),
    Patch(facecolor="#B9C5CC",
          label="Other evaluable"),
    Patch(facecolor="#F1F2F3",
          label="Not evaluable")
]

fig.legend(
    handles=legend,
    loc="upper left",
    bbox_to_anchor=(0.545, 0.102),
    fontsize=7,
    frameon=False,
    ncol=2,
    columnspacing=0.8,
    handlelength=1.3
)

fig.text(
    0.545, 0.025,
    "Concordance requires agreement with both\n"
    "RSV microarray platforms.",
    fontsize=7.2,
    color="#555555"
)

# OUTPUT DIRECTORIES

O.mkdir(parents=True, exist_ok=False)

for sub in ["figures", "tables", "provenance", "scripts"]:
    (O / sub).mkdir()

print("=== 6. TEXT GEOMETRY AUDIT ===")

fig.canvas.draw()
renderer = fig.canvas.get_renderer()

objects = []

for t in fig.findobj(Text):
    if not t.get_visible() or not t.get_text().strip():
        continue

    box = t.get_window_extent(renderer)

    if box.width <= 0 or box.height <= 0:
        continue

    # Ignore unused off-axis tick artists.
    if t.axes is not None:
        axis = t.axes

        if t in axis.get_xticklabels():
            xt = t.get_position()[0]
            lo, hi = sorted(axis.get_xlim())
            if not lo - 1e-9 <= xt <= hi + 1e-9:
                continue

        if t in axis.get_yticklabels():
            yt = t.get_position()[1]
            lo, hi = sorted(axis.get_ylim())
            if not lo - 1e-9 <= yt <= hi + 1e-9:
                continue

    objects.append((t.get_text(), box))

out = []

for name, b in objects:
    if (
        b.x0 < -1 or b.y0 < -1
        or b.x1 > fig.bbox.width + 1
        or b.y1 > fig.bbox.height + 1
    ):
        out.append(name)

overlaps = []

for i, (n1, b1) in enumerate(objects):
    for n2, b2 in objects[i + 1:]:
        w = min(b1.x1, b2.x1) - max(b1.x0, b2.x0)
        h = min(b1.y1, b2.y1) - max(b1.y0, b2.y0)

        if w > 2 and h > 2 and w * h > 10:
            overlaps.append({
                "text1": n1,
                "text2": n2,
                "overlap_pixels2": float(w * h)
            })

geometry = {
    "text_objects": len(objects),
    "out_of_canvas": len(out),
    "out_of_canvas_text": out,
    "overlapping_text_pairs": overlaps
}

print(json.dumps(geometry, indent=2))

(O / "provenance/TEXT_GEOMETRY_AUDIT.json").write_text(
    json.dumps(geometry, indent=2)
)

print("=== 7. EXPORT PUBLICATION ARTWORK ===")

stem = "Figure7_SUBMISSION_v2_proteomic_cellular_evidence"

exports = []

for ext in ["pdf", "svg", "eps", "png", "tiff"]:

    p = O / "figures" / f"{stem}.{ext}"

    dpi = 300 if ext == "eps" else 600

    fig.savefig(
        p,
        dpi=dpi,
        facecolor="white",
        transparent=False
    )

    metadata = {}

    if ext in ["png", "tiff"]:
        with Image.open(p) as im:
            rgb = im.convert("RGB")

        if ext == "tiff":
            rgb.save(
                p,
                dpi=(600, 600),
                compression="tiff_lzw"
            )
        else:
            rgb.save(p, dpi=(600, 600))

        with Image.open(p) as im:
            assert im.mode == "RGB"
            assert im.size == (4200, 5100)

            metadata = {
                "pixels": list(im.size),
                "mode": im.mode,
                "dpi": [
                    float(v)
                    for v in im.info["dpi"]
                ]
            }

    record = {
        "format": ext,
        "path": str(p.relative_to(O)),
        "bytes": p.stat().st_size,
        "sha256": sha(p),
        "below_15_MB": p.stat().st_size < 15000000,
        **metadata
    }

    exports.append(record)
    print(json.dumps(record))

plt.close(fig)

print("=== 8. PRESERVE SOURCE AND PLOTTING DATA ===")

for k, p in SOURCES.items():

    target = O / "tables" / p.name
    shutil.copy2(p, target)

    assert sha(target) == hashes[k]
    assert sha(p) == hashes[k]

coverage.to_csv(
    O / "tables/FIGURE7A_PROTEOMIC_COVERAGE.tsv",
    sep="\t", index=False
)

protein.to_csv(
    O / "tables/FIGURE7B_PLOTTING_DATA.tsv",
    sep="\t", index=False
)

c.to_csv(
    O / "tables/FIGURE7CD_CELLULAR_PLOTTING_DATA.tsv",
    sep="\t", index=False
)

registry = pd.DataFrame([
    {
        "source": k,
        "path": str(p.relative_to(R)),
        "sha256": hashes[k]
    }
    for k, p in SOURCES.items()
])

registry.to_csv(
    O / "provenance/SOURCE_SHA256.tsv",
    sep="\t", index=False
)

pd.DataFrame(exports).to_csv(
    O / "provenance/ARTWORK_EXPORT_REGISTRY.tsv",
    sep="\t", index=False
)

shutil.copy2(
    Path(__file__),
    O / "scripts" / Path(__file__).name
)

summary = {
    "status": (
        "GENERATION_PASS_VISUAL_REVIEW_PENDING"
        if not overlaps and not out
        and all(e["below_15_MB"] for e in exports)
        else "GENERATION_COMPLETE_TECHNICAL_REVIEW_REQUIRED"
    ),
    "figure": 7,
    "version": "v2",
    "panels": 4,
    "width_inches": 7,
    "height_inches": 8.5,
    "font": "Arial",
    "raster_dpi": 600,
    "frozen_architecture": 170,
    "protein_measured_genes": 84,
    "protein_assay_records": 99,
    "protein_direction_concordant": 54,
    "protein_concordant_FDR": 22,
    "protein_discordant_FDR": 6,
    "protein_frozen_spearman_rho": float(overall.spearman_rho),
    "protein_plot_correlation_matches_frozen": rho_matches,
    "cellular_dataset": "GSE283746",
    "cellular_contrast": "RSV versus healthy",
    "cell_types": 11,
    "cellular_gene_context_records": 1870,
    "scientific_sources_verified": len(SOURCES),
    "scientific_sources_modified": 0,
    "new_inferential_analyses": 0,
    "text_objects": len(objects),
    "overlapping_text_pairs": len(overlaps),
    "out_of_canvas": len(out),
    "artwork_formats": len(exports),
    "all_exports_below_15_MB": all(
        e["below_15_MB"] for e in exports
    ),
    "visual_acceptance": False,
    "github_synchronized": False,
    "created_utc": datetime.now(timezone.utc).isoformat(),
    "exports": exports
}

(O / "provenance/FINAL_SUMMARY.json").write_text(
    json.dumps(summary, indent=2)
)

manifest = O / "provenance/OUTPUT_SHA256.txt"

manifest.write_text(
    "".join(
        f"{sha(p)}  {p.relative_to(O)}\n"
        for p in sorted(O.rglob("*"))
        if p.is_file() and p != manifest
    )
)

print("=== FINAL SUMMARY ===")
print(json.dumps(summary, indent=2))
print("OUTPUT:", O)
