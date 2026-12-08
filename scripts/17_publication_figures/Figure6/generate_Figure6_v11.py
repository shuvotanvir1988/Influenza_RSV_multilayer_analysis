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

ROOT = Path.cwd()

OUT = ROOT / (
    "results/session45_publication_revision/"
    "Figure6_SUBMISSION_v11"
)

TASK = ROOT / "runtime_test_logs/P3-04-F06-D"

B2C = ROOT / (
    "logs/session44/B2-C-FREEZE/"
    "BLOCK2C_FINAL_FREEZE_v1.0/evidence"
)

B2D = ROOT / (
    "logs/session44/B2-D-FREEZE/"
    "BLOCK2D_FINAL_FREEZE_v1.0/evidence"
)

for sub in ["figures", "tables", "provenance", "scripts"]:
    (OUT / sub).mkdir(parents=True, exist_ok=True)

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()

def read(p):
    return pd.read_csv(p, sep="\t", low_memory=False)

def save(df, name):
    df.to_csv(
        OUT / "tables" / name,
        sep="\t",
        index=False
    )

def truth(s):
    return (
        s.astype(str)
         .str.strip()
         .str.lower()
         .isin(["true", "1", "1.0"])
    )

def write_json(p, x):
    p.write_text(json.dumps(x, indent=2) + "\n")

print("=== 2. REGISTER SCIENTIFIC AUTHORITIES ===")

sources = {
    "seasonal":
        B2D / (
            "B2-D-II-B/historical_evidence/"
            "SEASONAL_INFLUENZA/"
            "SIG_four_season_frozen170_validation_master.tsv"
        ),

    "external170":
        B2C / "B2-C-III/FROZEN170_EXTERNAL_VALIDATION.tsv",

    "external118":
        B2D / "B2-D-I/STRICT118_EXTERNAL_VALIDATION.tsv",

    "external_summary":
        B2C / "B2-C-III/EXTERNAL_VALIDATION_SUMMARY.tsv",

    "strict118_summary":
        B2D / "B2-D-I/STRICT118_EXTERNAL_VALIDATION_SUMMARY.tsv",

    "strict10":
        B2C / "B2-C-III/STRICT10_EXTERNAL_VALIDATION.tsv",

    "rnaseq":
        B2D / "B2-D-IV-A/FINAL_RNASEQ_MODEL_AUTHORITY.tsv",

    "rnaseq_reconciliation":
        B2D / "B2-D-III-C/RNA_SEQ_NUMERICAL_RECONCILIATION.tsv",

    "functional":
        B2D / (
            "B2-D-III-B01-R01/"
            "GENOMEWIDE_FUNCTIONAL_ASSOCIATIONS.tsv"
        ),

    "architecture":
        B2D / (
            "B2-D-III-B02/"
            "M3_ARCHITECTURE_FUNCTIONAL_ENRICHMENT.tsv"
        ),

    "functional_summary":
        B2D / (
            "B2-D-III-C/"
            "FINAL_FUNCTIONAL_REGULATORY_TEST_SUMMARY.tsv"
        ),

    "claims":
        B2D / "B2-D-IV-A/FINAL_MANUSCRIPT_CLAIM_REGISTRY.tsv"
}

registry = []

for role, p in sources.items():
    assert p.is_file(), f"Missing authority: {p}"

    registry.append({
        "role": role,
        "path": str(p.relative_to(ROOT)),
        "sha256": sha(p)
    })

    print("VERIFIED:", role, p.name)

pd.DataFrame(registry).to_csv(
    OUT / "provenance/SOURCE_SHA256.tsv",
    sep="\t",
    index=False
)

print("=== 3. PREPARE PANEL A: SEASONAL INFLUENZA ===")

seasonal = read(sources["seasonal"])

assert len(seasonal) == 170
assert seasonal["gene_symbol"].nunique() == 170

season_rows = []

for year in [2018, 2019, 2020, 2022]:

    ev = truth(seasonal[f"evaluable_{year}"])

    concordant = (
        ev &
        truth(seasonal[f"direction_match_{year}"])
    )

    significant = (
        ev &
        truth(seasonal[f"FDR05_direction_match_{year}"])
    )

    assert not (significant & ~concordant).any()

    season_rows.append({
        "season": year,
        "reference_genes": 170,
        "evaluable": int(ev.sum()),
        "direction_concordant": int(concordant.sum()),
        "significant_concordant": int(significant.sum())
    })

A = pd.DataFrame(season_rows)

save(seasonal, "FIGURE6A_COMPLETE_SEASONAL_EVIDENCE.tsv")
save(A, "FIGURE6A_SEASONAL_PLOTTING_DATA.tsv")

print(A.to_string(index=False))

print("=== 4. PREPARE PANEL B: EXTERNAL COHORTS ===")

ext170 = read(sources["external170"])
ext118 = read(sources["external118"])
ext10 = read(sources["strict10"])

assert len(ext170) == 2720
assert len(ext118) == 1888
assert len(ext10) == 160

keys = ["dataset", "study", "model"]

def summarize_external(df, size):

    rows = []

    for key, g in df.groupby(keys, sort=True):

        assert len(g) == size
        assert g["frozen_gene_symbol"].nunique() == size

        evaluable = truth(g["direction_evaluable"])
        concordant = truth(g["direction_concordant"])
        significant = truth(g["significant_concordant"])

        assert not (significant & ~concordant).any()
        assert not (concordant & ~evaluable).any()

        rows.append({
            **dict(zip(keys, key)),
            "reference_genes": size,
            "measurable": int(truth(g["measurable"]).sum()),
            "evaluable": int(evaluable.sum()),
            "concordant": int(concordant.sum()),
            "significant_concordant": int(significant.sum())
        })

    return pd.DataFrame(rows)

s170 = summarize_external(ext170, 170)
s118 = summarize_external(ext118, 118)

assert len(s170) == len(s118) == 16

B = s170.merge(
    s118,
    on=keys,
    suffixes=("_170", "_118"),
    validate="one_to_one"
)

assert len(B) == 16

# Check reconstructed counts against the frozen summaries.

authority170 = read(sources["external_summary"])
authority170 = authority170[
    authority170["reference_genes"] == 170
].copy()

authority118 = read(sources["strict118_summary"])

def check_counts(rebuilt, original):

    compared = rebuilt.merge(
        original,
        on=keys,
        suffixes=("_rebuilt", "_frozen"),
        validate="one_to_one"
    )

    assert len(compared) == 16

    for c1, c2 in [
        ("evaluable", "direction_evaluable"),
        ("concordant", "direction_concordant"),
        ("significant_concordant_rebuilt",
         "significant_concordant_frozen")
    ]:
        assert (
            compared[c1].astype(int) ==
            compared[c2].astype(int)
        ).all(), f"Frozen summary mismatch: {c1}"

check_counts(s170, authority170)
check_counts(s118, authority118)

# Display primary models and explicitly qualified exploratory models.
# Preserve every model in supplementary/source tables.

B["exploratory"] = (
    B["model"].astype(str).str.contains(
        "EXPLORATORY", case=False
    ) |
    B["dataset"].eq("GSE157240")
)

B["primary"] = (
    B["model"].astype(str).str.contains(
        "PRIMARY", case=False
    ) & ~B["exploratory"]
)

display_parts = []

for _, g in B.groupby(["dataset", "study"], sort=True):

    chosen = g[g["primary"] | g["exploratory"]]

    # No arbitrary selection from groups without a designated
    # primary model. Retain all models from such groups.

    if chosen.empty:
        chosen = g

    display_parts.append(chosen)

Bplot = pd.concat(
    display_parts,
    ignore_index=True
)

Bplot = Bplot.sort_values(
    ["exploratory", "dataset", "study", "model"]
).reset_index(drop=True)

save(ext170, "FIGURE6B_COMPLETE_FROZEN170.tsv")
save(ext118, "FIGURE6B_COMPLETE_STRICT118.tsv")
save(ext10, "FIGURE6B_COMPLETE_STRICT10.tsv")
save(B, "FIGURE6B_ALL16_CONTEXT_SUMMARY.tsv")
save(Bplot, "FIGURE6B_EXTERNAL_PLOTTING_DATA.tsv")

print(Bplot.to_string(index=False))

print("=== 5. PREPARE PANEL C: RNA-SEQ MODEL SENSITIVITY ===")

rna = read(sources["rnaseq"])

assert len(rna) == 16

models = [
    "M0_unadjusted",
    "M1_age",
    "M2_batch",
    "M3_full"
]

C = (
    rna[rna["class"].eq("ALL_170")]
       .set_index("model")
       .loc[models]
       .reset_index()
)

assert len(C) == 4
assert C["evaluable"].eq(159).all()

m1 = C[C["model"].eq("M1_age")].iloc[0]
m3 = C[C["model"].eq("M3_full")].iloc[0]

assert int(m1["direction_concordant"]) == 59
assert int(m3["direction_concordant"]) == 39

assert np.isclose(m1["spearman_rho"], 0.281246, atol=1e-6)
assert np.isclose(m3["spearman_rho"], -0.082332, atol=1e-6)

assert np.isclose(m1["spearman_p"], 0.000329, atol=1e-6)
assert np.isclose(m3["spearman_p"], 0.302198, atol=1e-6)

save(rna, "FIGURE6C_COMPLETE_MODEL_SENSITIVITY.tsv")
save(C, "FIGURE6C_RNASEQ_PLOTTING_DATA.tsv")

save(
    read(sources["rnaseq_reconciliation"]),
    "FIGURE6C_COMPLETE_RNASEQ_RECONCILIATION.tsv"
)

print(C.to_string(index=False))

print("=== 6. PREPARE PANEL D: FUNCTIONAL ASSOCIATIONS ===")

functional = read(sources["functional"])
architecture = read(sources["architecture"])

assert len(functional) == 18
assert int((functional["FDR"] < 0.05).sum()) == 6

assert len(architecture) == 81

valid = architecture["FDR"].notna()

assert int(valid.sum()) == 63
assert int((architecture.loc[valid, "FDR"] < 0.05).sum()) == 0

significant = functional[functional["FDR"] < 0.05]

assert significant["contrast"].eq("rsv6884").all()

D = functional.copy()

def context_label(row):

    if row["source"] == "IAV_LI2020":
        return "IAV secondary screen"

    endpoint = (
        "Early" if "early" in row["sheet"].lower()
        else "Viability"
    )

    direction = (
        "neg." if row["score"].startswith("neg")
        else "pos."
    )

    platform = (
        "6884" if row["contrast"] == "rsv6884"
        else "10558"
    )

    return f"{endpoint} {direction}, {platform}"

D["display_context"] = D.apply(context_label, axis=1)
D["significant"] = D["FDR"] < 0.05

assert D["display_context"].nunique() == 9

save(D, "FIGURE6D_FUNCTIONAL_PLOTTING_DATA.tsv")

save(
    architecture,
    "FIGURE6D_COMPLETE_ARCHITECTURE_ENRICHMENT.tsv"
)

save(
    read(sources["functional_summary"]),
    "FIGURE6_FUNCTIONAL_TEST_SUMMARY.tsv"
)

save(
    read(sources["claims"]),
    "FIGURE6_MANUSCRIPT_CLAIM_REGISTRY.tsv"
)

print(D.to_string(index=False))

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

font = fm.findfont("Arial", fallback_to_default=False)

print("Publication font:", font)

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 8,
    "axes.labelsize": 8,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,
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
GREY = "#777777"
LIGHT = "#E1E5E8"
BLACK = "#161616"

fig = plt.figure(figsize=(7, 8.5), dpi=150)

def txt(x, y, value, **kwargs):

    return fig.text(
        x, y, value,
        color=kwargs.pop("color", BLACK),
        **kwargs
    )

def heading(letter, title, x, y):

    txt(
        x, y, letter,
        fontsize=12,
        fontweight="bold",
        va="top"
    )

    txt(
        x + 0.045, y - 0.002,
        title,
        fontsize=9,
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
        fontsize=7,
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
    fontsize=7,
    frameon=False,
    borderaxespad=0
)

txt(
    0.065, 0.535,
    "Concordance with original discovery effects.",
    fontsize=7,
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
    0.84, 0.899, "170 genes",
    fontsize=7.5, fontweight="bold",
    ha="center"
)

txt(
    0.945, 0.899, "Strict 118",
    fontsize=7.5, fontweight="bold",
    ha="center"
)

nrows = len(Bplot)
row_height = min(0.038, 0.305 / nrows)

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

    ypos = 0.872 - i * row_height

    label = (
        f"{row['dataset']} {row['study']}\n"
        f"{model_desc(row['model'])}"
    )

    fs = 6.4 if nrows <= 10 else 5.8

    color = "#555555" if row["exploratory"] else BLACK

    txt(
        0.55, ypos,
        label,
        fontsize=fs,
        va="center",
        color=color,
        linespacing=1.0
    )

    for suffix, xpos in [
        ("170", 0.84),
        ("118", 0.945)
    ]:

        numerator = int(row[f"significant_concordant_{suffix}"])
        denominator = int(row[f"evaluable_{suffix}"])

        txt(
            xpos, ypos,
            f"{numerator}/{denominator}" if denominator else "N/E",
            fontsize=7,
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
    0.55, 0.535,
    "GSE157240: exploratory; expression-scale gate unresolved.\n"
    "N/E: not evaluable. All 16 contexts in source tables.",
    fontsize=6.8,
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
    fontweight="bold",
    ha="center",
    fontsize=7.5
)

txt(
    0.375, 0.411,
    "Spearman ρ",
    fontweight="bold",
    ha="center",
    fontsize=7.2
)

txt(
    0.47, 0.411,
    "P",
    fontweight="bold",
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
        fontsize=7.5,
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
    fontsize=7.2,
    color=BLUE
)

txt(
    0.065, 0.144,
    "Correlation not supported by the fully adjusted model.",
    fontsize=7.2,
    color=BLACK
)

txt(
    0.065, 0.077,
    "External comparisons use original infection-associated\n"
    "effects, not independently replicated IFN-conditional effects.",
    fontsize=7,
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
axD.set_yticklabels(contexts, fontsize=6.8)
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
    fontsize=6.8,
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
    fontsize=7,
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

print(json.dumps(geometry, indent=2))

print("=== 10. EXPORT PUBLICATION ARTWORK ===")

stem = "Figure6_SUBMISSION_v11_external_functional_evidence"

exports = []

for fmt in ["pdf", "svg", "eps", "png", "tiff"]:

    p = OUT / "figures" / f"{stem}.{fmt}"

    dpi = 300 if fmt == "eps" else 600

    if fmt in ["pdf", "svg", "eps"]:

        fig.savefig(
            p,
            format=fmt,
            dpi=dpi,
            facecolor="white",
            transparent=False
        )

    else:

        temp = OUT / "figures" / "_render.png"

        fig.savefig(
            temp,
            dpi=600,
            facecolor="white",
            transparent=False
        )

        with Image.open(temp) as image:

            rgb = image.convert("RGB")

            if fmt == "tiff":
                rgb.save(
                    p,
                    compression="tiff_lzw",
                    dpi=(600, 600)
                )
            else:
                rgb.save(p, dpi=(600, 600))

        temp.unlink()

    record = {
        "format": fmt,
        "path": str(p.relative_to(OUT)),
        "bytes": p.stat().st_size,
        "sha256": sha(p),
        "export_dpi": dpi,
        "below_15_MB": p.stat().st_size < 15000000
    }

    if fmt in ["png", "tiff"]:

        with Image.open(p) as image:

            record["pixels"] = list(image.size)
            record["mode"] = image.mode
            record["dpi"] = [
                float(x)
                for x in image.info["dpi"]
            ]

            assert image.size == (4200, 5100)
            assert image.mode == "RGB"
            assert all(
                abs(x - 600) < 0.1
                for x in record["dpi"]
            )

            if fmt == "tiff":
                assert image.info.get("compression") == "tiff_lzw"

    exports.append(record)

    print(json.dumps(record))

plt.close(fig)

pd.DataFrame(exports).to_csv(
    OUT / "provenance/ARTWORK_EXPORT_REGISTRY.tsv",
    sep="\t",
    index=False
)

print("=== 11. REVERIFY SCIENTIFIC SOURCE INTEGRITY ===")

for r in registry:

    p = ROOT / r["path"]

    assert sha(p) == r["sha256"], str(p)

    print("UNCHANGED:", r["role"])

technical_pass = (
    not out_of_canvas
    and not overlaps
    and all(r["below_15_MB"] for r in exports)
)

summary = {
    "status": (
        "GENERATION_PASS_VISUAL_REVIEW_PENDING"
        if technical_pass
        else "GENERATION_COMPLETE_CORRECTION_REQUIRED"
    ),
    "figure": 6,
    "version": "v11",
    "panels": 4,
    "width_inches": 7.0,
    "height_inches": 8.5,
    "font": "Arial",
    "raster_dpi": 600,
    "EPS_embedded_raster_dpi": 300,
    "artwork_formats": 5,
    "all_exports_below_15_MB": all(
        r["below_15_MB"] for r in exports
    ),
    "scientific_authorities_verified": len(registry),
    "scientific_sources_modified": 0,
    "new_statistical_models": 0,
    "frozen_architecture": 170,
    "seasonal_influenza_years": [2018, 2019, 2020, 2022],
    "external_validation_contexts": 16,
    "external_display_contexts": len(Bplot),
    "strict118_records": len(ext118),
    "strict10_records": len(ext10),
    "rnaseq_models": 4,
    "rnaseq_evaluable_genes": 159,
    "historical_rnaseq_model": "M1_age",
    "M1_direction_concordant": 59,
    "M3_direction_concordant": 39,
    "M1_spearman_rho": float(m1["spearman_rho"]),
    "M3_spearman_rho": float(m3["spearman_rho"]),
    "M1_spearman_P": float(m1["spearman_p"]),
    "M3_spearman_P": float(m3["spearman_p"]),
    "functional_association_tests": 18,
    "functional_association_FDR05": 6,
    "architecture_enrichment_tests": 63,
    "architecture_enrichment_FDR05": 0,
    "GSE157240_confirmatory_claim": False,
    "independent_IFN_conditional_replication_claim": False,
    "causal_claim": False,
    "text_objects": len(boxes),
    "overlapping_text_pairs": len(overlaps),
    "out_of_canvas": len(out_of_canvas),
    "technical_pass": technical_pass,
    "visual_acceptance": False,
    "github_synchronized": False,
    "created_utc": datetime.now(timezone.utc).isoformat()
}

write_json(
    OUT / "provenance/FINAL_SUMMARY.json",
    summary
)

write_json(
    OUT / "provenance/FIGURE6_PANEL_SELECTION_PROTOCOL.json",
    {
        "A": "All four historical influenza seasons; all frozen170 genes.",
        "B": (
            "Primary external models and explicitly exploratory models; "
            "retain all models where primary designation is absent. "
            "All 16 contexts preserved in source data."
        ),
        "C": "All four GSE155925 models, using final model authority.",
        "D": "All 18 genome-wide functional association tests.",
        "new_statistical_models": 0,
        "scientific_sources_modified": 0
    }
)

shutil.copy2(
    Path(__file__),
    OUT / "scripts/generate_Figure6_v11.py"
)

manifest = OUT / "provenance/OUTPUT_SHA256.txt"

with manifest.open("w") as f:

    for p in sorted(OUT.rglob("*")):

        if p.is_file() and p != manifest:

            f.write(
                f"{sha(p)}  {p.relative_to(OUT)}\n"
            )

print("=== FINAL SUMMARY ===")
print(json.dumps(summary, indent=2))

print("OUTPUT:", OUT)

print("=== FIGURE 6 v11 GENERATION COMPLETE ===")
