#!/usr/bin/env python3

from pathlib import Path
import hashlib
import json
import argparse
import pandas as pd
import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.patches import FancyBboxPatch
from matplotlib.patches import FancyArrowPatch
from PIL import Image

parser = argparse.ArgumentParser()

parser.add_argument(
    "--root",
    type=Path,
    default=Path.cwd()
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
    "Figure1_SUBMISSION_v17"
)

OUT = OUT.resolve()

FIG = OUT / "figures"
TAB = OUT / "tables"
PROV = OUT / "provenance"

for d in [FIG, TAB, PROV]:
    d.mkdir(parents=True, exist_ok=True)

B1 = ROOT / (
    "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

B2D = ROOT / (
    "logs/session44/B2-D-FREEZE/"
    "BLOCK2D_FINAL_FREEZE_v1.0"
)

def sha(p):
    h = hashlib.sha256()

    with p.open("rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)

    return h.hexdigest()

def read(p):
    return pd.read_csv(p, sep="\t", low_memory=False)

print("=== 1. VERIFY SCIENTIFIC SOURCES ===")

protected = read(
    B1 / "PROTECTED_SOURCE_SHA256.tsv"
)

assert len(protected) == 4

for r in protected.itertuples(index=False):
    assert sha(ROOT / r.path) == r.sha256
    print("VERIFIED", r.path)

scores_path = B1 / "FROZEN_IFN220_SAMPLE_SCORES.tsv"

scores = read(scores_path)

assert len(scores) == 241

counts = scores.groupby(
    ["platform", "clinical_group"]
).size()

print(counts.to_string())

expected = {
    ("GPL10558", "Healthy_control"): 8,
    ("GPL10558", "RSV_acute"): 28,
    ("GPL6884", "Healthy_control"): 31,
    ("GPL6884", "Influenza_A_acute"): 16,
    ("GPL6884", "RSV_acute"): 107,
    ("GPL6884", "HRV_acute"): 30,
    ("GPL6884", "RSV_recovery"): 21
}

def normalize(s):
    return str(s).strip().replace(" ", "_")

observed = {
    (str(p), normalize(g)): int(n)
    for (p, g), n in counts.items()
}

assert observed == expected, observed

architecture_path = ROOT / (
    "results/figure2_influenza_centered/"
    "frozen_submission_v5/tables/"
    "Figure2C_v8_replicated_170_gene_architecture.tsv"
)

architecture = read(architecture_path)

assert len(architecture) == 170
assert architecture.gene_symbol.nunique() == 170

class_columns = [
    "shared_replicated_core",
    "shared_replicated_influenza_amplified",
    "shared_replicated_RSV_amplified"
]

def boolean_values(s):

    mapped = s.astype(str).str.lower().map({
        "true": True,
        "false": False,
        "1": True,
        "0": False,
        "1.0": True,
        "0.0": False
    })

    assert mapped.notna().all()

    return mapped

membership = pd.DataFrame({
    c: boolean_values(architecture[c])
    for c in class_columns
})

assert membership.sum(axis=1).eq(1).all()

class_counts = [
    int(membership[c].sum())
    for c in class_columns
]

assert class_counts == [130, 37, 3]

de_path = ROOT / (
    "results/DS001_GSE38900/"
    "differential_expression/tables/"
    "GPL6884_InfluenzaA_vs_control_full_DE.tsv"
)

de = read(de_path)

assert len(de) == 25440
assert int(de["adj.P.Val"].lt(0.05).sum()) == 3501

ifn_path = B1 / "FROZEN_COMMON_IFN220_MEMBERSHIP.tsv"

ifn = read(ifn_path)

assert len(ifn) == 220

claims_path = B2D / (
    "evidence/B2-D-IV-A/"
    "FINAL_MANUSCRIPT_CLAIM_REGISTRY.tsv"
)

claims = read(claims_path)

assert len(claims) == 16

print("Scientific source verification: PASS")

print("\n=== 2. FONT REGISTRATION ===")

windows_fonts = Path("/mnt/c/Windows/Fonts")

for name in [
    "arial.ttf",
    "arialbd.ttf",
    "ariali.ttf",
    "arialbi.ttf"
]:

    p = windows_fonts / name

    if p.is_file():
        fm.fontManager.addfont(str(p))
        print("REGISTERED", name)

available = {
    f.name for f in fm.fontManager.ttflist
}

font = next(
    f for f in [
        "Arial",
        "Helvetica",
        "Liberation Sans",
        "DejaVu Sans"
    ]
    if f in available
)

print("Selected font:", font)

plt.rcParams.update({
    "font.family": font,
    "font.size": 9,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white",
    "savefig.facecolor": "white"
})

print("\n=== 3. GENERATE PUBLICATION ARTWORK ===")

C = {
    "ink": "#172B3A",
    "navy": "#123A60",
    "blue": "#0072B2",
    "red": "#B83E3E",
    "teal": "#007D73",
    "orange": "#B36B00",
    "purple": "#73529B",
    "gray": "#52616B",
    "line": "#C5D1DA",
    "pale_blue": "#EDF5FC",
    "pale_red": "#FBEFEE",
    "pale_teal": "#EAF7F3",
    "pale_orange": "#FFF4E1",
    "pale_purple": "#F3EEFA",
    "pale_gray": "#F4F6F8",
    "white": "#FFFFFF"
}

WIDTH = 7.0
HEIGHT = 8.5
DPI = 600

fig = plt.figure(
    figsize=(WIDTH, HEIGHT),
    facecolor="white"
)

ax = fig.add_axes([0, 0, 1, 1])

ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis("off")

text_artists = []

def txt(x, y, s, fs=9, color=None,
        weight="normal", ha="left", va="center"):

    artist = ax.text(
        x, y, s,
        fontsize=fs,
        color=color or C["ink"],
        fontweight=weight,
        ha=ha,
        va=va,
        linespacing=1.18,
        zorder=5
    )

    text_artists.append(artist)

    return artist

def box(x, y, w, h, fc, ec, lw=0.8):

    p = FancyBboxPatch(
        (x, y), w, h,
        boxstyle=(
            "round,pad=0.002,"
            "rounding_size=0.009"
        ),
        facecolor=fc,
        edgecolor=ec,
        linewidth=lw,
        zorder=2
    )

    ax.add_patch(p)

    return p

def arrow(x1, y1, x2, y2):

    ax.add_patch(
        FancyArrowPatch(
            (x1, y1), (x2, y2),
            arrowstyle="-|>",
            mutation_scale=10,
            linewidth=1.1,
            color=C["navy"],
            shrinkA=0,
            shrinkB=0,
            zorder=4
        )
    )

def header(letter, title, y):

    txt(
        0.035, y, letter,
        fs=13, weight="bold"
    )

    txt(
        0.085, y, title,
        fs=11.2, weight="bold"
    )

def centered_card(
    x, y, w, h, title, body, fc, ec
):

    box(x, y, w, h, fc, ec)

    txt(
        x+w/2, y+h*0.70,
        title, fs=9.3,
        color=ec,
        weight="bold",
        ha="center"
    )

    txt(
        x+w/2, y+h*0.29,
        body, fs=8.2,
        ha="center"
    )

# ==========================================================
# PANEL A — DISCOVERY COHORTS
# ==========================================================

header(
    "A",
    "Discovery cohorts and differential expression",
    0.972
)

box(
    0.035, 0.741, 0.930, 0.207,
    C["white"], C["line"]
)

txt(
    0.500, 0.927,
    "GSE38900 | Whole-blood microarray | 241 samples",
    fs=10.1,
    weight="bold",
    color=C["navy"],
    ha="center"
)

box(
    0.055, 0.794, 0.300, 0.112,
    C["pale_blue"], C["blue"]
)

txt(
    0.072, 0.887,
    "GPL10558 (n = 36)",
    fs=9.5, weight="bold",
    color=C["blue"]
)

for i, (lab, n) in enumerate([
    ("Healthy control", 8),
    ("RSV acute", 28)
]):

    y = 0.855-i*0.029

    txt(0.072, y, lab, fs=8.8)
    txt(0.310, y, str(n), fs=9, ha="right")

box(
    0.375, 0.794, 0.570, 0.112,
    C["pale_blue"], C["blue"]
)

txt(
    0.392, 0.887,
    "GPL6884 (n = 205)",
    fs=9.5, weight="bold",
    color=C["blue"]
)

groups = [
    ("Healthy control", 31, 0, 0),
    ("Influenza A acute", 16, 0, 1),
    ("RSV acute", 107, 0, 2),
    ("HRV acute", 30, 1, 0),
    ("RSV recovery", 21, 1, 1)
]

for lab, n, col, row in groups:

    x = 0.392 + col * 0.295
    y = 0.856 - row * 0.025

    color = (
        C["red"]
        if lab == "Influenza A acute"
        else C["ink"]
    )

    txt(
        x, y, lab,
        fs=8.1,
        color=color
    )

    txt(
        x + 0.235, y, str(n),
        fs=8.1,
        ha="right",
        color=color
    )

txt(
    0.500, 0.775,
    "Primary contrast: influenza A acute vs healthy control",
    fs=8.8, weight="bold",
    color=C["red"], ha="center"
)

txt(
    0.500, 0.754,
    "25,440 genes tested; 3,501 at FDR < 0.05",
    fs=8.6, ha="center"
)

arrow(0.5, 0.739, 0.5, 0.722)

# ==========================================================
# PANEL B — FROZEN ARCHITECTURE
# ==========================================================

header(
    "B",
    "Cross-pathogen replicated gene architecture",
    0.708
)

box(
    0.035, 0.529, 0.930, 0.155,
    C["white"], C["line"]
)

box(
    0.230, 0.632, 0.540, 0.036,
    C["navy"], C["navy"]
)

txt(
    0.500, 0.650,
    "170-gene replicated architecture",
    fs=10.2, weight="bold",
    color=C["white"], ha="center"
)

classes = [
    (
        0.055, "130", "Shared core",
        C["pale_teal"], C["teal"]
    ),
    (
        0.365, "37", "Influenza A-amplified",
        C["pale_red"], C["red"]
    ),
    (
        0.675, "3", "RSV-amplified",
        C["pale_blue"], C["blue"]
    )
]

class_w = 0.270
class_y = 0.546
class_h = 0.056
rail_y = 0.617

centers = [
    x + class_w/2
    for x, *_ in classes
]

ax.plot(
    [0.5, 0.5],
    [0.632, rail_y],
    color=C["navy"],
    linewidth=1.1,
    zorder=4
)

ax.plot(
    [centers[0], centers[-1]],
    [rail_y, rail_y],
    color=C["navy"],
    linewidth=1.1,
    zorder=4
)

for x, n, label, fc, ec in classes:

    cx = x + class_w/2

    arrow(
        cx, rail_y,
        cx, class_y + class_h
    )

    box(
        x, class_y,
        class_w, class_h,
        fc, ec
    )

    txt(
        cx, 0.582,
        n, fs=13,
        weight="bold",
        color=ec,
        ha="center"
    )

    txt(
        cx, 0.559,
        label, fs=8.4,
        weight="bold",
        ha="center"
    )

arrow(0.5, 0.527, 0.5, 0.510)

# ==========================================================
# PANEL C — ANALYTICAL CHARACTERIZATION
# ==========================================================

header(
    "C",
    "Systems-level characterization",
    0.496
)

box(
    0.035, 0.291, 0.930, 0.181,
    C["white"], C["line"]
)

centered_card(
    0.055, 0.387, 0.435, 0.068,
    "Published signature benchmarking",
    "Prior reporting and IFN reference membership",
    C["pale_blue"], C["blue"]
)

centered_card(
    0.510, 0.387, 0.435, 0.068,
    "IFN-conditional analysis",
    "IFN220 score and sensitivity models",
    C["pale_orange"], C["orange"]
)

centered_card(
    0.055, 0.307, 0.435, 0.068,
    "Pathway and regulatory inference",
    "Enrichment and inferred TF activity",
    C["pale_teal"], C["teal"]
)

centered_card(
    0.510, 0.307, 0.435, 0.068,
    "Leukocyte-composition sensitivity",
    "Expression-derived composition proxies",
    C["pale_purple"], C["purple"]
)

arrow(0.5, 0.289, 0.5, 0.272)

# ==========================================================
# PANEL D — EXTERNAL AND MULTILAYER EVALUATION
# ==========================================================

header(
    "D",
    "External and multilayer evidence",
    0.258
)

box(
    0.035, 0.028, 0.930, 0.207,
    C["white"], C["line"]
)

cards = [
    (
        "Independent bulk RNA-seq",
        "RSV and multiseason influenza",
        C["pale_blue"], C["blue"]
    ),
    (
        "Human challenge cohorts",
        "Participant-level response analysis",
        C["pale_blue"], C["blue"]
    ),
    (
        "Single-cell transcriptomics",
        "Cell-type localization",
        C["pale_teal"], C["teal"]
    ),
    (
        "Plasma proteomics",
        "Cross-layer concordance",
        C["pale_teal"], C["teal"]
    ),
    (
        "CRISPR functional screens",
        "Genome-wide and matched tests",
        C["pale_red"], C["red"]
    ),
    (
        "Source-resolved integration",
        "Concordance and limitations",
        C["pale_purple"], C["purple"]
    )
]

for i, (title, body, fc, ec) in enumerate(cards):

    x = 0.055+(i%2)*0.455
    y = 0.169-(i//2)*0.067

    centered_card(
        x, y, 0.435, 0.052,
        title, body, fc, ec
    )

# ==========================================================
# GEOMETRY AND TEXT BOUNDARY AUDIT
# ==========================================================

fig.set_dpi(600)
fig.canvas.draw()

renderer = fig.canvas.get_renderer()

canvas_w, canvas_h = (
    fig.canvas.get_width_height()
)

text_bounds = []

for t in text_artists:

    b = t.get_window_extent(renderer)

    assert b.x0 >= 0, t.get_text()
    assert b.y0 >= 0, t.get_text()
    assert b.x1 <= canvas_w, t.get_text()
    assert b.y1 <= canvas_h, t.get_text()

    text_bounds.append((t, b))

overlaps = []

for i, (a, ab) in enumerate(text_bounds):

    for b, bb in text_bounds[i+1:]:

        ox = min(ab.x1, bb.x1)-max(ab.x0, bb.x0)
        oy = min(ab.y1, bb.y1)-max(ab.y0, bb.y0)

        if ox > 0.5 and oy > 0.5:

            overlaps.append({
                "text_a": a.get_text(),
                "text_b": b.get_text(),
                "overlap_x_pixels": float(ox),
                "overlap_y_pixels": float(oy)
            })

(PROV / "TEXT_GEOMETRY_AUDIT.json").write_text(
    json.dumps({
        "text_objects": len(text_artists),
        "out_of_canvas": 0,
        "overlapping_text_pairs": overlaps
    }, indent=2)+"\n"
)

print("Text objects:", len(text_artists))
print("Overlapping text pairs:", len(overlaps))

for item in overlaps:
    print("OVERLAP:", json.dumps(item))

# ==========================================================
# EXPORT
# ==========================================================

print("\n=== 4. EXPORT ALL ARTWORK FORMATS ===")

stem = "Figure1_SUBMISSION_v17_study_design"

records = []

for ext in ["pdf", "svg", "eps", "png", "tiff"]:

    dest = FIG / f"{stem}.{ext}"

    kwargs = {
        "dpi": DPI,
        "facecolor": "white",
        "bbox_inches": None
    }

    if ext == "tiff":
        kwargs["pil_kwargs"] = {
            "compression": "tiff_lzw"
        }

    fig.savefig(dest, **kwargs)

    if ext in {"png", "tiff"}:

        with Image.open(dest) as im:
            rgb = im.convert("RGB")

        save_kwargs = {"dpi": (DPI, DPI)}

        if ext == "tiff":
            save_kwargs["compression"] = "tiff_lzw"

        rgb.save(dest, **save_kwargs)

    record = {
        "format": ext,
        "path": str(dest.relative_to(OUT)),
        "bytes": dest.stat().st_size,
        "sha256": sha(dest)
    }

    if ext in {"png", "tiff"}:

        with Image.open(dest) as im:

            record.update({
                "pixels": list(im.size),
                "dpi": [
                    float(d)
                    for d in im.info.get("dpi", [])
                ],
                "mode": im.mode
            })

            assert im.size == (4200, 5100)
            assert im.mode == "RGB"
            assert len(record["dpi"]) == 2

            assert all(
                abs(d-DPI) < 1
                for d in record["dpi"]
            )

    record["below_15_MB"] = (
        record["bytes"] < 15000000
    )

    records.append(record)

    print(json.dumps(record))

plt.close(fig)

# ==========================================================
# SOURCE DATA AND PROVENANCE
# ==========================================================

source = []

for (platform, group), n in observed.items():

    source.append({
        "panel": "A",
        "item": platform+" "+group,
        "value": n,
        "source": str(scores_path.relative_to(ROOT))
    })

for item, value in [
    ("Tested features", 25440),
    ("Influenza FDR05", 3501)
]:

    source.append({
        "panel": "A",
        "item": item,
        "value": value,
        "source": str(de_path.relative_to(ROOT))
    })

for item, value in [
    ("Frozen architecture", 170),
    ("Shared core", 130),
    ("Influenza amplified", 37),
    ("RSV amplified", 3)
]:

    source.append({
        "panel": "B",
        "item": item,
        "value": value,
        "source": str(
            architecture_path.relative_to(ROOT)
        )
    })

source.append({
    "panel": "C",
    "item": "Common IFN reference",
    "value": 220,
    "source": str(ifn_path.relative_to(ROOT))
})

pd.DataFrame(source).to_csv(
    TAB / "FIGURE1_SOURCE_DATA.tsv",
    sep="\t", index=False
)

pd.DataFrame([
    {
        "path": str(p.relative_to(ROOT)),
        "sha256": sha(p)
    }
    for p in [
        scores_path,
        architecture_path,
        de_path,
        ifn_path,
        claims_path
    ]
]).to_csv(
    PROV / "SOURCE_SHA256.tsv",
    sep="\t", index=False
)

pd.DataFrame(records).to_csv(
    PROV / "ARTWORK_EXPORT_REGISTRY.tsv",
    sep="\t", index=False
)

for r in protected.itertuples(index=False):
    assert sha(ROOT / r.path) == r.sha256

summary = {
    "status": (
        "GENERATION_PASS_VISUAL_REVIEW_PENDING"
        if not overlaps
        else "GENERATION_COMPLETE_GEOMETRY_REVIEW_REQUIRED"
    ),
    "figure": 1,
    "version": "v17",
    "panels": 4,
    "width_inches": WIDTH,
    "height_inches": HEIGHT,
    "raster_dpi": DPI,
    "raster_pixels": [4200, 5100],
    "font": font,
    "preferred_journal_font": font in {
        "Arial", "Helvetica"
    },
    "artwork_formats": len(records),
    "all_exports_below_15_MB": all(
        r["below_15_MB"] for r in records
    ),
    "discovery_samples": 241,
    "frozen_architecture": 170,
    "architecture_classes": class_counts,
    "protected_sources_verified": len(protected),
    "scientific_sources_modified": 0,
    "text_objects": len(text_artists),
    "overlapping_text_pairs": len(overlaps),
    "visual_acceptance": False,
    "github_synchronized": False,
    "exports": records
}

(PROV / "FINAL_SUMMARY.json").write_text(
    json.dumps(summary, indent=2)+"\n"
)

with (PROV / "OUTPUT_SHA256.txt").open("w") as f:

    for p in sorted(OUT.rglob("*")):

        if p.is_file() and p.name != "OUTPUT_SHA256.txt":

            f.write(
                f"{sha(p)}  {p.relative_to(OUT)}\n"
            )

print("\n=== FINAL SUMMARY ===")
print(json.dumps(summary, indent=2))

print("\n=== FIGURE 1 v17 GENERATION COMPLETE ===")
print("OUTPUT:", OUT)
