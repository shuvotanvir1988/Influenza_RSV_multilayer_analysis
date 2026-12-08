#!/usr/bin/env python3

from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import shutil
import subprocess

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import matplotlib.font_manager as fm

from matplotlib.colors import ListedColormap, BoundaryNorm, TwoSlopeNorm
from matplotlib.patches import Patch, Rectangle
from matplotlib.text import Text
from PIL import Image

ROOT = Path.cwd()

TASK = ROOT / "runtime_test_logs/P3-04-F08-BCD"
PREV = ROOT / "runtime_test_logs/P3-04-F08-A"

B2D = ROOT / (
    "logs/session44/B2-D-FREEZE/"
    "BLOCK2D_FINAL_FREEZE_v1.0"
)

B2B = ROOT / (
    "logs/session44/B2-B-FREEZE/"
    "BLOCK2B_FINAL_FREEZE_v1.0"
)

OUT = ROOT / (
    "results/session45_publication_revision/"
    "Figure8_SUBMISSION_v3"
)

for folder in ["figures", "tables", "provenance", "scripts"]:
    (OUT / folder).mkdir(parents=True, exist_ok=True)

STEM = "Figure8_SUBMISSION_v3_multilayer_prioritization"

NAVY = "#184665"
BLUE = "#2878A5"
PALE_BLUE = "#A1C9DB"
ORANGE = "#C36732"
PALE_ORANGE = "#F1C8B4"
GRAY = "#E8EAEC"
DARK = "#222222"

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()

def read(p):
    return pd.read_csv(p, sep="\t", low_memory=False)

def check(condition, message):
    if not condition:
        raise RuntimeError("FAILED: " + message)
    print("PASS:", message)

def truth(s):
    return (
        s.astype(str).str.strip().str.lower()
        .isin(["true", "1", "1.0"])
    )

def save(d, name):
    d.to_csv(OUT / "tables" / name, sep="\t", index=False)

def verify_freeze(p):
    subprocess.run(
        ["sha256sum", "-c", "FREEZE_SHA256.txt", "--quiet"],
        cwd=p, check=True
    )

print("=== 1. VERIFY SCIENTIFIC AUTHORITIES ===")

verify_freeze(B2D)
verify_freeze(B2B)

registry = read(PREV / "FIGURE8_SOURCE_AUTHORITY_REGISTRY.tsv")

sources = {}

for row in registry.itertuples(index=False):
    p = ROOT / row.path
    check(sha(p) == row.sha256, row.file)
    sources[row.file] = p

print("Figure 8 authorities:", len(sources))

def source(name):
    return read(sources[name])

def additional_source(root, name):
    matches = sorted(root.rglob(name))
    check(len(matches) == 1, "Unique authority: " + name)
    p = matches[0]
    sources[name] = p
    return read(p)

arch = source("FINAL_FROZEN170_INTEGRATED_REGISTRY.tsv")

long = source("FROZEN170_CLASSIFIED_EVIDENCE_LONG.tsv")

season = source(
    "SIG_four_season_frozen170_validation_master.tsv"
)

cross = source(
    "SIG_four_season_frozen170_crossseason_summary.tsv"
)

crispr = source(
    "CRISPR_FROZEN170_DIRECTION_AWARE_CLASSIFICATION_v1.0.tsv"
)

protein = additional_source(
    B2D,
    "Influenza-P01_frozen84_gene_level_validation_v1.0.tsv"
)

conditional = additional_source(
    B2B,
    "FINAL_INTEGRATED_CANDIDATES.tsv"
)

claims = source("FINAL_MANUSCRIPT_CLAIM_REGISTRY.tsv")

classes = [
    "Shared core",
    "Influenza-amplified",
    "RSV-amplified"
]

class_colors = [NAVY, ORANGE, "#6E8D91"]

check(len(arch) == 170, "170 frozen genes")
check(arch.frozen_gene_symbol.is_unique, "Unique gene symbols")

check(
    arch.architecture_class.value_counts().to_dict() == {
        "Shared core": 130,
        "Influenza-amplified": 37,
        "RSV-amplified": 3
    },
    "Frozen architecture membership"
)

check(len(long) == 3740, "3740 classified evidence records")
check(len(protein) == 84, "84 measured proteomic genes")

arch["architecture_class"] = pd.Categorical(
    arch["architecture_class"],
    categories=classes,
    ordered=True
)

arch = arch.sort_values(
    ["architecture_class", "frozen_gene_symbol"]
).reset_index(drop=True)

genes = arch.frozen_gene_symbol.tolist()

season = season.set_index("gene_symbol").reindex(genes)
crispr = crispr.set_index("gene_symbol").reindex(genes)
protein = protein.set_index("gene_symbol").reindex(genes)

check(season.index.is_unique, "Seasonal gene membership")
check(crispr.index.is_unique, "CRISPR gene membership")

print("=== 2. PREPARE PANEL A: MOLECULAR EVIDENCE ===")

# Category encoding:
# 0 = Not evaluable
# 1 = Discordant, not FDR significant
# 2 = Discordant, FDR significant
# 3 = Concordant, not FDR significant
# 4 = Concordant, FDR significant

years = [2018, 2019, 2020, 2022]

def molecular_code(evaluable, concordant, significant):
    e = np.asarray(evaluable, dtype=bool)
    c = np.asarray(concordant, dtype=bool)
    s = np.asarray(significant, dtype=bool)

    return np.select(
        [
            ~e,
            e & ~c & ~s,
            e & ~c & s,
            e & c & ~s,
            e & c & s
        ],
        [0, 1, 2, 3, 4],
        default=0
    )

A = {}

for year in years:

    A[f"IAV {year}"] = molecular_code(
        truth(season[f"evaluable_{year}"]),
        truth(season[f"direction_match_{year}"]),
        truth(season[f"FDR05_{year}"])
    )

A["IAV protein"] = molecular_code(
    protein["protein_median_logFC"].notna(),
    truth(protein["gene_direction_concordant"]),
    truth(protein["all_assays_FDR05"])
)

cell = long.loc[long.layer.eq("CELLULAR")].copy()

check(
    not cell.duplicated(["frozen_gene_symbol", "context"]).any(),
    "Unique cellular gene-context records"
)

contexts = cell.context.unique().tolist()

check(len(contexts) == 11, "Eleven cellular contexts")

print("Cellular evidence states:")
print(cell.evidence_status.value_counts().to_string())

def status_code(status):
    s = str(status).upper().strip()

    known = {
        "DISCORDANT_NONSIGNIFICANT": 1,
        "DISCORDANT_FDR": 2,
        "CONCORDANT_NONSIGNIFICANT": 3,
        "CONCORDANT_FDR": 4
    }

    if s in known:
        return known[s]

    if s == "NAN" or any(
        token in s for token in (
            "NOT_EVALUABLE", "NOT_MEASURED",
            "MISSING", "UNAVAILABLE",
            "NO_RECORD", "NOT_AVAILABLE"
        )
    ):
        return 0

    raise ValueError(
        "Unqualified cellular evidence status: " + s
    )

cell["plot_code"] = cell.evidence_status.map(status_code)

preferred = [
    "CD14", "CD16", "Naive CD4", "Naive CD8",
    "B", "NK", "Cytotoxic", "Memory CD4",
    "Treg", "TrB", "Memory B"
]

def cell_order(name):
    n = str(name).lower().replace("_", " ")

    for i, p in enumerate(preferred):
        if n == p.lower() or (
            p not in ["B", "NK"] and
            n.startswith(p.lower())
        ):
            return i

    return 100

contexts = sorted(contexts, key=cell_order)

for context in contexts:

    q = cell.loc[cell.context.eq(context)]

    A[str(context).replace("_", " ")] = (
        q.set_index("frozen_gene_symbol")
        .plot_code.reindex(genes)
        .fillna(0).astype(int).to_numpy()
    )

Amat = pd.DataFrame(A, index=genes)

check(Amat.shape == (170, 16), "170 x 16 evidence matrix")

Adata = arch[
    ["frozen_gene_symbol", "architecture_class"]
].copy()

for col in Amat.columns:
    Adata[col] = Amat[col].to_numpy()

save(Adata, "FIGURE8A_MOLECULAR_EVIDENCE_MATRIX.tsv")

print("=== 3. PREPARE PANEL B: CROSS-SEASON STABILITY ===")

Brecords = []

for group in classes + ["All genes"]:

    if group == "All genes":
        subset = genes
    else:
        subset = arch.loc[
            arch.architecture_class.eq(group),
            "frozen_gene_symbol"
        ].tolist()

    z = season.loc[subset]

    eligible = z.n_seasons_evaluable.eq(4)
    all4 = eligible & z.n_seasons_direction_match.eq(4)
    three = eligible & z.n_seasons_direction_match.eq(3)
    fewer = eligible & z.n_seasons_direction_match.lt(3)

    Brecords.append({
        "group": group,
        "total": len(z),
        "evaluable_all4": int(eligible.sum()),
        "matching_all4": int(all4.sum()),
        "matching_three": int(three.sum()),
        "matching_fewer": int(fewer.sum()),
        "not_evaluable_all4": int((~eligible).sum())
    })

B = pd.DataFrame(Brecords)

allrow = B.loc[B.group.eq("All genes")].iloc[0]

check(allrow.evaluable_all4 == 157, "157 evaluable across four seasons")
check(allrow.matching_all4 == 154, "154 match all four seasons")
check(
    allrow.matching_all4 + allrow.matching_three == 155,
    "155 match at least three seasons"
)

save(B, "FIGURE8B_CROSSSEASON_STABILITY.tsv")

print(B.to_string(index=False))

print("=== 4. PREPARE PANEL C: STRICT PRIORITY CANDIDATES ===")

strict = arch.loc[
    truth(arch.strict_priority_candidate)
].copy()

strict_genes = strict.frozen_gene_symbol.tolist()

expected = {
    "EIF2AK2", "HERC6", "MX1", "PARP12", "PRIC285",
    "SAMD9L", "TIMD4", "TRIM25", "USP18", "XAF1"
}

check(len(strict) == 10, "Ten strict priority candidates")
check(set(strict_genes) == expected, "Exact candidate membership")

check(
    truth(arch.conditional_candidate).sum() == 12,
    "Twelve conditional candidates"
)

cond = conditional.loc[
    truth(conditional.strict_priority_candidate)
].set_index("frozen_gene_symbol")

check(cond.index.is_unique, "Unique conditional candidate records")
check(set(cond.index) == expected, "Block 2B/2D candidate agreement")

C = []

for gene in strict_genes:

    a = strict.loc[strict.frozen_gene_symbol.eq(gene)].iloc[0]
    s = season.loc[gene]
    p = protein.loc[gene]
    c = cond.loc[gene]

    pc = int(Amat.loc[gene, "IAV protein"])

    cell_codes = Amat.loc[
        gene,
        [str(x).replace("_", " ") for x in contexts]
    ]

    C.append({
        "gene": gene,
        "architecture_class": str(a.architecture_class),
        "IFN224_member": bool(truth(pd.Series([a.IFN224_member])).iloc[0]),
        "adjusted_logFC": float(c.logFC_adjusted),
        "adjusted_FDR": float(c.FDR_adjusted),
        "season_evaluable": int(s.n_seasons_evaluable),
        "season_direction_match": int(s.n_seasons_direction_match),
        "protein_evidence_code": pc,
        "cellular_evaluable": int((cell_codes > 0).sum()),
        "cellular_FDR_concordant": int((cell_codes == 4).sum()),
        "IAV_dependency_support": bool(
            truth(pd.Series([crispr.loc[gene, "iav_dependency_support"]])).iloc[0]
        ),
        "RSV_dependency_replicated": bool(
            truth(pd.Series([crispr.loc[gene, "rsv_dependency_replicated"]])).iloc[0]
        )
    })

C = pd.DataFrame(C).sort_values(
    ["architecture_class", "gene"]
).reset_index(drop=True)

check(C.IFN224_member.sum() == 9, "Nine candidates are IFN224 members")

save(C, "FIGURE8C_STRICT_CANDIDATE_EVIDENCE.tsv")

print(C.to_string(index=False))

print("=== 5. PREPARE PANEL D: PRESPECIFIED CRISPR SIGNALS ===")

endpoint_specs = [
    (
        "IAV dependency",
        "iav_dependency_support",
        ["iav_rank"]
    ),
    (
        "IAV high confidence",
        "iav_dependency_high_confidence",
        ["iav_rank"]
    ),
    (
        "RSV early dependency",
        "rsv_early_dependency_support",
        ["rsv_early_pos_rank"]
    ),
    (
        "RSV viability dependency",
        "rsv_viability_dependency_support",
        ["rsv_viability_pos_rank"]
    ),
    (
        "RSV replicated dependency",
        "rsv_dependency_replicated",
        ["rsv_early_pos_rank", "rsv_viability_pos_rank"]
    ),
    (
        "RSV replicated negative rank",
        "rsv_negative_signal_replicated",
        ["rsv_early_neg_rank", "rsv_viability_neg_rank"]
    )
]

Drecords = []

for label, flag, rank_cols in endpoint_specs:

    for group in classes + ["All genes"]:

        subset = (
            genes if group == "All genes" else
            arch.loc[
                arch.architecture_class.eq(group),
                "frozen_gene_symbol"
            ].tolist()
        )

        z = crispr.loc[subset]

        evaluable = z[rank_cols].notna().all(axis=1)
        signal = truth(z[flag])

        check(
            not (signal & ~evaluable).any(),
            f"Qualified measurements: {label} / {group}"
        )

        Drecords.append({
            "endpoint": label,
            "architecture_class": group,
            "frozen_genes": len(z),
            "rank_available": int(evaluable.sum()),
            "prespecified_signal": int(signal.sum())
        })

D = pd.DataFrame(Drecords)

save(D, "FIGURE8D_CRISPR_SIGNAL_COUNTS.tsv")

print(D.to_string(index=False))

save(claims, "FIGURE8_MANUSCRIPT_CLAIM_REGISTRY.tsv")

print("=== 6. PUBLICATION FONT ===")

for name in ["arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"]:

    p = Path("/mnt/c/Windows/Fonts") / name

    if p.exists():
        fm.fontManager.addfont(str(p))

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 8,
    "axes.labelsize": 8,
    "axes.titlesize": 9,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "savefig.facecolor": "white"
})

check(
    "arial" in fm.findfont("Arial").lower(),
    "Arial publication font"
)

print("=== 7. GENERATE FOUR-PANEL ARTWORK ===")

fig = plt.figure(figsize=(7, 8.5), facecolor="white")

def panel(letter, title, x, y):

    fig.text(
        x, y, letter,
        fontsize=13, fontweight="bold", va="top"
    )

    fig.text(
        x + 0.044, y - 0.001,
        title,
        fontsize=9.5, fontweight="bold", va="top"
    )

panel("A", "Multilayer molecular evidence", 0.027, 0.980)
panel("B", "Cross-season stability", 0.535, 0.980)
panel("C", "Strict priority candidates", 0.027, 0.487)
panel("D", "Functional-screen signals", 0.535, 0.487)

# --------------------------------------------------
# PANEL A
# --------------------------------------------------

colors = [
    GRAY, PALE_ORANGE, ORANGE,
    PALE_BLUE, NAVY
]

evidence_cmap = ListedColormap(colors)
evidence_norm = BoundaryNorm(np.arange(-0.5, 5.5, 1), 5)

axA = fig.add_axes([0.155, 0.665, 0.325, 0.250])

axA.imshow(
    Amat.T.to_numpy(),
    cmap=evidence_cmap,
    norm=evidence_norm,
    aspect="auto",
    interpolation="nearest"
)

axA.set_yticks(np.arange(16))
axA.set_yticklabels(Amat.columns, fontsize=6.4)
axA.set_xticks([])
axA.tick_params(length=0)

for boundary in [129.5, 166.5]:

    axA.axvline(boundary, color="white", linewidth=1.2)

for boundary in [3.5, 4.5]:

    axA.axhline(boundary, color="white", linewidth=1.4)

for spine in axA.spines.values():
    spine.set_visible(False)

strip = fig.add_axes([0.155, 0.923, 0.325, 0.012])

strip.imshow(
    np.array([[0]*130 + [1]*37 + [2]*3]),
    cmap=ListedColormap(class_colors),
    aspect="auto",
    interpolation="nearest"
)

strip.set_axis_off()

fig.text(
    0.155, 0.942,
    "170 genes, grouped by architecture",
    fontsize=7.2, color=NAVY, fontweight="bold"
)

axA.legend(
    handles=[
        Patch(facecolor=class_colors[0], label="Shared (130)"),
        Patch(facecolor=class_colors[1], label="IAV (37)"),
        Patch(facecolor=class_colors[2], label="RSV (3)")
    ],
    loc="upper left",
    bbox_to_anchor=(-0.30, -0.045),
    frameon=False,
    ncol=3,
    fontsize=6.5,
    handlelength=1.0,
    columnspacing=0.7
)

fig.legend(
    handles=[
        Patch(facecolor=NAVY, label="Concordant, FDR < 0.05"),
        Patch(facecolor=PALE_BLUE, label="Other concordant"),
        Patch(facecolor=ORANGE, label="Discordant, FDR < 0.05"),
        Patch(facecolor=PALE_ORANGE, label="Other discordant"),
        Patch(facecolor=GRAY, label="Not evaluable")
    ],
    loc="upper left",
    bbox_to_anchor=(0.065, 0.625),
    frameon=False,
    ncol=2,
    fontsize=6.4,
    handlelength=1.1,
    columnspacing=0.8
)

fig.text(
    0.065, 0.545,
    "Concordance uses original discovery effects.\n""Cellular rows: RSV versus healthy.",
    fontsize=6.7, color="#666666"
)

# --------------------------------------------------
# PANEL B
# --------------------------------------------------

axB = fig.add_axes([0.675, 0.685, 0.255, 0.200])

y = np.arange(len(B))
left = np.zeros(len(B))

for col, color in [
    ("matching_all4", NAVY),
    ("matching_three", PALE_BLUE),
    ("matching_fewer", ORANGE),
    ("not_evaluable_all4", GRAY)
]:

    vals = B[col].to_numpy() / B.total.to_numpy() * 100

    axB.barh(
        y, vals, left=left,
        height=0.57, color=color,
        edgecolor="white", linewidth=0.5
    )

    left = left + vals

axB.set_yticks(y)
axB.set_yticklabels(
    ["Shared core", "IAV-amplified", "RSV-amplified", "All genes"],
    fontsize=7
)

axB.invert_yaxis()
axB.set_xlim(0, 100)
axB.set_xticks([0, 25, 50, 75, 100])
axB.set_xlabel("Percentage of frozen genes")

axB.spines[["top", "right"]].set_visible(False)
axB.tick_params(axis="y", length=0)

fig.text(
    0.575, 0.925,
    "154/157",
    fontsize=20, fontweight="bold", color=NAVY
)

fig.text(
    0.575, 0.893,
    "98.1% concordant across all four seasons",
    fontsize=7.1, color=DARK
)

for i, row in B.iterrows():

    if row.matching_all4 / row.total > 0.18:

        x = row.matching_all4 / row.total * 50

        axB.text(
            x, i,
            f"{row.matching_all4}/{row.evaluable_all4}",
            ha="center", va="center",
            fontsize=7.3, color="white",
            fontweight="bold"
        )

fig.legend(
    handles=[
        Patch(facecolor=NAVY, label="4 of 4 seasons"),
        Patch(facecolor=PALE_BLUE, label="3 of 4"),
        Patch(facecolor=ORANGE, label="Fewer than 3"),
        Patch(facecolor=GRAY, label="Not evaluable in all 4")
    ],
    bbox_to_anchor=(0.570, 0.625),
    loc="upper left",
    frameon=False,
    ncol=2,
    fontsize=6.5,
    handlelength=1.15,
    columnspacing=0.9
)

fig.text(
    0.575, 0.545,
    "Bar labels: matching all 4 / evaluable in all 4.",
    color="#666666", fontsize=6.6
)

# --------------------------------------------------
# PANEL C
# --------------------------------------------------

axC = fig.add_axes([0.145, 0.140, 0.335, 0.255])

headers = [
    "IFN224",
    "Adjusted\nlogFC",
    "Season\nmatch",
    "Protein",
    "Cellular\nFDR"
]

axC.set_xlim(-0.5, 4.5)
axC.set_ylim(len(C)-0.5, -0.5)

axC.set_xticks(range(5))
axC.set_xticklabels(headers, fontsize=6.5)
axC.xaxis.tick_top()

axC.set_yticks(range(len(C)))
axC.set_yticklabels(C.gene, fontsize=7.5)

axC.tick_params(length=0, pad=4)

for spine in axC.spines.values():
    spine.set_visible(False)

effect_limit = max(
    0.1,
    np.abs(C.adjusted_logFC).max()
)

effect_norm = TwoSlopeNorm(
    vmin=-effect_limit, vcenter=0, vmax=effect_limit
)

effect_cmap = plt.get_cmap("RdBu_r")

protein_labels = {
    0: "N/E",
    1: "D",
    2: "D*",
    3: "C",
    4: "C*"
}

def tile(ax, col, row, fill, value, textcolor=DARK):

    ax.add_patch(Rectangle(
        (col-0.5, row-0.5),
        1, 1,
        facecolor=fill,
        edgecolor="white",
        linewidth=1
    ))

    ax.text(
        col, row, value,
        ha="center", va="center",
        fontsize=6.6,
        color=textcolor,
        fontweight="medium"
    )

for i, r in C.iterrows():

    tile(
        axC, 0, i,
        "#D8E8F1" if r.IFN224_member else "#F0E2C8",
        "In" if r.IFN224_member else "Out"
    )

    ec = effect_cmap(effect_norm(r.adjusted_logFC))

    tile(
        axC, 1, i, ec,
        f"{r.adjusted_logFC:+.2f}",
        "white" if abs(r.adjusted_logFC)/effect_limit > 0.62 else DARK
    )

    sf = (
        r.season_direction_match / r.season_evaluable
        if r.season_evaluable else 0
    )

    tile(
        axC, 2, i,
        plt.cm.Blues(0.15 + 0.65*sf) if r.season_evaluable else GRAY,
        f"{r.season_direction_match}/{r.season_evaluable}" if r.season_evaluable else "N/E",
        "white" if sf > 0.76 else DARK
    )

    pc = int(r.protein_evidence_code)

    tile(
        axC, 3, i,
        colors[pc],
        protein_labels[pc],
        "white" if pc == 4 else DARK
    )

    cf = (
        r.cellular_FDR_concordant / r.cellular_evaluable
        if r.cellular_evaluable else 0
    )

    tile(
        axC, 4, i,
        plt.cm.Blues(0.12 + 0.70*cf) if r.cellular_evaluable else GRAY,
        f"{r.cellular_FDR_concordant}/{r.cellular_evaluable}" if r.cellular_evaluable else "N/E",
        "white" if cf > 0.76 else DARK
    )

fig.text(
    0.065, 0.440,
    "10 strict candidates from 12 conditional candidates",
    fontsize=7.2, fontweight="bold", color=NAVY
)

cax = fig.add_axes([0.155, 0.115, 0.245, 0.012])

sm = plt.cm.ScalarMappable(
    norm=effect_norm,
    cmap=effect_cmap
)

cb = fig.colorbar(
    sm, cax=cax,
    orientation="horizontal",
    ticks=[-effect_limit, 0, effect_limit]
)

cb.set_ticklabels([
    f"{-effect_limit:.2f}", "0", f"{effect_limit:.2f}"
])

cb.ax.tick_params(labelsize=6.5, length=2)
cb.set_label("Adjusted direct IAV–RSV logFC", fontsize=6.8)

fig.text(
    0.065, 0.061,
    "C: concordant; D: discordant; *: all assays FDR < 0.05.",
    fontsize=6.4, color="#555555"
)

fig.text(
    0.065, 0.040,
    "Cellular: FDR-concordant / evaluable cell types.",
    fontsize=6.4, color="#555555"
)

fig.text(
    0.065, 0.021,
    "Candidate status does not establish IFN independence.",
    fontsize=6.0, color="#666666"
)

# --------------------------------------------------
# PANEL D
# --------------------------------------------------

axD = fig.add_axes([0.575, 0.175, 0.380, 0.220])

endpoints = [x[0] for x in endpoint_specs]

short_names = [
    "IAV dependency",
    "IAV high-\nconfidence",
    "RSV early\ndependency",
    "RSV viability\ndependency",
    "RSV replicated\ndependency",
    "RSV replicated\nnegative rank"
]

display_groups = classes + ["All genes"]

axD.set_xlim(-2.75, 3.5)
axD.set_ylim(5.5, -0.5)
axD.set_xticks([])
axD.set_yticks([])

for spine in axD.spines.values():
    spine.set_visible(False)

for j, group in enumerate(display_groups):

    title = [
        "Shared\n130",
        "IAV\n37",
        "RSV\n3",
        "All\n170"
    ][j]

    axD.text(
        j, -0.83, title,
        ha="center", va="bottom",
        fontsize=6.7, fontweight="bold",
        clip_on=False
    )

for i, endpoint in enumerate(endpoints):

    axD.text(
        -2.73, i,
        short_names[i],
        ha="left", va="center",
        fontsize=6.5, linespacing=1.05
    )

    for j, group in enumerate(display_groups):

        r = D.loc[
            D.endpoint.eq(endpoint) &
            D.architecture_class.eq(group)
        ].iloc[0]

        n = int(r.prespecified_signal)
        measured = int(r.rank_available)

        fraction = n / measured if measured else 0

        if measured == 0:
            fill = GRAY
        elif n == 0:
            fill = "#F2F3F4"
        elif i == 5:
            fill = plt.cm.Oranges(0.25 + 0.65*fraction)
        else:
            fill = plt.cm.Blues(0.25 + 0.65*fraction)

        axD.add_patch(Rectangle(
            (j-0.46, i-0.39),
            0.92, 0.78,
            facecolor=fill,
            edgecolor="white",
            linewidth=0.7
        ))

        axD.text(
            j, i,
            f"{n}/{measured}" if measured else "N/E",
            fontsize=6.4,
            ha="center", va="center",
            color="white" if fraction > 0.67 else DARK
        )

axD.axhline(
    4.5, color="#9A9A9A",
    linewidth=0.7, linestyle="--"
)

fig.text(
    0.575, 0.440,
    "Prespecified signals / genes with screen ranks",
    fontsize=7.1, fontweight="bold", color=NAVY
)

fig.legend(
    handles=[
        Patch(facecolor=BLUE, label="Dependency signal"),
        Patch(facecolor=ORANGE, label="Negative-selection signal"),
        Patch(facecolor="#F2F3F4", label="No prespecified signal")
    ],
    loc="upper left",
    bbox_to_anchor=(0.570, 0.142),
    frameon=False,
    fontsize=6.6,
    handlelength=1.15
)

fig.text(
    0.575, 0.061,
    "Historical screen rules; not causal validation.",
    fontsize=6.7, color="#555555"
)

fig.text(
    0.575, 0.040,
    "Molecular concordance is distinct from dependency.",
    fontsize=6.4, color="#666666"
)

print("=== 8. TEXT GEOMETRY AUDIT ===")

fig.canvas.draw()

renderer = fig.canvas.get_renderer()

# Exclude ticks that are outside the rendered axes range.
# This prevents the off-axis false positives seen in Figure 7.

off_axis_tick_ids = set()

for ax in fig.axes:

    for axis, limits in [
        (ax.xaxis, ax.get_xlim()),
        (ax.yaxis, ax.get_ylim())
    ]:

        low, high = sorted(limits)

        for tick in axis.get_major_ticks() + axis.get_minor_ticks():

            loc = tick.get_loc()

            if not low - 1e-9 <= loc <= high + 1e-9:

                off_axis_tick_ids.add(id(tick.label1))
                off_axis_tick_ids.add(id(tick.label2))

visible = []

for t in fig.findobj(Text):

    if (
        not t.get_visible()
        or not t.get_text().strip()
        or id(t) in off_axis_tick_ids
    ):
        continue

    bb = t.get_window_extent(renderer)

    if bb.width <= 0 or bb.height <= 0:
        continue

    visible.append((t.get_text(), bb))

canvas = fig.bbox

outside = [
    t for t, b in visible
    if (
        b.x0 < canvas.x0 - 0.5 or
        b.y0 < canvas.y0 - 0.5 or
        b.x1 > canvas.x1 + 0.5 or
        b.y1 > canvas.y1 + 0.5
    )
]

overlaps = []

for i, (t1, b1) in enumerate(visible):

    for t2, b2 in visible[i+1:]:

        w = min(b1.x1, b2.x1) - max(b1.x0, b2.x0)
        h = min(b1.y1, b2.y1) - max(b1.y0, b2.y0)

        if w > 1 and h > 1 and w*h > 6:

            overlaps.append({
                "text1": t1,
                "text2": t2,
                "overlap_pixels2": float(w*h)
            })

geometry = {
    "text_objects": len(visible),
    "excluded_off_axis_tick_labels": len(off_axis_tick_ids),
    "out_of_canvas": len(outside),
    "out_of_canvas_text": outside,
    "overlapping_text_pairs": overlaps
}

(OUT / "provenance/TEXT_GEOMETRY_AUDIT.json").write_text(
    json.dumps(geometry, indent=2) + "\n"
)

print(json.dumps(geometry, indent=2))

print("=== 9. EXPORT ALL PUBLICATION FORMATS ===")

exports = []

for ext in ["pdf", "svg", "eps", "png", "tiff"]:

    p = OUT / "figures" / f"{STEM}.{ext}"

    dpi = 300 if ext == "eps" else 600

    fig.savefig(p, dpi=dpi, facecolor="white")

    record = {
        "format": ext,
        "path": str(p.relative_to(OUT)),
        "export_dpi": dpi
    }

    if ext in ["png", "tiff"]:

        with Image.open(p) as image:

            rgb = image.convert("RGB")

            if ext == "tiff":
                rgb.save(
                    p, compression="tiff_lzw",
                    dpi=(600, 600)
                )
            else:
                rgb.save(p, dpi=(600, 600))

        with Image.open(p) as image:

            record.update({
                "pixels": list(image.size),
                "mode": image.mode,
                "dpi": [
                    float(x) for x in image.info["dpi"]
                ]
            })

            check(
                image.size == (4200, 5100),
                ext + " raster dimensions"
            )

    record.update({
        "bytes": p.stat().st_size,
        "sha256": sha(p),
        "below_15_MB": p.stat().st_size < 15000000
    })

    exports.append(record)

    print(json.dumps(record))

plt.close(fig)

print("=== 10. REVERIFY PROTECTED SOURCES ===")

verify_freeze(B2D)
verify_freeze(B2B)

authority = pd.DataFrame([
    {
        "filename": name,
        "path": str(p.relative_to(ROOT)),
        "sha256": sha(p)
    }
    for name, p in sorted(sources.items())
])

authority.to_csv(
    OUT / "provenance/SOURCE_SHA256.tsv",
    sep="\t", index=False
)

pd.DataFrame(exports).to_csv(
    OUT / "provenance/ARTWORK_EXPORT_REGISTRY.tsv",
    sep="\t", index=False
)

shutil.copy2(
    Path(__file__),
    OUT / "scripts" / Path(__file__).name
)

technical_pass = (
    not outside
    and not overlaps
    and all(x["below_15_MB"] for x in exports)
)

summary = {
    "status": (
        "GENERATION_PASS_VISUAL_REVIEW_PENDING"
        if technical_pass else
        "GENERATION_COMPLETE_GEOMETRY_OR_EXPORT_REVIEW_REQUIRED"
    ),
    "figure": 8,
    "version": "v3",
    "panels": 4,
    "width_inches": 7.0,
    "height_inches": 8.5,
    "font": "Arial",
    "raster_dpi": 600,
    "artwork_formats": 5,
    "scientific_sources_verified": len(sources),
    "scientific_sources_modified": 0,
    "new_statistical_models": 0,
    "frozen_genes": 170,
    "molecular_contexts": 16,
    "crossseason_evaluable": 157,
    "crossseason_match_all4": 154,
    "crossseason_match_3plus": 155,
    "conditional_candidates": 12,
    "strict_candidates": 10,
    "strict_candidate_IFN224_members": 9,
    "strict_candidate_outside_IFN224": 1,
    "functional_screen_signal_rows": len(D),
    "causal_validation_claim": False,
    "biological_IFN_independence_claim": False,
    "overlapping_text_pairs": len(overlaps),
    "out_of_canvas": len(outside),
    "visual_acceptance": False,
    "github_synchronized": False,
    "created_utc": datetime.now(timezone.utc).isoformat(),
    "exports": exports
}

(OUT / "provenance/FINAL_SUMMARY.json").write_text(
    json.dumps(summary, indent=2) + "\n"
)

manifest = OUT / "provenance/OUTPUT_SHA256.txt"

manifest.write_text("".join(
    f"{sha(p)}  {p.relative_to(OUT)}\n"
    for p in sorted(OUT.rglob("*"))
    if p.is_file() and p != manifest
))

subprocess.run(
    ["sha256sum", "-c", "provenance/OUTPUT_SHA256.txt"],
    cwd=OUT, check=True
)

print("\n=== FINAL SUMMARY ===")
print(json.dumps(summary, indent=2))

print("\nOUTPUT:", OUT)

print("=== FIGURE 8 v3 GENERATION COMPLETE ===")

