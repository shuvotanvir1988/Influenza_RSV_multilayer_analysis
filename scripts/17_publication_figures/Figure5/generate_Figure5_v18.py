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

ROOT = Path.cwd()

TASK = ROOT / "runtime_test_logs/P3-04-F05-BCD-R03"
PREV = ROOT / "runtime_test_logs/P3-04-F05-A"

OUT = ROOT / (
    "results/session45_publication_revision/"
    "Figure5_SUBMISSION_v18"
)

B2B = ROOT / (
    "logs/session44/B2-B-FREEZE/"
    "BLOCK2B_FINAL_FREEZE_v1.0/evidence"
)

B2D = ROOT / (
    "logs/session44/B2-D-FREEZE/"
    "BLOCK2D_FINAL_FREEZE_v1.0/evidence"
)

HIST = ROOT / (
    "results/session41_figure_editing/frozen/"
    "Figure5_SUBMISSION_v14/tables"
)

CELL = ROOT / "results/DS001_GSE38900/cell_composition"

REG = ROOT / "results/regulatory_driver_analysis/tables"

for sub in ["figures", "tables", "provenance", "scripts"]:
    (OUT / sub).mkdir(parents=True, exist_ok=True)

def sha(p):
    h = hashlib.sha256()
    with Path(p).open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()

sources = {}

def load(p):
    p = Path(p)
    assert p.is_file(), f"Missing source: {p}"
    sources[str(p.relative_to(ROOT))] = sha(p)
    return pd.read_csv(p, sep="\t", low_memory=False)

def save(df, name):
    df.to_csv(OUT / "tables" / name, sep="\t", index=False)

def boolean(s):
    x = s.astype(str).str.lower()
    assert x.isin(["true", "false", "1", "0"]).all()
    return x.isin(["true", "1"])

def norm(s):
    return re.sub(r"[^a-z0-9]", "", str(s).lower())

def field(df, options, required=True):
    for name in options:
        matches = [c for c in df.columns if norm(c) == norm(name)]
        if len(matches) == 1:
            return matches[0]
    if required:
        raise ValueError(
            f"Required field not resolved: {options}\n"
            f"Available columns: {df.columns.tolist()}"
        )
    return None

def wrap(s, n=17):
    return "\n".join(textwrap.wrap(str(s), width=n))

print("=== 2. VERIFY HISTORICAL REGULATORY INPUTS ===")

historical = load(
    HIST / "Figure5_SUBMISSION_v14_provenance_sha256.tsv"
)

for row in historical.itertuples(index=False):
    p = Path(row.file)

    if not p.exists():
        suffix = str(p).split("Influenza_RSV_Project/", 1)[-1]
        p = ROOT / suffix

    assert sha(p) == str(row.sha256), f"Historical mismatch: {p}"
    sources[str(p.relative_to(ROOT))] = sha(p)
    print("VERIFIED:", p.name)

print("=== 3. PREPARE PANEL A: CELLULAR COMPOSITION ===")

disease = load(
    CELL / "tables/"
    "DS001_GSE38900_MCPcounter_disease_comparisons_final.tsv"
)

print("MCP-counter schema:", disease.columns.tolist())

cell_col = field(disease, [
    "cell_type", "cell_population", "population",
    "celltype", "cell", "cell_subset", "cell_signature"
])

contrast_col = field(disease, [
    "contrast", "comparison", "comparison_name"
])

platform_col = field(disease, ["platform", "GPL"], False)

effect_col = "beta_group1_vs_group0"
assert effect_col in disease.columns

fdr_col = "model_FDR_all10"
assert fdr_col in disease.columns

a = pd.DataFrame({
    "cell_population": disease[cell_col].astype(str),
    "contrast": disease[contrast_col].astype(str),
    "effect": pd.to_numeric(disease[effect_col], errors="raise")
})

a["platform"] = (
    disease[platform_col].astype(str)
    if platform_col else ""
)

if fdr_col:
    a["FDR"] = pd.to_numeric(
        disease[fdr_col], errors="raise"
    )
else:
    a["FDR"] = np.nan

a["context"] = (
    a["contrast"] + " " + a["platform"]
).str.strip()

a["source_effect_field"] = effect_col
a["source_FDR_field"] = fdr_col or "NOT_RESOLVED"

assert not a.duplicated(
    ["cell_population", "context"]
).any(), "Ambiguous cellular comparison rows"

assert np.isfinite(a["effect"]).any()

save(disease, "FIGURE5A_COMPLETE_CELLULAR_EVIDENCE.tsv")
save(a, "FIGURE5A_CELLULAR_PLOTTING_DATA.tsv")

print("Cellular populations:", a.cell_population.nunique())
print("Cellular contexts:", a.context.nunique())
print("Effect field:", effect_col)
print("FDR field:", fdr_col)

assert a["FDR"].dropna().between(0, 1).all()
assert effect_col == "beta_group1_vs_group0"
assert fdr_col == "model_FDR_all10"

print("Effect and FDR originate from the same model: PASS")
print("FDR family: all 10 cellular populations")


print("=== 4. PREPARE PANEL B: COVARIATE SENSITIVITY ===")

retention = load(
    B2B / "B2-B-IV-A/COVARIATE_RETENTION_SUMMARY.tsv"
)

assert len(retention) == 42

b = retention[
    retention["stratum"].isin(["GENOME_WIDE", "ALL_170"])
].copy()

assert len(b) > 0

for c in ["genes", "primary_retained", "adjusted_retained"]:
    b[c] = pd.to_numeric(b[c], errors="raise")
    assert (b[c] >= 0).all()
    assert (b[c] % 1 == 0).all()

assert not b.duplicated(
    ["contrast", "model", "stratum"]
).any()

save(retention, "FIGURE5B_COMPLETE_RETENTION_DATA.tsv")
save(b, "FIGURE5B_RETENTION_PLOTTING_DATA.tsv")

print(b.to_string(index=False))

print("=== 5. PREPARE PANEL C: REGULATORY ACTIVITY ===")

membership = load(
    B2D / "B2-D-III-B02/REGULATORY42_MEMBERSHIP.tsv"
)

assert len(membership) == 42
assert membership.TF.is_unique

membership["frozen37"] = boolean(membership["frozen37"])
membership["pathogen_biased13"] = boolean(
    membership["pathogen_biased13"]
)

assert membership.frozen37.sum() == 37
assert membership.pathogen_biased13.sum() == 13

assert (
    membership.frozen37 & membership.pathogen_biased13
).sum() == 8

master = load(
    REG / "REGULATORY_DRIVER_EVIDENCE_MASTER_v1.0.tsv"
)

focused = load(
    HIST / "Figure5_SUBMISSION_v14_focused13_driver_table.tsv"
)

effects = [
    "flu_delta",
    "rsv_delta",
    "delta_activity_10558",
    "flu_vs_rsv_delta"
]

fdrs = [
    "flu_FDR",
    "rsv_FDR",
    "FDR_10558",
    "flu_vs_rsv_FDR"
]

assert master.TF.is_unique
assert focused.TF.is_unique

c42 = membership.merge(
    master[["TF"] + effects + fdrs],
    on="TF",
    how="left",
    validate="one_to_one",
    indicator=True
)

assert c42["_merge"].eq("both").all()
c42 = c42.drop(columns="_merge")

c13 = c42[c42.pathogen_biased13].copy()

assert set(c13.TF) == set(focused.TF)

old_check = focused.set_index("TF").loc[c13.TF]

for col in effects + fdrs:
    np.testing.assert_allclose(
        c13[col].to_numpy(dtype=float),
        old_check[col].to_numpy(dtype=float),
        equal_nan=True,
        rtol=1e-10,
        atol=1e-12
    )

# Retain the historical ordering of the focused set.
c13 = c13.set_index("TF").loc[focused.TF].reset_index()

save(membership, "FIGURE5_REGULATORY42_MEMBERSHIP.tsv")
save(c42, "FIGURE5C_COMPLETE42_ACTIVITY_DATA.tsv")
save(c13, "FIGURE5C_FOCUSED13_PLOTTING_DATA.tsv")

print("Regulators: 42")
print("Historical focused activity records: 13/13 PASS")
print("Membership: 37 + 13 - 8 = 42")

print("=== 6. PREPARE PANEL D: MATCHED ENRICHMENT ===")

enrichment = load(
    B2D / "B2-D-III-B02/"
    "M6_DEGREE_MATCHED_REGULATORY_ENRICHMENT.tsv"
)

paired = load(
    B2D / "B2-D-III-B02/M6_IFN_EXCLUSION_SENSITIVITY.tsv"
)

overlap = load(
    B2D / "B2-D-III-B02/M6_REGULON_PAIRWISE_OVERLAP.tsv"
)

claims = load(
    B2D / "B2-D-IV-A/FINAL_MANUSCRIPT_CLAIM_REGISTRY.tsv"
)

assert len(enrichment) == 756
assert len(paired) == 378
assert len(overlap) == 861
assert len(claims) == 16

assert set(enrichment.TF) == set(membership.TF)
assert enrichment.status.eq("TESTED").all()
assert enrichment.permutations.eq(10000).all()
assert not boolean(enrichment.FDR05).any()
assert (enrichment.FDR >= 0.05).all()

keys = ["source", "sheet", "score", "contrast", "TF"]

assert not paired.duplicated(keys).any()

for scope in ["ALL", "EXCLUDE_IFN224"]:

    z = enrichment[
        enrichment.scope.eq(scope)
    ].set_index(keys)

    p = paired.set_index(keys)

    assert len(z) == 378
    assert z.index.is_unique
    assert set(z.index) == set(p.index)

    for col in ["enrichment_ratio", "empirical_P", "FDR"]:
        np.testing.assert_allclose(
            z.loc[p.index, col],
            p[f"{col}_{scope}"],
            rtol=1e-10,
            atol=1e-12
        )

assert np.isfinite(
    paired[[
        "enrichment_ratio_ALL",
        "enrichment_ratio_EXCLUDE_IFN224"
    ]].to_numpy(dtype=float)
).all()

save(enrichment, "FIGURE5D_COMPLETE756_ENRICHMENT_DATA.tsv")
save(paired, "FIGURE5D_PAIRED378_PLOTTING_DATA.tsv")
save(overlap, "FIGURE5_REGULON_OVERLAP861.tsv")

print("Matched enrichment tests: 756")
print("Paired sensitivity records: 378")
print("FDR-significant tests: 0")
print("Regulon overlap records: 861")

print("=== 7. REGISTER PUBLICATION FONT ===")

font_dir = Path("/mnt/c/Windows/Fonts")

for name in ["arial.ttf", "arialbd.ttf",
             "ariali.ttf", "arialbi.ttf"]:

    p = font_dir / name

    if p.exists():
        fm.fontManager.addfont(str(p))

font = fm.findfont("Arial", fallback_to_default=False)

plt.rcParams.update({
    "font.family": "Arial",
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

fig = plt.figure(figsize=(7, 8.5), dpi=150)

blue = "#28669B"
orange = "#C65D21"
grey = "#777777"

# Explicit axes positions provide room for labels and legends.
axA = fig.add_axes([0.24, 0.68, 0.21, 0.24])
cbA = fig.add_axes([0.25, 0.585, 0.19, 0.012])

axB = fig.add_axes([0.57, 0.60, 0.40, 0.32])

axC = fig.add_axes([0.15, 0.17, 0.31, 0.31])
cbC = fig.add_axes([0.17, 0.105, 0.27, 0.012])

axD = fig.add_axes([0.59, 0.17, 0.32, 0.28])

def panel(letter, x, y, title):
    fig.text(x, y, letter, fontsize=12, fontweight="bold")
    fig.text(x + 0.043, y, title,
             fontsize=9, fontweight="bold")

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

    ax.set_xticklabels(columns, rotation=90, fontsize=6.8)
    ax.set_yticklabels(labels, fontsize=7)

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
    cb.ax.tick_params(labelsize=7, length=2)
    cb.set_label(unit, fontsize=7, labelpad=2)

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
axA.tick_params(axis="x", labelsize=6.5, pad=2)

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
    fontsize=7,
    ha="center"
)


# Provide a separate lower position for the colorbar if necessary.
cbA.set_position([0.25, 0.61, 0.19, 0.012])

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
         ha="center", fontweight="bold",
         transform=axB.transAxes, fontsize=7)

axB.text(0.88, 1.00, "Frozen 170",
         ha="center", fontweight="bold",
         transform=axB.transAxes, fontsize=7)

for x, label in [(0.51, "P"), (0.68, "A"),
                 (0.82, "P"), (0.96, "A")]:
    axB.text(x, 0.91, label, ha="center",
             transform=axB.transAxes, fontsize=7)

def count_text(v):
    return "NA" if pd.isna(v) else f"{int(v):,}"

for i, (contrast, model) in enumerate(models):

    y = 0.82 - i * (0.68 / max(len(models), 1))

    label = contrast_map.get(contrast, contrast)

    axB.text(
        0.0, y, f"{label}\n{model}", va="center",
        transform=axB.transAxes, fontsize=6.8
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
            transform=axB.transAxes, fontsize=7.4
        )

    axB.plot(
        [0, 1], [y - 0.06, y - 0.06],
        color="#D9D9D9", lw=0.5,
        transform=axB.transAxes
    )

axB.text(
    0, 0.01, "P: primary model; A: adjusted model",
    transform=axB.transAxes, fontsize=7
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
    fontsize=7
)

axC.set_xticklabels(
    ["IAV", "RSV\n6884", "RSV\n10558", "IAV\nvs RSV"],
    rotation=0,
    fontsize=7,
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
    fontsize=7,
    markerscale=1.2
)

fig.text(
    0.59, 0.465,
    "42 regulators; 378 paired tests\n"
    "0/756 tests significant at FDR < 0.05",
    fontsize=7.5
)

fig.text(
    0.59, 0.08,
    "10,000 degree-matched permutations per test.\n"
    "Paired scopes are not independent tests of replication.",
    fontsize=6.8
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

print("=== 10. EXPORT PUBLICATION ARTWORK ===")

stem = "Figure5_SUBMISSION_v18_cellular_regulatory_evidence"

exports = []

for ext in ["pdf", "svg", "eps", "png", "tiff"]:

    p = OUT / "figures" / f"{stem}.{ext}"
    dpi = 300 if ext == "eps" else 600

    if ext in ["png", "tiff"]:

        temp = OUT / "figures" / "_temporary_render.png"

        fig.savefig(temp, dpi=600, facecolor="white")

        with Image.open(temp) as image:

            rgb = image.convert("RGB")

            kwargs = {"dpi": (600, 600)}

            if ext == "tiff":
                kwargs["compression"] = "tiff_lzw"

            rgb.save(p, **kwargs)

        temp.unlink()

    else:
        fig.savefig(p, dpi=dpi, facecolor="white")

    rec = {
        "format": ext,
        "path": str(p.relative_to(OUT)),
        "bytes": p.stat().st_size,
        "sha256": sha(p),
        "below_15_MB": p.stat().st_size < 15000000,
        "export_dpi": dpi
    }

    if ext in ["png", "tiff"]:

        with Image.open(p) as image:

            assert image.mode == "RGB"
            assert image.size == (4200, 5100)

            rec["pixels"] = list(image.size)
            rec["mode"] = image.mode
            rec["dpi"] = [
                float(v) for v in image.info["dpi"]
            ]

            assert all(
                abs(v - 600) < 0.1 for v in rec["dpi"]
            )

            if ext == "tiff":
                assert image.info.get("compression") == "tiff_lzw"

    exports.append(rec)
    print(json.dumps(rec))

plt.close(fig)

print("=== 11. REVERIFY SOURCE INTEGRITY ===")

for rel, expected in sources.items():
    assert sha(ROOT / rel) == expected, rel

pd.DataFrame([
    {"path": p, "sha256": digest}
    for p, digest in sorted(sources.items())
]).to_csv(
    OUT / "provenance/SOURCE_SHA256.tsv",
    sep="\t", index=False
)

pd.DataFrame(exports).to_csv(
    OUT / "provenance/ARTWORK_EXPORT_REGISTRY.tsv",
    sep="\t", index=False
)

technical_pass = (
    not outside
    and not overlap_pairs
    and all(r["below_15_MB"] for r in exports)
)

summary = {
    "status": (
        "GENERATION_PASS_VISUAL_REVIEW_PENDING"
        if technical_pass else
        "GENERATION_COMPLETE_CORRECTION_REQUIRED"
    ),
    "figure": 5,
    "version": "v18",
    "panels": 4,
    "width_inches": 7.0,
    "height_inches": 8.5,
    "raster_dpi": 600,
    "font": "Arial",
    "artwork_formats": len(exports),
    "all_exports_below_15_MB": all(
        r["below_15_MB"] for r in exports
    ),
    "scientific_sources_reverified": len(sources),
    "scientific_sources_modified": 0,
    "new_statistical_analyses": 0,
    "cellular_effect_field": effect_col,
    "cellular_FDR_field": fdr_col,
    "cellular_populations": int(a.cell_population.nunique()),
    "cellular_contexts": int(a.context.nunique()),
    "retention_records": len(retention),
    "retention_display_records": len(b),
    "frozen37_regulators": 37,
    "pathogen_biased13_regulators": 13,
    "shared_regulators": 8,
    "unique_regulators": 42,
    "matched_enrichment_tests": 756,
    "matched_enrichment_FDR05": 0,
    "paired_sensitivity_records": 378,
    "regulon_overlap_records": 861,
    "permutations_per_test": 10000,
    "cellular_effect_color_limit": limit_A,
    "TF_activity_color_limit": limit_C,
    "causal_regulatory_claim": False,
    "independent_regulatory_validation_claim": False,
    "overlapping_text_pairs": len(overlap_pairs),
    "out_of_canvas": len(outside),
    "technical_pass": technical_pass,
    "visual_acceptance": False,
    "github_synchronized": False,
    "created_utc": datetime.now(timezone.utc).isoformat()
}

(OUT / "provenance/FINAL_SUMMARY.json").write_text(
    json.dumps(summary, indent=2) + "\n"
)

shutil.copy2(
    Path(__file__),
    OUT / "scripts/generate_Figure5_v18.py"
)

manifest = OUT / "provenance/OUTPUT_SHA256.txt"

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

print("\nOUTPUT:", OUT)

