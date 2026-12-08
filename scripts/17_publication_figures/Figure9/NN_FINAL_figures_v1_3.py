from pathlib import Path
from datetime import datetime, timezone
import hashlib
import subprocess
import json
import shutil

import numpy as np
import pandas as pd

import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path.cwd()

V = ROOT / "runtime_test_logs/NN-07-08"
I = ROOT / "runtime_test_logs/NN-09-10"
P = ROOT / "runtime_test_logs/NN-05-06"

LOCK = (
    ROOT / "results/neural_network/validation"
    / "NN_MODEL_LOCK_v1.0"
)

INT = ROOT / "results/neural_network/interpretation"

OUT = ROOT / "runtime_test_logs/NN-NETWORK-V13"

DEST = (
    ROOT / "results/neural_network/final_release"
    / "NN_FIGURE_PACKAGE_v1.3"
)

FIG = DEST / "figures"
TAB = DEST / "tables"
PROV = DEST / "provenance"

for directory in [FIG, TAB, PROV]:
    directory.mkdir(parents=True, exist_ok=True)

print("=== NN-NETWORK-V13: PUBLICATION FIGURE PACKAGE ===")
print("UTC:", datetime.now(timezone.utc).isoformat())


def verify(directory, manifest):
    subprocess.run(
        ["sha256sum", "-c", manifest],
        cwd=directory,
        check=True
    )


def read(directory, filename):
    return pd.read_csv(
        directory / filename,
        sep="\t"
    )


def sha(path):
    return hashlib.sha256(
        path.read_bytes()
    ).hexdigest()


print("\n=== INPUT VERIFICATION ===")

for directory, manifest in [
    (V, "NN_07_08_SHA256.txt"),
    (I, "NN_09_10_SHA256.txt"),
    (P, "NN_05_06_SHA256.txt"),
    (LOCK, "MODEL_LOCK_SHA256.txt"),
    (INT, "NN_INTERPRETATION_SHA256.txt")
]:
    verify(directory, manifest)

internal = read(
    V, "NESTED_CV_MEAN_PERFORMANCE.tsv"
)

external = read(
    V, "LONDON_EXTERNAL_PERFORMANCE.tsv"
)

ci = read(
    V, "PAIRED_AUROC_BOOTSTRAP.tsv"
)

sens = read(
    I, "BIOLOGICAL_SENSITIVITY_SUMMARY.tsv"
)

ig = read(
    I, "INTEGRATED_GRADIENTS_SUMMARY.tsv"
)

pub = read(
    I, "PUBLISHED_SIGNATURE_PERFORMANCE.tsv"
)

rnd = read(
    I, "MATCHED_RANDOM_MODEL_PERFORMANCE.tsv"
)

primary = internal[
    internal["population"] == "DALLAS_FULL"
]

MODELS = [
    "PATHWAY_LR",
    "PATHWAY_EN",
    "PATHWAY_MLP"
]

MODEL_LABELS = {
    "PATHWAY_LR": "Logistic regression",
    "PATHWAY_EN": "Elastic-net regression",
    "PATHWAY_MLP": "Neural network",
    "AGE_ONLY": "Age only"
}

DALLAS = "#0072B2"
LONDON = "#D55E00"

LR_COLOR = "#009E73"
MLP_COLOR = "#8B4FB4"
EN_COLOR = "#E69F00"
AGE_COLOR = "#64748B"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 18,
    "axes.titlesize": 22,
    "axes.titleweight": "bold",
    "axes.labelsize": 20,
    "axes.labelweight": "bold",
    "xtick.labelsize": 17,
    "ytick.labelsize": 17,
    "legend.fontsize": 15,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 1.4,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none"
})


def panel(ax, letter, title):

    ax.set_title(
        f"{letter}   {title}",
        loc="left",
        pad=20,
        fontweight="bold"
    )

    ax.set_axisbelow(True)

    for tick in (
        ax.get_xticklabels()
        + ax.get_yticklabels()
    ):
        tick.set_fontweight("bold")


def save_figure(fig, basename):

    fig.savefig(
        FIG / f"{basename}.pdf",
        bbox_inches="tight",
        facecolor="white"
    )

    fig.savefig(
        FIG / f"{basename}.svg",
        bbox_inches="tight",
        facecolor="white"
    )

    fig.savefig(
        FIG / f"{basename}.png",
        dpi=600,
        bbox_inches="tight",
        facecolor="white"
    )

    plt.close(fig)

    print("EXPORTED:", basename)



from NN_NETWORK_PANEL_v1_3 import (
    draw_network,
    export_additional_figures
)

_original_save_figure = save_figure
_network_panel_replaced = False

def save_figure(*args, **kwargs):

    global _network_panel_replaced

    objects = list(args) + list(kwargs.values())

    for obj in objects:

        if not hasattr(obj, "axes"):
            continue

        for ax in obj.axes:

            titles = " ".join([
                ax.get_title(),
                ax.get_title(loc="left"),
                ax.get_title(loc="right")
            ]).lower()

            if (
                "neural-network pathway attribution" in titles
                and not _network_panel_replaced
            ):

                draw_network(ax)

                _network_panel_replaced = True

                print(
                    "MAIN_PANEL_C_REPLACEMENT=PASS"
                )

    return _original_save_figure(*args, **kwargs)




def get_auc(model, cohort):

    if cohort == "DALLAS":

        sub = primary[
            primary["model"] == model
        ]

    else:

        sub = external[
            (external["model"] == model)
            & (external["population"] == "LONDON_FULL")
        ]

    assert len(sub) == 1

    return float(sub["AUROC"].iloc[0])


def sensitivity_auc(variant, model, cohort):

    if variant == "ALL_PATHWAYS":
        return get_auc(model, cohort)

    sub = sens[
        (sens["variant"] == variant)
        & (sens["model"] == model)
        & (sens["cohort"] == cohort)
    ]

    assert len(sub) == 1

    return float(sub["AUROC"].iloc[0])


# ===================================================
# 1. PAIRED SENSITIVITY CONFIDENCE INTERVALS
# ===================================================

print("\n=== PAIRED SENSITIVITY CONFIDENCE INTERVALS ===")

oof = read(
    V, "NESTED_CV_OOF_PREDICTIONS.tsv"
)

oof = oof[
    oof["population"] == "DALLAS_FULL"
]

lp = read(
    V, "LONDON_LOCKED_PREDICTIONS.tsv"
)

sp = read(
    I, "BIOLOGICAL_SENSITIVITY_PREDICTIONS.tsv"
)

rng = np.random.default_rng(20261206)

B = 1000

bootstrap_rows = []

for cohort in ["DALLAS", "LONDON"]:

    if cohort == "DALLAS":

        label_df = (
            oof[["sample_id", "label"]]
            .drop_duplicates()
            .sort_values("sample_id")
        )

        ids = label_df["sample_id"].tolist()

        y = label_df["label"].astype(int).to_numpy()

    else:

        ids = lp["sample_id"].tolist()

        y = (
            lp["label"] == "IAV"
        ).astype(int).to_numpy()

    pos = np.flatnonzero(y == 1)
    neg = np.flatnonzero(y == 0)

    wp = rng.multinomial(
        len(pos),
        np.full(len(pos), 1/len(pos)),
        size=B
    )

    wn = rng.multinomial(
        len(neg),
        np.full(len(neg), 1/len(neg)),
        size=B
    )

    def auc_matrix(scores):

        diff = (
            scores[:, pos, None]
            - scores[:, None, neg]
        )

        return (
            (diff > 0).astype(float)
            + 0.5 * (diff == 0)
        ).mean(axis=0)

    def bootstrap_auc(matrix):

        return np.einsum(
            "bi,ij,bj->b",
            wp, matrix, wn,
            optimize=True
        ) / (len(pos) * len(neg))

    for model in ["PATHWAY_LR", "PATHWAY_MLP"]:

        if cohort == "DALLAS":

            source = oof[
                oof["model"] == model
            ]

            full = source.pivot(
                index="repeat",
                columns="sample_id",
                values="score"
            ).loc[:, ids].to_numpy()

        else:

            full = (
                lp.set_index("sample_id")
                .loc[ids, model]
                .to_numpy()
                .reshape(1, -1)
            )

        assert np.isfinite(full).all()

        base = auc_matrix(full)

        base_boot = bootstrap_auc(base)

        for variant in sorted(sens["variant"].unique()):

            sub = sp[
                (sp["variant"] == variant)
                & (sp["model"] == model)
                & (sp["cohort"] == cohort)
            ]

            pred = sub.pivot(
                index="repeat",
                columns="sample_id",
                values="score"
            ).loc[:, ids].to_numpy()

            assert pred.shape == full.shape
            assert np.isfinite(pred).all()

            matrix = auc_matrix(pred)

            boot = bootstrap_auc(matrix)

            delta = boot - base_boot

            low, high = np.percentile(
                boot, [2.5, 97.5]
            )

            dl, dh = np.percentile(
                delta, [2.5, 97.5]
            )

            bootstrap_rows.append({
                "cohort": cohort,
                "model": model,
                "variant": variant,
                "AUROC": float(matrix.mean()),
                "CI95_lower": float(low),
                "CI95_upper": float(high),
                "delta_vs_full_pathways":
                    float(matrix.mean() - base.mean()),
                "delta_CI95_lower": float(dl),
                "delta_CI95_upper": float(dh),
                "bootstrap_replicates": B,
                "interpretation":
                    "Exploratory conditional bootstrap"
            })

boot_df = pd.DataFrame(bootstrap_rows)

boot_df.to_csv(
    TAB / "NN_Paired_Biological_Sensitivity_CI.tsv",
    sep="\t",
    index=False
)

print("Paired bootstrap rows:", len(boot_df))


# ===================================================
# 2. CANDIDATE MAIN FIGURE
# ===================================================

print("\n=== MAIN FIGURE GENERATION ===")

fig, axes = plt.subplots(
    2, 2,
    figsize=(23, 18),
    constrained_layout=True
)

ax = axes[0, 0]

# A: Conditional AUROC confidence intervals.

for j, model in enumerate(MODELS):

    for cohort, color, offset in [
        ("DALLAS_FULL", DALLAS, -0.15),
        ("LONDON_FULL", LONDON, 0.15)
    ]:

        row = ci[
            (ci["population"] == cohort)
            & (ci["comparison"] == model)
        ].iloc[0]

        est = float(row["estimate"])
        lo = float(row["CI95_lower"])
        hi = float(row["CI95_upper"])

        ax.errorbar(
            est,
            j + offset,
            xerr=[
                [est - lo],
                [hi - est]
            ],
            fmt="o",
            color=color,
            markersize=11,
            capsize=5,
            elinewidth=2.5
        )

ax.axvline(
    0.5, linestyle="--",
    color="gray", linewidth=1.5
)

ax.set_yticks(range(3))

ax.set_yticklabels([
    MODEL_LABELS[m] for m in MODELS
])

ax.invert_yaxis()
ax.set_xlim(0.30, 1.00)
ax.set_xlabel("AUROC (conditional 95% CI)")
ax.grid(axis="x", alpha=0.18)

ax.legend(
    handles=[
        Line2D(
            [0], [0], marker="o",
            color=DALLAS,
            label="Dallas (n=107)"
        ),
        Line2D(
            [0], [0], marker="o",
            color=LONDON,
            label="London (n=41)"
        )
    ],
    loc="lower right",
    frameon=False
)

panel(ax, "A", "Internal and external validation")


# B: IFN perturbation sensitivities.

ax = axes[0, 1]

variants = [
    ("ALL_PATHWAYS", "All pathways"),
    ("IFN_ONLY", "IFN only"),
    ("IFN224_EXCLUDED", "IFN224 removed"),
    ("IFN220_EXCLUDED", "IFN220 removed"),
    ("REACTOME_IFN_EXCLUDED", "Reactome IFN removed"),
    ("IFN_SCORE_ADJUSTED", "IFN-score adjusted")
]

series = [
    ("PATHWAY_LR", "DALLAS", DALLAS, "o", -0.27),
    ("PATHWAY_MLP", "DALLAS", DALLAS, "s", -0.09),
    ("PATHWAY_LR", "LONDON", LONDON, "o", 0.09),
    ("PATHWAY_MLP", "LONDON", LONDON, "s", 0.27)
]

for model, cohort, color, marker, offset in series:

    values = [
        sensitivity_auc(v, model, cohort)
        for v, _ in variants
    ]

    ax.scatter(
        values,
        np.arange(len(variants)) + offset,
        color=color,
        marker=marker,
        s=105,
        label=(
            f"{cohort.title()} "
            f"{'LR' if model == 'PATHWAY_LR' else 'MLP'}"
        )
    )

ax.axvline(
    0.5, color="gray",
    linestyle="--"
)

ax.set_yticks(range(len(variants)))
ax.set_yticklabels([b for _, b in variants])
ax.invert_yaxis()
ax.set_xlim(0.4, 0.95)
ax.set_xlabel("AUROC")
ax.grid(axis="x", alpha=0.18)
ax.legend(loc="lower right", frameon=False)

panel(ax, "B", "Interferon sensitivity")


# C: Integrated gradients.

ax = axes[1, 0]

ig_wide = ig.pivot(
    index="feature",
    columns="cohort",
    values="mean_absolute_IG"
).sort_values(
    "DALLAS_OOF",
    ascending=False
)

names = {
    "OXPHOS": "Oxidative phosphorylation",
    "IFN_ALPHA": "IFN-alpha",
    "IFN_GAMMA": "IFN-gamma",
    "COMPLEMENT": "Complement",
    "IL2_STAT5": "IL2–STAT5",
    "IL6_JAK_STAT3": "IL6–JAK–STAT3",
    "GLYCOLYSIS": "Glycolysis",
    "TRANSLATION": "Translation",
    "INFLAMMATION": "Inflammation",
    "TNFA_NFKB": "TNF-alpha–NF-κB"
}

positions = np.arange(len(ig_wide))

ax.barh(
    positions - 0.18,
    ig_wide["DALLAS_OOF"],
    height=0.32,
    color=DALLAS,
    label="Dallas out-of-fold"
)

ax.barh(
    positions + 0.18,
    ig_wide["LONDON_LOCKED"],
    height=0.32,
    color=LONDON,
    label="London locked model"
)

ax.set_yticks(positions)
ax.set_yticklabels([
    names.get(g, g)
    for g in ig_wide.index
])

ax.invert_yaxis()
ax.set_xlabel("Mean absolute integrated gradient")
ax.legend(loc="lower right", frameon=False)
ax.grid(axis="x", alpha=0.15)

panel(ax, "C", "Neural-network pathway attribution")


# D: Published benchmarks.

ax = axes[1, 1]

comparison = [
    ("Chawla 124 genes", "FLU_VS_HEALTHY_124"),
    ("Chawla 179 genes", "FLU_VS_NONFLU_VIRUSES_179"),
    ("Pathway LR", "PATHWAY_LR"),
    ("Pathway elastic-net", "PATHWAY_EN"),
    ("Pathway MLP", "PATHWAY_MLP")
]

for j, (label, key) in enumerate(comparison):

    for cohort, color, offset in [
        ("DALLAS", DALLAS, -0.17),
        ("LONDON", LONDON, 0.17)
    ]:

        if key.startswith("FLU_"):

            value = float(
                pub.loc[
                    (pub["signature"] == key)
                    & (pub["cohort"] == cohort),
                    "AUROC"
                ].iloc[0]
            )

        else:

            value = get_auc(key, cohort)

        ax.barh(
            j + offset,
            value,
            height=0.29,
            color=color
        )

        ax.text(
            value + 0.008,
            j + offset,
            f"{value:.3f}",
            va="center",
            fontsize=14
        )

ax.set_yticks(range(len(comparison)))

ax.set_yticklabels([
    a for a, _ in comparison
])

ax.invert_yaxis()
ax.set_xlim(0, 1.0)
ax.set_xlabel("AUROC")

ax.axvline(
    0.5, color="gray",
    linestyle="--"
)

ax.grid(axis="x", alpha=0.15)

ax.text(
    0.01, -0.13,
    "Published signatures: rank-adapted scoring; "
    "independence unverified.",
    transform=ax.transAxes,
    fontsize=14,
    color="#555555"
)

panel(ax, "D", "Published signature benchmarks")

save_figure(
    fig,
    "NN_Main_Figure_Candidate_v1.3"
)


# ===================================================
# 3. SUPPLEMENTARY FIGURE
# ===================================================

print("\n=== SUPPLEMENTARY FIGURE GENERATION ===")

fig, axes = plt.subplots(
    2, 2,
    figsize=(23, 17),
    constrained_layout=True
)

ax = axes[0, 0]

populations = [
    ("DALLAS_FULL", "Full cohort"),
    ("DALLAS_COMMON_AGE_SUPPORT", "Common age support"),
    ("DALLAS_BELOW_12_MONTHS", "Below 12 months")
]

pos = np.arange(3)

for model, color, offset in [
    ("AGE_ONLY", AGE_COLOR, -0.23),
    ("PATHWAY_LR", LR_COLOR, 0),
    ("PATHWAY_MLP", MLP_COLOR, 0.23)
]:

    values = []

    for population, _ in populations:

        row = internal[
            (internal["population"] == population)
            & (internal["model"] == model)
        ]

        assert len(row) == 1

        values.append(
            float(row["AUROC"].iloc[0])
        )

    ax.bar(
        pos + offset, values,
        width=0.20,
        color=color,
        label=MODEL_LABELS[model]
    )

ax.set_xticks(pos)
ax.set_xticklabels([
    "Full cohort\n(n=107)",
    "Common age\nsupport (n=88)",
    "Below 12 months\n(n=97)"
])

ax.set_ylim(0, 1.0)
ax.set_ylabel("AUROC")
ax.axhline(0.5, color="gray", linestyle="--")
ax.legend(frameon=False)
ax.grid(axis="y", alpha=0.15)

panel(ax, "A", "Age-restriction sensitivity")


# B: Cell-composition proxies.

ax = axes[0, 1]

cell_variants = [
    ("ALL_PATHWAYS", "All pathways"),
    ("CELL_PROXY_ONLY", "Cell proxies only"),
    ("CELL_PROXY_ADJUSTED", "Proxy-adjusted pathways")
]

for model, cohort, color, marker, offset in series:

    values = [
        sensitivity_auc(v, model, cohort)
        for v, _ in cell_variants
    ]

    ax.scatter(
        values,
        np.arange(3) + offset,
        color=color,
        marker=marker,
        s=130,
        label=(
            f"{cohort.title()} "
            f"{'LR' if model == 'PATHWAY_LR' else 'MLP'}"
        )
    )

ax.set_yticks(range(3))
ax.set_yticklabels([
    b for _, b in cell_variants
])

ax.invert_yaxis()
ax.set_xlim(0.4, 0.95)
ax.set_xlabel("AUROC")
ax.axvline(0.5, color="gray", linestyle="--")
ax.legend(frameon=False)
ax.grid(axis="x", alpha=0.15)

panel(ax, "B", "Cell-composition proxy sensitivity")


# C: Matched random panels.

ax = axes[1, 0]

values = rnd["Dallas_mean_AUROC"].to_numpy()

observed = get_auc(
    "PATHWAY_LR", "DALLAS"
)

ax.hist(
    values,
    bins=np.linspace(0.60, 0.90, 13),
    color="#81A9C5",
    edgecolor="white",
    linewidth=1.5
)

ax.axvline(
    values.mean(),
    color="#334155",
    linestyle="--",
    linewidth=2.5,
    label=f"Random mean: {values.mean():.3f}"
)

ax.axvline(
    observed,
    color=LONDON,
    linewidth=3,
    label=f"Pathway model: {observed:.3f}"
)

ax.set_xlabel("Dallas mean nested-CV AUROC")
ax.set_ylabel("Random gene-set panels")
ax.legend(frameon=False)

panel(ax, "C", "Matched random gene-set controls")


# D: Chip-associated sensitivity.

ax = axes[1, 1]

cohorts = [
    "LONDON_FULL",
    "LONDON_MIXED_CHIP",
    "LONDON_WITHIN_CHIP_PAIRS"
]

for model, color, offset in [
    ("PATHWAY_LR", LR_COLOR, -0.23),
    ("PATHWAY_EN", EN_COLOR, 0),
    ("PATHWAY_MLP", MLP_COLOR, 0.23)
]:

    values = []

    for cohort in cohorts:

        row = external[
            (external["population"] == cohort)
            & (external["model"] == model)
        ]

        assert len(row) == 1

        values.append(
            float(row["AUROC"].iloc[0])
        )

    ax.bar(
        pos + offset,
        values,
        width=0.20,
        color=color,
        label=MODEL_LABELS[model]
    )

ax.set_xticks(pos)

ax.set_xticklabels([
    "Full London\n(n=41)",
    "Mixed chips\n(n=24)",
    "Within-chip\n(19 pairs)"
])

ax.set_ylim(0, 1)
ax.set_ylabel("AUROC")
ax.axhline(0.5, color="gray", linestyle="--")
ax.legend(frameon=False)
ax.grid(axis="y", alpha=0.15)

panel(ax, "D", "External chip sensitivity")

save_figure(
    fig,
    "NN_Supplementary_Figure_Candidate_v1.3"
)


# ===================================================
# 4. SUPPLEMENTARY TABLE PACKAGE
# ===================================================

print("\n=== SUPPLEMENTARY TABLE CONSOLIDATION ===")

tables = [
    (P, "PATHWAY_FEATURE_COVERAGE.tsv"),
    (P, "PATHWAY_FEATURE_MEMBERSHIP.tsv"),
    (P, "SAMPLE_EXPRESSION_QC.tsv"),
    (V, "NESTED_CV_MEAN_PERFORMANCE.tsv"),
    (V, "NESTED_CV_REPEAT_METRICS.tsv"),
    (V, "LONDON_EXTERNAL_PERFORMANCE.tsv"),
    (V, "PAIRED_AUROC_BOOTSTRAP.tsv"),
    (I, "BIOLOGICAL_SENSITIVITY_SUMMARY.tsv"),
    (I, "IFN_EXCLUDED_PATHWAY_COVERAGE.tsv"),
    (I, "IFN_REFERENCE_SUMMARY.tsv"),
    (I, "CELL_COMPOSITION_PROXY_MEMBERSHIP.tsv"),
    (I, "MATCHED_RANDOM_MODEL_PERFORMANCE.tsv"),
    (I, "INTEGRATED_GRADIENTS_SUMMARY.tsv"),
    (I, "PATHWAY_ABLATION_PERFORMANCE.tsv"),
    (I, "PAIRWISE_INTERACTION_STABILITY.tsv"),
    (I, "PUBLISHED_SIGNATURE_PERFORMANCE.tsv"),
    (I, "ELASTIC_NET_CONVERGENCE_SENSITIVITY.tsv"),
    (I, "FINAL_NN_LIMITATION_REGISTRY.tsv")
]

for directory, filename in tables:

    src = directory / filename
    dest = TAB / filename

    shutil.copy2(src, dest)

    assert sha(src) == sha(dest)

    print("TABLE:", filename)

# Copy reproducible analysis scripts.

script_dir = PROV / "scripts"
script_dir.mkdir(exist_ok=True)

scripts = [
    "NN_04_FINAL.py",
    "NN_05_detection_recovery.py",
    "NN_05_06_combined.py",
    "NN_07_08_validation.py",
    "NN_09_10_interpretation.py",
    "NN_FINAL_figures.py"
]

for filename in scripts:

    src = (
        ROOT / "scripts/neural_network"
        / filename
    )

    dest = script_dir / filename

    shutil.copy2(src, dest)

    assert sha(src) == sha(dest)


# ===================================================
# 5. SCIENTIFIC CLAIM REGISTRY
# ===================================================

claims = [
    {
        "claim": "Internal pathway discrimination",
        "status": "SUPPORTED",
        "scope": "Dallas nested cross-validation"
    },
    {
        "claim": "Residual discrimination after IFN exclusion",
        "status": "SUPPORTED_INTERNAL",
        "scope": "Reference-membership removal only"
    },
    {
        "claim": "Biological IFN independence",
        "status": "NOT_ESTABLISHED",
        "scope": "IFN-score adjustment reduces performance"
    },
    {
        "claim": "Nonlinear superiority",
        "status": "NOT_SUPPORTED",
        "scope": "MLP does not outperform logistic regression"
    },
    {
        "claim": "Robust external MLP generalization",
        "status": "NOT_SUPPORTED",
        "scope": "London AUROC 0.591"
    },
    {
        "claim": "Metabolic pathway importance",
        "status": "SUPPORTED_MODEL_ATTRIBUTION",
        "scope": "Absolute OXPHOS attribution ranks first; "
                 "signed attribution differs across cohorts"
    },
    {
        "claim": "Curated pathways outperform all random controls",
        "status": "NOT_SUPPORTED",
        "scope": "4 of 30 random panels equal or exceed "
                 "the curated pathway model"
    },
    {
        "claim": "Superior published-signature performance",
        "status": "NOT_SUPPORTED",
        "scope": "Chawla 179-gene benchmark scores higher"
    }
]

pd.DataFrame(claims).to_csv(
    TAB / "NN_FINAL_SCIENTIFIC_CLAIM_REGISTRY.tsv",
    sep="\t",
    index=False
)

summary = {
    "analytical_blocks_completed": 4,
    "biological_data_samples": 148,
    "candidate_main_figures": 1,
    "candidate_supplementary_figures": 1,
    "figure_formats": [
        "PDF", "SVG", "PNG_600dpi"
    ],
    "supplementary_tables":
        len(list(TAB.glob("*.tsv"))),
    "paired_sensitivity_CI_records":
        len(boot_df),
    "model_retraining_performed": False,
    "original_results_modified": False,
    "figure_numbering_finalized": False,
    "manuscript_modified": False,
    "status": "NN_FIGURE_PACKAGE_COMPLETE"
}

(PROV / "SUMMARY.json").write_text(
    json.dumps(summary, indent=2)
)

(OUT / "SUMMARY.json").write_text(
    json.dumps(summary, indent=2)
)

manifest = DEST / "NN_FINAL_SHA256.txt"

with manifest.open("w") as f:

    for p in sorted(DEST.rglob("*")):

        if p.is_file() and p != manifest:

            f.write(
                f"{sha(p)}  "
                f"{p.relative_to(DEST)}\n"
            )

verify(DEST, "NN_FINAL_SHA256.txt")

print("\n=== FINAL SUMMARY ===")
print(json.dumps(summary, indent=2))
print("\nPACKAGE:", DEST)

print("\nNN_FINAL_STATUS=PASS")


assert _network_panel_replaced, (
    "Network panel was not inserted"
)

export_additional_figures()

print("NETWORK_FIGURES_GENERATED=PASS")
