from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import subprocess
import numpy as np
import pandas as pd

ROOT = Path.cwd()
LOG = ROOT / "runtime_test_logs"
OUT = LOG / "B2-B-III-A"
PRIMARY = LOG / "B2-B-II"
ACCEPTED = LOG / "B2-B-II-R03"

def read(p):
    return pd.read_csv(
        p, sep="\t",
        dtype={
            "gene_symbol": str,
            "entrez_gene_id": str,
            "probe_id": str
        }
    )

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()

def save(df, name):
    df.to_csv(OUT / name, sep="\t", index=False)

audit = read(OUT / "SENSITIVITY_MODEL_AUDIT.tsv")

assert len(audit)==12
assert audit["genes"].sum()==323238

architecture = read(
    LOG / "B2-A-05/FROZEN170_IFN_GENE_LEVEL_REGISTRY.tsv"
)

assert len(architecture)==170

architecture["IFN224_member"] = (
    architecture["IFN224_member"]
    .astype(str).str.lower().eq("true")
)

architecture["common_background_eligible"] = (
    architecture["common_background_eligible"]
    .astype(str).str.lower().eq("true")
)

assert architecture["IFN224_member"].sum()==47
assert architecture["common_background_eligible"].sum()==165

keys = ["gene_symbol", "entrez_gene_id", "probe_id"]

genome = []
frozen = []
summaries = []

def summarize(df, model, contrast, stratum):

    x = df.loc[df["evaluable"]]
    baseline = x.loc[x["original_significant"]]

    return {
        "model": model,
        "contrast": contrast,
        "stratum": stratum,
        "genes": len(df),
        "evaluable": len(x),
        "original_FDR05": len(baseline),
        "primary_IFN220_FDR05": int(
            x["primary_significant"].sum()
        ),
        "sensitivity_FDR05": int(
            x["sensitivity_significant"].sum()
        ),
        "original_direction_and_FDR_retained": int(
            x["retained"].sum()
        ),
        "retention_percent": (
            100*x["retained"].sum()/len(baseline)
            if len(baseline) else np.nan
        ),
        "primary_direction_and_FDR_retained": int(
            x["primary_retained"].sum()
        ),
        "primary_sensitivity_logFC_pearson": (
            x["logFC_primary"].corr(
                x["logFC_sensitivity"]
            ) if len(x)>1 else np.nan
        ),
        "median_absolute_attenuation": (
            x["logFC_original"].abs() -
            x["logFC_sensitivity"].abs()
        ).median()
    }

for row in audit.itertuples(index=False):

    c = row.contrast
    m = row.model

    original = read(
        PRIMARY / f"{c}_ORIGINAL_REPLAY.tsv"
    )

    primary = read(
        PRIMARY / f"{c}_IFN220_CONDITIONAL.tsv"
    )

    sensitivity = read(OUT / row.file)

    cols = keys + ["logFC", "adj.P.Val", "P.Value", "t"]

    def rename(df, label):
        return df[cols].rename(columns={
            k: f"{k}_{label}"
            for k in cols if k not in keys
        })

    for table in [original, primary, sensitivity]:
        assert not table.duplicated(keys).any()

    df = rename(original, "original").merge(
        rename(primary, "primary"),
        on=keys, validate="one_to_one"
    ).merge(
        rename(sensitivity, "sensitivity"),
        on=keys, validate="one_to_one"
    )

    assert len(df)==row.genes

    df.insert(0, "platform", row.platform)
    df.insert(1, "contrast", c)
    df.insert(2, "model", m)

    a = df["logFC_original"]
    b = df["logFC_primary"]
    d = df["logFC_sensitivity"]

    q0 = df["adj.P.Val_original"]
    q1 = df["adj.P.Val_primary"]
    q2 = df["adj.P.Val_sensitivity"]

    df["evaluable"] = (
        np.isfinite(a) & np.isfinite(b) &
        np.isfinite(d) & np.isfinite(q0) &
        np.isfinite(q1) & np.isfinite(q2)
    )

    df["original_significant"] = q0.lt(0.05)
    df["primary_significant"] = q1.lt(0.05)
    df["sensitivity_significant"] = q2.lt(0.05)

    df["retained"] = (
        df["evaluable"] &
        df["original_significant"] &
        df["sensitivity_significant"] &
        np.sign(a).eq(np.sign(d)) &
        a.ne(0) & d.ne(0)
    )

    df["primary_retained"] = (
        df["evaluable"] &
        df["primary_significant"] &
        df["sensitivity_significant"] &
        np.sign(b).eq(np.sign(d)) &
        b.ne(0) & d.ne(0)
    )

    genome.append(df)

    summaries.append(summarize(
        df, m, c, "GENOME_WIDE"
    ))

    f = architecture[[
        "frozen_gene_symbol",
        "architecture_class",
        "IFN224_member",
        "common_background_eligible",
        "probe_specificity_flag"
    ]].merge(
        df,
        left_on="frozen_gene_symbol",
        right_on="gene_symbol",
        validate="one_to_one"
    )

    assert len(f)==170

    frozen.append(f)

    strata = {
        "ALL_170": f,
        "Shared core": f.loc[
            f["architecture_class"].eq("Shared core")
        ],
        "Influenza-amplified": f.loc[
            f["architecture_class"].eq("Influenza-amplified")
        ],
        "RSV-amplified": f.loc[
            f["architecture_class"].eq("RSV-amplified")
        ],
        "IFN224_members": f.loc[f["IFN224_member"]],
        "Outside_IFN224": f.loc[~f["IFN224_member"]],
        "Strict_common_165": f.loc[
            f["common_background_eligible"]
        ],
        "Outside_IFN224_strict_118": f.loc[
            f["common_background_eligible"] &
            ~f["IFN224_member"]
        ]
    }

    for label, subset in strata.items():
        summaries.append(summarize(
            subset, m, c, label
        ))

genome = pd.concat(genome, ignore_index=True)
frozen = pd.concat(frozen, ignore_index=True)
summary = pd.DataFrame(summaries)

assert len(genome)==323238
assert len(frozen)==2040
assert len(summary)==108

save(genome, "GENOME_WIDE_IFN_SENSITIVITY.tsv")
save(frozen, "FROZEN170_IFN_SENSITIVITY.tsv")
save(summary, "IFN_SENSITIVITY_SUMMARY.tsv")

# ==================================================
# Cross-model robustness of the frozen architecture
# ==================================================

wide = frozen.pivot(
    index=["frozen_gene_symbol", "contrast"],
    columns="model",
    values=["retained", "primary_retained"]
)

wide.columns = [
    f"{a}__{b}" for a,b in wide.columns
]

wide = wide.reset_index()

models = [
    "IFN_alpha96",
    "IFN_gamma196",
    "IFN_PLATFORM_SPECIFIC"
]

wide["retained_all_three_sensitivity_models"] = (
    wide[[f"retained__{m}" for m in models]]
    .eq(True).all(axis=1)
)

primary_frozen = read(
    ACCEPTED / "FROZEN170_CONDITIONAL_COMPARISON.tsv"
)

primary_frozen["primary_IFN220_retained"] = (
    primary_frozen["retained"]
    .astype(str).str.lower().eq("true")
)

wide = wide.merge(
    primary_frozen[[
        "frozen_gene_symbol",
        "contrast",
        "primary_IFN220_retained"
    ]],
    on=["frozen_gene_symbol", "contrast"],
    validate="one_to_one"
)

wide["retained_all_four_IFN_models"] = (
    wide["retained_all_three_sensitivity_models"] &
    wide["primary_IFN220_retained"]
)

wide = wide.merge(
    architecture[[
        "frozen_gene_symbol",
        "architecture_class",
        "IFN224_member",
        "common_background_eligible"
    ]],
    on="frozen_gene_symbol",
    validate="many_to_one"
)

assert len(wide)==680

save(wide, "CROSS_IFN_MODEL_ROBUSTNESS.tsv")

robustness = []

for contrast, group in wide.groupby("contrast"):

    strata = {
        "ALL_170": group,
        "Shared core": group.loc[
            group["architecture_class"].eq("Shared core")
        ],
        "Influenza-amplified": group.loc[
            group["architecture_class"].eq(
                "Influenza-amplified"
            )
        ],
        "RSV-amplified": group.loc[
            group["architecture_class"].eq("RSV-amplified")
        ],
        "IFN224_members": group.loc[
            group["IFN224_member"]
        ],
        "Outside_IFN224": group.loc[
            ~group["IFN224_member"]
        ],
        "Outside_IFN224_strict_118": group.loc[
            ~group["IFN224_member"] &
            group["common_background_eligible"]
        ]
    }

    for label, subset in strata.items():
        robustness.append({
            "contrast": contrast,
            "stratum": label,
            "genes": len(subset),
            "primary_IFN220_retained": int(
                subset["primary_IFN220_retained"].sum()
            ),
            "all_three_alternatives_retained": int(
                subset[
                    "retained_all_three_sensitivity_models"
                ].sum()
            ),
            "all_four_IFN_models_retained": int(
                subset["retained_all_four_IFN_models"].sum()
            )
        })

robustness = pd.DataFrame(robustness)

save(
    robustness,
    "CROSS_IFN_MODEL_ROBUSTNESS_SUMMARY.tsv"
)

direct = wide.loc[
    wide["contrast"].eq("flu_vs_rsv") &
    wide["retained_all_four_IFN_models"]
]

save(direct, "ROBUST_DIRECT_PATHOGEN_GENES.tsv")

print("\n=== GENOME-WIDE SENSITIVITY RESULTS ===")

print(summary.loc[
    summary["stratum"].eq("GENOME_WIDE"),
    [
        "model", "contrast",
        "original_FDR05",
        "primary_IFN220_FDR05",
        "sensitivity_FDR05",
        "original_direction_and_FDR_retained",
        "retention_percent"
    ]
].to_string(index=False))

print("\n=== CROSS-MODEL ARCHITECTURE ROBUSTNESS ===")

print(robustness.to_string(index=False))

print("\n=== ROBUST DIRECT PATHOGEN GENES ===")

print(direct[[
    "frozen_gene_symbol",
    "architecture_class",
    "IFN224_member",
    "common_background_eligible"
]].to_string(index=False))

# Verify that the preceding inputs remain unchanged.

for directory, manifest in [
    (ACCEPTED, "OUTPUT_SHA256.txt"),
    (PRIMARY, "PROTOCOL_SHA256.txt"),
    (OUT, "PROTOCOL_SHA256.txt")
]:
    subprocess.run(
        ["sha256sum", "-c", manifest, "--quiet"],
        cwd=directory, check=True
    )

for registry in [
    PRIMARY / "VERIFIED_INPUT_SHA256.tsv",
    ACCEPTED / "COMPLETED_DE_SOURCE_SHA256.tsv"
]:
    for row in read(registry).itertuples(index=False):
        assert sha(ROOT / row.path)==row.sha256

B1 = ROOT / (
    "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

B2A = ROOT / (
    "logs/session44/B2-A-FREEZE/"
    "BLOCK2A_FINAL_FREEZE_v1.0"
)

for directory in [B1, B2A]:
    subprocess.run(
        ["sha256sum", "-c", "FREEZE_SHA256.txt", "--quiet"],
        cwd=directory, check=True
    )

protected = read(B1 / "PROTECTED_SOURCE_SHA256.tsv")

assert len(protected)==4

for row in protected.itertuples(index=False):
    assert sha(ROOT / row.path)==row.sha256

final = {
    "task": "B2-B-III-A",
    "utc": datetime.now(timezone.utc).isoformat(),
    "sensitivity_protocol_frozen": True,
    "alternative_platform_models": 6,
    "alternative_contrasts": 12,
    "genome_wide_records": len(genome),
    "frozen_architecture_records": len(frozen),
    "sensitivity_summary_records": len(summary),
    "cross_model_robustness_records": len(wide),
    "robust_direct_pathogen_genes": len(direct),
    "robust_direct_outside_IFN224": int(
        (~direct["IFN224_member"]).sum()
    ),
    "robust_direct_outside_IFN224_strict": int(
        (
            ~direct["IFN224_member"] &
            direct["common_background_eligible"]
        ).sum()
    ),
    "protected_sources_verified": 4,
    "protected_sources_modified": 0,
    "frozen_architecture_modified": False,
    "self_inclusion_sensitivity_complete": False,
    "sample_influence_complete": False,
    "github_sync_verified": False,
    "biological_IFN_independence_claim_authorized": False,
    "status": "ALTERNATIVE_IFN_SENSITIVITY_COMPLETE"
}

(OUT / "FINAL_SUMMARY.json").write_text(
    json.dumps(final, indent=2)+"\n"
)

with (OUT / "OUTPUT_SHA256.txt").open("w") as f:
    for p in sorted(OUT.iterdir()):
        if p.is_file() and p.name not in {
            "OUTPUT_SHA256.txt", "EXECUTION.log"
        }:
            f.write(f"{sha(p)}  {p.name}\n")

subprocess.run(
    ["sha256sum", "-c", "OUTPUT_SHA256.txt", "--quiet"],
    cwd=OUT, check=True
)

print("\n=== FINAL SUMMARY ===")
print(json.dumps(final, indent=2))

print("\nB2_B_09_10=PASS")
print("B2_B_III_A=PASS")
