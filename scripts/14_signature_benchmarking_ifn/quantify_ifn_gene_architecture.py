from pathlib import Path
from datetime import datetime, timezone
import hashlib
import subprocess
import json
import numpy as np
import pandas as pd

ROOT = Path.cwd()
OUT = ROOT / "runtime_test_logs/B2-A-05"
PREV = ROOT / "runtime_test_logs/B2-A-04B"

FREEZE = (
    ROOT / "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

HIST = (
    ROOT / "logs/session43/43.02B-02-03/"
    "FROZEN170_FINAL_MEJIAS_COMPARISON.tsv"
)

print("=== B2-A-05: IFN GENE-LEVEL QUANTIFICATION ===")
print("UTC:", datetime.now(timezone.utc).isoformat())

def read(path):
    assert path.is_file(), f"Missing: {path}"
    return pd.read_csv(
        path, sep="\t", dtype=str,
        keep_default_na=False
    )

def save(df, name):
    df.to_csv(
        OUT / name, sep="\t", index=False
    )

def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(
            lambda: f.read(1048576), b""
        ):
            h.update(block)
    return h.hexdigest()

def boolean(series):
    s = series.astype(str).str.strip().str.lower()

    allowed = {
        "true", "false", "1", "0"
    }

    assert set(s.unique()) <= allowed, (
        f"Unexpected boolean values: {s.unique()}"
    )

    return s.isin(["true", "1"])

def verify_manifest(directory, manifest, output):
    result = subprocess.run(
        ["sha256sum", "-c", manifest],
        cwd=directory,
        text=True,
        capture_output=True
    )

    (OUT / output).write_text(
        result.stdout + result.stderr
    )

    assert result.returncode == 0, (
        f"Manifest verification failed: {directory}"
    )

    print("PASS", directory, manifest)

# ==================================================
# 1. Verify preceding checkpoint
# ==================================================

print("\n=== 1. PRECEDING CHECKPOINT ===")

previous = json.loads(
    (PREV / "FINAL_SUMMARY.json").read_text()
)

assert previous["status"] == (
    "DESCRIPTIVE_BENCHMARKING_COMPLETE"
)

assert previous["historical_mejias_discordance"] == 0
assert previous["IFN224_matched_genes"] == 47
assert previous["frozen_architecture_genes"] == 170
assert previous["fisher_tests_performed"] == 0

verify_manifest(
    PREV,
    "OUTPUT_SHA256.txt",
    "B2_A_04B_MANIFEST_VERIFICATION.txt"
)

verify_manifest(
    FREEZE,
    "FREEZE_SHA256.txt",
    "BLOCK1_MANIFEST_VERIFICATION.txt"
)

verify_manifest(
    HIST.parent,
    "OUTPUT_SHA256.txt",
    "HISTORICAL_MANIFEST_VERIFICATION.txt"
)

protected = read(
    FREEZE / "PROTECTED_SOURCE_SHA256.tsv"
)

assert len(protected) == 4

for row in protected.itertuples(index=False):
    assert sha256(ROOT / row.path) == row.sha256
    print("PASS", row.path)

# ==================================================
# 2. Load authoritative inputs
# ==================================================

print("\n=== 2. AUTHORITATIVE INPUTS ===")

inputs = {
    "IFN224":
        FREEZE / "FROZEN_ORIGINAL_IFN224_REFERENCE.tsv",

    "IFN220":
        FREEZE / "FROZEN_COMMON_IFN220_MEMBERSHIP.tsv",

    "Frozen170":
        PREV / "FROZEN170_PRIOR_REPORTING_REGISTRY.tsv",

    "Historical_effects":
        HIST
}

input_hashes = {
    key: sha256(path)
    for key, path in inputs.items()
}

ref224 = read(inputs["IFN224"])
ref220 = read(inputs["IFN220"])
genes = read(inputs["Frozen170"])
hist = read(inputs["Historical_effects"])

for name, df in [
    ("IFN224", ref224),
    ("IFN220", ref220),
    ("Frozen170", genes),
    ("Historical effects", hist)
]:
    print(name, df.shape)
    print("Columns:", list(df.columns))

assert len(ref224) == 224
assert len(ref220) == 220
assert len(genes) == 170
assert len(hist) == 170

assert ref224["current_entrez_id"].is_unique
assert ref220["current_entrez_id"].is_unique
assert genes["frozen_gene_symbol"].is_unique
assert hist["frozen_gene_symbol"].is_unique

assert set(genes["frozen_gene_symbol"]) == set(
    hist["frozen_gene_symbol"]
)

# ==================================================
# 3. Verify IFN reference structure
# ==================================================

print("\n=== 3. IFN REFERENCE STRUCTURE ===")

for df in [ref224, ref220]:
    for column in [
        "IFN_ALPHA",
        "IFN_GAMMA",
        "IFN_UNION"
    ]:
        df[column] = boolean(df[column])

    assert (
        df["IFN_ALPHA"] | df["IFN_GAMMA"]
    ).equals(df["IFN_UNION"])

    assert df["IFN_UNION"].all()

ids224 = set(ref224["current_entrez_id"])
ids220 = set(ref220["current_entrez_id"])

assert ids220 <= ids224
assert len(ids224 - ids220) == 4

reference_comparison = ref220.merge(
    ref224,
    on="current_entrez_id",
    suffixes=("_220", "_224"),
    validate="one_to_one"
)

assert len(reference_comparison) == 220

for column in [
    "IFN_ALPHA",
    "IFN_GAMMA",
    "IFN_UNION"
]:
    assert (
        reference_comparison[column + "_220"]
        == reference_comparison[column + "_224"]
    ).all()

reference_summary = []

for name, df in [
    ("IFN224", ref224),
    ("IFN220", ref220)
]:
    a = df["IFN_ALPHA"]
    g = df["IFN_GAMMA"]

    reference_summary.append({
        "reference": name,
        "total_genes": len(df),
        "IFN_alpha_inclusive": int(a.sum()),
        "IFN_gamma_inclusive": int(g.sum()),
        "IFN_alpha_only": int((a & ~g).sum()),
        "IFN_gamma_only": int((g & ~a).sum()),
        "IFN_alpha_gamma_shared": int((a & g).sum())
    })

reference_summary = pd.DataFrame(
    reference_summary
)

save(
    reference_summary,
    "IFN_REFERENCE_STRUCTURE.tsv"
)

print(reference_summary.to_string(index=False))

excluded = ref224.loc[
    ~ref224["current_entrez_id"].isin(ids220)
].copy()

save(
    excluded,
    "IFN224_NOT_IN_IFN220.tsv"
)

print("\nFour genes outside common IFN220:")
print(excluded.to_string(index=False))

# ==================================================
# 4. Partition frozen architecture
# ==================================================

print("\n=== 4. FROZEN170 IFN PARTITION ===")

alpha_ids = set(
    ref224.loc[
        ref224["IFN_ALPHA"],
        "current_entrez_id"
    ]
)

gamma_ids = set(
    ref224.loc[
        ref224["IFN_GAMMA"],
        "current_entrez_id"
    ]
)

genes["IFN224_member"] = (
    genes["current_entrez_id"].isin(ids224)
)

genes["IFN220_member"] = (
    genes["current_entrez_id"].isin(ids220)
)

genes["IFN_alpha_member"] = (
    genes["current_entrez_id"].isin(alpha_ids)
)

genes["IFN_gamma_member"] = (
    genes["current_entrez_id"].isin(gamma_ids)
)

genes["IFN_partition"] = np.select(
    [
        genes["IFN_alpha_member"]
        & genes["IFN_gamma_member"],

        genes["IFN_alpha_member"]
        & ~genes["IFN_gamma_member"],

        genes["IFN_gamma_member"]
        & ~genes["IFN_alpha_member"]
    ],
    [
        "IFN_ALPHA_GAMMA_SHARED",
        "IFN_ALPHA_ONLY",
        "IFN_GAMMA_ONLY"
    ],
    default="OUTSIDE_IFN224"
)

assert (
    genes["IFN224_member"]
    == boolean(genes["IFN_ORIGINAL_224_match"])
).all()

assert genes["IFN224_member"].sum() == 47

assert (
    genes["IFN_alpha_member"]
    | genes["IFN_gamma_member"]
).equals(genes["IFN224_member"])

assert (
    ~genes["IFN224_member"]
).sum() == 123

print(
    genes["IFN_partition"]
    .value_counts()
    .to_string()
)

# ==================================================
# 5. Architecture-specific quantification
# ==================================================

print("\n=== 5. ARCHITECTURE SUMMARY ===")

architectures = [
    "ALL_170",
    "Shared core",
    "Influenza-amplified",
    "RSV-amplified"
]

expected = {
    "ALL_170": (170, 47, 123),
    "Shared core": (130, 19, 111),
    "Influenza-amplified": (37, 28, 9),
    "RSV-amplified": (3, 0, 3)
}

def subset_architecture(df, architecture):
    if architecture == "ALL_170":
        return df.copy()

    return df.loc[
        df["architecture_class"].eq(architecture)
    ].copy()

records = []

for architecture in architectures:

    z = subset_architecture(
        genes, architecture
    )

    a = z["IFN_alpha_member"]
    g = z["IFN_gamma_member"]
    u = z["IFN224_member"]

    n = len(z)
    n_ifn = int(u.sum())
    n_outside = int((~u).sum())

    assert (
        n, n_ifn, n_outside
    ) == expected[architecture]

    records.append({
        "architecture": architecture,
        "total_genes": n,

        "IFN_alpha_inclusive":
            int(a.sum()),

        "IFN_gamma_inclusive":
            int(g.sum()),

        "IFN_alpha_only":
            int((a & ~g).sum()),

        "IFN_gamma_only":
            int((g & ~a).sum()),

        "IFN_alpha_gamma_shared":
            int((a & g).sum()),

        "IFN224_member": n_ifn,

        "IFN224_member_pct":
            100 * n_ifn / n,

        "IFN220_member":
            int(z["IFN220_member"].sum()),

        "IFN224_not_IFN220":
            int(
                (
                    z["IFN224_member"]
                    & ~z["IFN220_member"]
                ).sum()
            ),

        "outside_IFN224": n_outside,

        "outside_IFN224_pct":
            100 * n_outside / n
    })

architecture_summary = pd.DataFrame(records)

assert (
    architecture_summary["IFN_alpha_only"]
    + architecture_summary["IFN_gamma_only"]
    + architecture_summary["IFN_alpha_gamma_shared"]
    == architecture_summary["IFN224_member"]
).all()

save(
    architecture_summary,
    "ARCHITECTURE_IFN_PARTITION_SUMMARY.tsv"
)

print(
    architecture_summary.round(4)
    .to_string(index=False)
)

# ==================================================
# 6. Attach original expression effects
# ==================================================

print("\n=== 6. ORIGINAL EXPRESSION EFFECTS ===")

contrasts = {
    "GPL6884_Influenza_vs_Healthy":
        ("flu_logFC", "flu_FDR"),

    "GPL6884_RSV_vs_Healthy":
        ("rsv6884_logFC", "rsv6884_FDR"),

    "GPL6884_Influenza_vs_RSV":
        ("flu_vs_rsv_logFC", "flu_vs_rsv_FDR"),

    "GPL10558_RSV_vs_Healthy":
        ("rsv10558_logFC", "rsv10558_FDR")
}

effect_columns = [
    column
    for pair in contrasts.values()
    for column in pair
]

required = [
    "frozen_gene_symbol",
    "architecture_class",
    "current_entrez_id"
] + effect_columns

assert set(required) <= set(hist.columns)

alignment = genes[[
    "frozen_gene_symbol",
    "architecture_class",
    "current_entrez_id"
]].merge(
    hist[[
        "frozen_gene_symbol",
        "architecture_class",
        "current_entrez_id"
    ]],
    on="frozen_gene_symbol",
    suffixes=("_current", "_historical"),
    validate="one_to_one"
)

assert len(alignment) == 170

for column in [
    "architecture_class",
    "current_entrez_id"
]:
    assert (
        alignment[column + "_current"]
        == alignment[column + "_historical"]
    ).all()

genes = genes.merge(
    hist[["frozen_gene_symbol"] + effect_columns],
    on="frozen_gene_symbol",
    validate="one_to_one"
)

assert len(genes) == 170

missing_records = []

for column in effect_columns:

    original = genes[column].copy()

    numeric = pd.to_numeric(
        original, errors="coerce"
    )

    invalid = (
        numeric.isna()
        & ~original.str.strip().str.upper().isin(
            ["", "NA", "NAN", "NONE", "NULL"]
        )
    )

    assert not invalid.any(), (
        f"Invalid numeric values in {column}"
    )

    assert np.isfinite(numeric.dropna()).all()

    if column.endswith("_FDR"):
        assert numeric.dropna().between(0, 1).all()

    genes[column] = numeric

    missing_records.append({
        "column": column,
        "available": int(numeric.notna().sum()),
        "missing": int(numeric.isna().sum())
    })

missing = pd.DataFrame(missing_records)

save(
    missing,
    "EXPRESSION_EFFECT_AVAILABILITY.tsv"
)

print(missing.to_string(index=False))

# ==================================================
# 7. Descriptive effect distributions
# ==================================================

print("\n=== 7. EFFECT DISTRIBUTIONS ===")

partitions = [
    "ALL_GENES",
    "WITHIN_IFN224",
    "OUTSIDE_IFN224",
    "IFN_ALPHA_ONLY",
    "IFN_GAMMA_ONLY",
    "IFN_ALPHA_GAMMA_SHARED"
]

def subset_partition(df, partition):

    if partition == "ALL_GENES":
        return df.copy()

    if partition == "WITHIN_IFN224":
        return df.loc[df["IFN224_member"]].copy()

    if partition == "OUTSIDE_IFN224":
        return df.loc[~df["IFN224_member"]].copy()

    return df.loc[
        df["IFN_partition"].eq(partition)
    ].copy()

effect_records = []

for architecture in architectures:

    a = subset_architecture(
        genes, architecture
    )

    for partition in partitions:

        z = subset_partition(a, partition)

        for contrast, (lfc, fdr) in contrasts.items():

            effects = z[lfc].dropna()

            valid_fdr = z[fdr].dropna()

            joint = z.loc[
                z[lfc].notna()
                & z[fdr].notna()
            ]

            significant = joint.loc[
                joint[fdr] < 0.05
            ]

            effect_records.append({
                "architecture": architecture,
                "IFN_partition": partition,
                "contrast": contrast,

                "membership_genes": len(z),
                "logFC_available": len(effects),
                "FDR_available": len(valid_fdr),
                "jointly_evaluable": len(joint),

                "missing_logFC":
                    len(z) - len(effects),

                "mean_logFC":
                    effects.mean(),

                "median_logFC":
                    effects.median(),

                "logFC_Q1":
                    effects.quantile(0.25),

                "logFC_Q3":
                    effects.quantile(0.75),

                "median_absolute_logFC":
                    effects.abs().median(),

                "mean_absolute_logFC":
                    effects.abs().mean(),

                "positive_logFC":
                    int((effects > 0).sum()),

                "negative_logFC":
                    int((effects < 0).sum()),

                "zero_logFC":
                    int((effects == 0).sum()),

                "original_FDR_lt_0.05":
                    int((valid_fdr < 0.05).sum()),

                "significant_positive":
                    int((significant[lfc] > 0).sum()),

                "significant_negative":
                    int((significant[lfc] < 0).sum()),

                "new_inferential_test": False
            })

effects = pd.DataFrame(effect_records)

assert len(effects) == 96

assert not effects.duplicated([
    "architecture",
    "IFN_partition",
    "contrast"
]).any()

assert (
    effects["positive_logFC"]
    + effects["negative_logFC"]
    + effects["zero_logFC"]
    == effects["logFC_available"]
).all()

save(
    effects,
    "IFN_PARTITION_EXPRESSION_EFFECTS.tsv"
)

primary_effects = effects.loc[
    effects["IFN_partition"].isin([
        "WITHIN_IFN224",
        "OUTSIDE_IFN224"
    ])
].copy()

assert len(primary_effects) == 32

save(
    primary_effects,
    "PRIMARY_IFN_EXPRESSION_COMPARISONS.tsv"
)

print(
    primary_effects[[
        "architecture",
        "IFN_partition",
        "contrast",
        "membership_genes",
        "logFC_available",
        "median_logFC",
        "median_absolute_logFC",
        "original_FDR_lt_0.05",
        "significant_positive",
        "significant_negative"
    ]].round(4).to_string(index=False)
)

# ==================================================
# 8. Common-background and probe sensitivity
# ==================================================

print("\n=== 8. MEMBERSHIP SENSITIVITY ===")

genes["common_background_eligible"] = boolean(
    genes["common_background_eligible"]
)

genes["probe_specificity_flag"] = boolean(
    genes["probe_specificity_flag"]
)

assert genes["common_background_eligible"].sum() == 165
assert genes["probe_specificity_flag"].sum() == 2

sensitivity_records = []

for architecture in architectures:

    z = subset_architecture(
        genes, architecture
    )

    subsets = {
        "FULL_ARCHITECTURE": z,

        "COMMON_BACKGROUND":
            z.loc[z["common_background_eligible"]],

        "PROBE_SENSITIVITY":
            z.loc[~z["probe_specificity_flag"]],

        "COMMON_AND_PROBE":
            z.loc[
                z["common_background_eligible"]
                & ~z["probe_specificity_flag"]
            ]
    }

    for mode, x in subsets.items():

        n = len(x)
        k = int(x["IFN224_member"].sum())

        sensitivity_records.append({
            "architecture": architecture,
            "mode": mode,
            "evaluated_genes": n,
            "IFN224_member": k,
            "outside_IFN224": n - k,
            "IFN224_member_pct":
                100 * k / n if n else np.nan
        })

sensitivity = pd.DataFrame(
    sensitivity_records
)

assert len(sensitivity) == 16

save(
    sensitivity,
    "IFN_MEMBERSHIP_SENSITIVITY.tsv"
)

print(
    sensitivity.round(4)
    .to_string(index=False)
)

# ==================================================
# 9. Save gene-level evidence
# ==================================================

print("\n=== 9. GENE-LEVEL EVIDENCE ===")

save(
    genes,
    "FROZEN170_IFN_GENE_LEVEL_REGISTRY.tsv"
)

save(
    genes.loc[genes["IFN224_member"]],
    "FROZEN47_WITHIN_IFN224.tsv"
)

save(
    genes.loc[~genes["IFN224_member"]],
    "FROZEN123_OUTSIDE_IFN224.tsv"
)

print("\nInfluenza-amplified genes outside IFN224:")

print(
    genes.loc[
        genes["architecture_class"].eq(
            "Influenza-amplified"
        )
        & ~genes["IFN224_member"],
        [
            "frozen_gene_symbol",
            "current_gene_symbol",
            "flu_logFC",
            "rsv6884_logFC",
            "flu_vs_rsv_logFC",
            "rsv10558_logFC"
        ]
    ].to_string(index=False)
)

restrictions = [
    (
        "REFERENCE_MEMBERSHIP",
        "Outside IFN224 does not mean biologically "
        "independent of interferon signaling."
    ),
    (
        "IFN224",
        "Original reference governs exclusion analyses."
    ),
    (
        "IFN220",
        "Common reference governs platform-specific scoring."
    ),
    (
        "EFFECT_DISTRIBUTIONS",
        "Descriptive summaries of selected genes; "
        "not independent validation."
    ),
    (
        "ORIGINAL_FDR",
        "Historical FDR values retained without refitting."
    ),
    (
        "EMPTY_PARTITIONS",
        "Empty subsets have undefined effect summaries."
    ),
    (
        "STATISTICAL_TESTS",
        "No Fisher, Wilcoxon, t-test or new FDR calculated."
    ),
    (
        "RSV_AMPLIFIED",
        "Three-gene component requires cautious interpretation."
    ),
    (
        "NOVELTY",
        "No individual gene novelty claim authorized."
    ),
    (
        "CONDITIONAL_ANALYSIS",
        "IFN-conditioned differential expression deferred "
        "to Block 2B."
    )
]

save(
    pd.DataFrame(
        restrictions,
        columns=["scope", "restriction"]
    ),
    "INTERPRETATION_RESTRICTIONS.tsv"
)

# ==================================================
# 10. Final integrity and manifest
# ==================================================

print("\n=== 10. FINAL INTEGRITY ===")

for row in protected.itertuples(index=False):
    assert sha256(ROOT / row.path) == row.sha256
    print("PASS", row.path)

for key, path in inputs.items():
    assert sha256(path) == input_hashes[key]

save(
    pd.DataFrame([
        {
            "input": key,
            "path": str(inputs[key].relative_to(ROOT)),
            "sha256": value
        }
        for key, value in input_hashes.items()
    ]),
    "INPUT_SHA256.tsv"
)

report = {
    "task": "B2-A-05",
    "preceding_manifest_verified": True,
    "block1_manifest_verified": True,
    "historical_manifest_verified": True,
    "protected_sources_verified": 4,

    "frozen_architecture_genes": len(genes),
    "IFN224_reference_genes": len(ref224),
    "IFN220_reference_genes": len(ref220),

    "architecture_IFN224_members":
        int(genes["IFN224_member"].sum()),

    "architecture_IFN220_members":
        int(genes["IFN220_member"].sum()),

    "architecture_outside_IFN224":
        int((~genes["IFN224_member"]).sum()),

    "architecture_IFN_alpha_only":
        int(
            genes["IFN_partition"]
            .eq("IFN_ALPHA_ONLY").sum()
        ),

    "architecture_IFN_gamma_only":
        int(
            genes["IFN_partition"]
            .eq("IFN_GAMMA_ONLY").sum()
        ),

    "architecture_IFN_alpha_gamma_shared":
        int(
            genes["IFN_partition"]
            .eq("IFN_ALPHA_GAMMA_SHARED").sum()
        ),

    "architecture_partition_summary_rows":
        len(architecture_summary),

    "effect_distribution_records": len(effects),
    "primary_effect_records": len(primary_effects),
    "membership_sensitivity_records": len(sensitivity),

    "historical_IFN224_discrepancies": 0,
    "new_inferential_tests": 0,
    "conditional_DE_performed": False,
    "sample_level_scoring_performed": False,
    "biological_IFN_independence_claim_authorized": False,
    "frozen_membership_modified": False,
    "protected_sources_modified": 0,

    "status": "IFN_GENE_LEVEL_QUANTIFICATION_COMPLETE"
}

(OUT / "FINAL_SUMMARY.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

manifest_files = sorted(
    list(OUT.glob("*.tsv"))
    + list(OUT.glob("*_VERIFICATION.txt"))
    + [
        OUT / "FINAL_SUMMARY.json",
        OUT / "quantify_ifn_gene_architecture.py"
    ]
)

with (OUT / "OUTPUT_SHA256.txt").open("w") as f:
    for path in manifest_files:
        f.write(
            f"{sha256(path)}  {path.name}\n"
        )

verify_manifest(
    OUT,
    "OUTPUT_SHA256.txt",
    "FINAL_OUTPUT_VERIFICATION.txt"
)

print(json.dumps(report, indent=2))

print("\nB2_A_05=" + report["status"])

