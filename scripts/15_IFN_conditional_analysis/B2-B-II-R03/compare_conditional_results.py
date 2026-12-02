from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import subprocess
import numpy as np
import pandas as pd

ROOT = Path.cwd()
LOG = ROOT / "runtime_test_logs"
SRC = LOG / "B2-B-II"
REC = LOG / "B2-B-II-R02"
OUT = LOG / "B2-B-II-R03"

B1 = ROOT / (
    "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

B2A = ROOT / (
    "logs/session44/B2-A-FREEZE/"
    "BLOCK2A_FINAL_FREEZE_v1.0"
)

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()

def read(p):
    return pd.read_csv(
        p, sep="\t",
        dtype={
            "gene_symbol": str,
            "entrez_gene_id": str,
            "probe_id": str
        }
    )

def save(df, name):
    df.to_csv(OUT / name, sep="\t", index=False)

def save_json(obj, name):
    (OUT / name).write_text(
        json.dumps(obj, indent=2) + "\n"
    )

def verify(directory, manifest):
    subprocess.run(
        ["sha256sum", "-c", manifest, "--quiet"],
        cwd=directory, check=True
    )

print("=== B2-B-II-R03: COMPARISON RECOVERY ===")

# ==================================================
# 1. Accept completed statistical models
# ==================================================

verify(SRC, "PROTOCOL_SHA256.txt")
verify(B1, "FREEZE_SHA256.txt")
verify(B2A, "FREEZE_SHA256.txt")

assert (
    SRC / "ORIGINAL_REPLAY_PASS.txt"
).read_text().strip() == "ORIGINAL_REPLAY_PASS"

replay = read(SRC / "ORIGINAL_REPLAY_NUMERIC_AUDIT.tsv")
audit = read(SRC / "PRIMARY_CONDITIONAL_MODEL_AUDIT.tsv")

assert len(replay) == 24
assert replay["discrepancies"].sum() == 0
assert len(audit) == 4
assert audit["BH_verified"].astype(str).str.lower().eq("true").all()
assert audit["rank"].eq(audit["coefficients"]).all()

expected_counts = {
    "rsv10558": (31426, 378, 3),
    "rsv6884": (25440, 7673, 4377),
    "flu": (25440, 3501, 669),
    "flu_vs_rsv": (25440, 4698, 4732)
}

inputs = read(SRC / "VERIFIED_INPUT_SHA256.tsv")

for row in inputs.itertuples(index=False):
    assert sha(ROOT / row.path) == row.sha256

protected = read(B1 / "PROTECTED_SOURCE_SHA256.tsv")

assert len(protected) == 4

for row in protected.itertuples(index=False):
    assert sha(ROOT / row.path) == row.sha256

producer = REC / "run_primary_conditional_limma.R"

assert sha(producer) == (
    "7f9e12898d3e7f292ad172138a5c011b"
    "516b2a01af1280c71d0c7a70f504c07b"
)

execution = (REC / "EXECUTION.log").read_text()

assert "ALL FOUR ORIGINAL CONTRASTS: PASS" in execution
assert "PRIMARY_IFN220_CONDITIONAL_MODELS=PASS" in execution

print("Original replay: 4/4 PASS")
print("Original numeric comparisons: 24/24 PASS")
print("Conditional models: 4/4 PASS")
print("Protected sources: 4/4 PASS")

# ==================================================
# 2. Load frozen architecture
# ==================================================

architecture = read(
    LOG / "B2-A-05/FROZEN170_IFN_GENE_LEVEL_REGISTRY.tsv"
)

assert len(architecture) == 170
assert architecture["frozen_gene_symbol"].is_unique

assert architecture["architecture_class"].value_counts().to_dict() == {
    "Shared core": 130,
    "Influenza-amplified": 37,
    "RSV-amplified": 3
}

def boolean(s):
    values = s.astype(str).str.lower()
    assert values.isin(["true", "false"]).all()
    return values.eq("true")

architecture["IFN224_member"] = boolean(
    architecture["IFN224_member"]
)

architecture["common_background_eligible"] = boolean(
    architecture["common_background_eligible"]
)

assert architecture["IFN224_member"].sum() == 47
assert architecture["common_background_eligible"].sum() == 165

specs = read(SRC / "CONTRAST_REGISTRY.tsv")

keys = ["gene_symbol", "entrez_gene_id", "probe_id"]

genome_tables = []
frozen_tables = []
summary_rows = []
source_records = []

# ==================================================
# 3. Retention summary function
# ==================================================

def summarize(df, contrast, stratum):

    tested = df.loc[df["evaluable"]].copy()
    baseline = tested.loc[tested["original_significant"]]

    n = len(baseline)

    return {
        "contrast": contrast,
        "stratum": stratum,
        "expected_rows": len(df),
        "evaluable_rows": len(tested),
        "original_FDR05": n,
        "conditional_FDR05": int(
            tested["conditional_significant"].sum()
        ),
        "baseline_direction_retained": int(
            baseline["same_direction"].sum()
        ),
        "baseline_FDR_retained": int(
            baseline["conditional_significant"].sum()
        ),
        "baseline_FDR_and_direction_retained": int(
            baseline["retained"].sum()
        ),
        "retention_percent": (
            100 * baseline["retained"].sum() / n
            if n else np.nan
        ),
        "FDR_loss": int(tested["FDR_loss"].sum()),
        "FDR_gain": int(tested["FDR_gain"].sum()),
        "median_original_logFC": tested[
            "logFC_original"
        ].median(),
        "median_conditional_logFC": tested[
            "logFC_conditional"
        ].median(),
        "median_absolute_effect_attenuation": tested[
            "absolute_effect_attenuation"
        ].median(),
        "median_relative_attenuation_percent": tested[
            "relative_attenuation_percent"
        ].median(),
        "pearson_logFC": tested[
            "logFC_original"
        ].corr(tested["logFC_conditional"])
        if len(tested) > 1 else np.nan,
        "spearman_logFC": tested[
            "logFC_original"
        ].rank().corr(
            tested["logFC_conditional"].rank()
        ) if len(tested) > 1 else np.nan
    }

# ==================================================
# 4. Genome-wide and frozen architecture comparison
# ==================================================

print("\n=== GENOME-WIDE COMPARISONS ===")

for s in specs.itertuples(index=False):

    p0 = SRC / f"{s.contrast}_ORIGINAL_REPLAY.tsv"
    p1 = SRC / f"{s.contrast}_IFN220_CONDITIONAL.tsv"

    original = read(p0)
    conditional = read(p1)

    for p in [p0, p1]:
        source_records.append({
            "path": str(p.relative_to(ROOT)),
            "sha256": sha(p)
        })

    expected_n, expected_original, expected_conditional = (
        expected_counts[s.contrast]
    )

    assert len(original) == expected_n
    assert len(conditional) == expected_n

    assert original["adj.P.Val"].lt(0.05).sum() == expected_original
    assert conditional["adj.P.Val"].lt(0.05).sum() == expected_conditional

    assert not original.duplicated(keys).any()
    assert not conditional.duplicated(keys).any()

    df = original.merge(
        conditional,
        on=keys,
        how="outer",
        suffixes=("_original", "_conditional"),
        validate="one_to_one",
        indicator=True
    )

    assert df["_merge"].eq("both").all()
    assert len(df) == expected_n

    df = df.drop(columns="_merge")

    df.insert(0, "platform", s.platform)
    df.insert(1, "contrast", s.contrast)

    a = df["logFC_original"]
    b = df["logFC_conditional"]
    q0 = df["adj.P.Val_original"]
    q1 = df["adj.P.Val_conditional"]

    df["evaluable"] = (
        np.isfinite(a) & np.isfinite(b) &
        np.isfinite(q0) & np.isfinite(q1)
    )

    df["original_significant"] = q0.lt(0.05)
    df["conditional_significant"] = q1.lt(0.05)

    df["same_direction"] = (
        np.sign(a).eq(np.sign(b)) &
        a.ne(0) & b.ne(0) &
        df["evaluable"]
    )

    df["retained"] = (
        df["original_significant"] &
        df["conditional_significant"] &
        df["same_direction"] &
        df["evaluable"]
    )

    df["FDR_loss"] = (
        df["original_significant"] &
        ~df["conditional_significant"] &
        df["evaluable"]
    )

    df["FDR_gain"] = (
        ~df["original_significant"] &
        df["conditional_significant"] &
        df["evaluable"]
    )

    df["signed_effect_change"] = b-a

    df["absolute_effect_attenuation"] = (
        a.abs()-b.abs()
    )

    df["relative_attenuation_percent"] = (
        100*(a.abs()-b.abs()) /
        a.abs().where(a.abs().ge(0.1))
    )

    genome_tables.append(df)

    summary_rows.append(summarize(
        df, s.contrast, "GENOME_WIDE"
    ))

    assert df["gene_symbol"].is_unique

    frozen = architecture[
        [
            "frozen_gene_symbol",
            "architecture_class",
            "IFN224_member",
            "current_entrez_id",
            "probe_specificity_flag",
            "common_background_eligible"
        ]
    ].merge(
        df,
        left_on="frozen_gene_symbol",
        right_on="gene_symbol",
        how="left",
        validate="one_to_one",
        indicator=True
    )

    assert len(frozen) == 170
    assert frozen["_merge"].eq("both").all()

    frozen = frozen.drop(columns="_merge")

    frozen["contrast"] = s.contrast
    frozen["platform"] = s.platform

    frozen["inference_status"] = np.where(
        frozen["IFN224_member"],
        "PROVISIONAL_SELF_INCLUSION_SENSITIVITY_PENDING",
        "OUTSIDE_REFERENCE_NOT_BIOLOGICALLY_IFN_INDEPENDENT"
    )

    frozen_tables.append(frozen)

    strata = {
        "ALL_170": frozen,
        "Shared core": frozen.loc[
            frozen["architecture_class"].eq("Shared core")
        ],
        "Influenza-amplified": frozen.loc[
            frozen["architecture_class"].eq("Influenza-amplified")
        ],
        "RSV-amplified": frozen.loc[
            frozen["architecture_class"].eq("RSV-amplified")
        ],
        "IFN224_members": frozen.loc[
            frozen["IFN224_member"]
        ],
        "Outside_IFN224": frozen.loc[
            ~frozen["IFN224_member"]
        ]
    }

    for label, subset in strata.items():
        summary_rows.append(summarize(
            subset, s.contrast, label
        ))

    print(
        s.contrast,
        "genome-wide:", len(df),
        "frozen:", len(frozen),
        "PASS"
    )

genome = pd.concat(genome_tables, ignore_index=True)
frozen = pd.concat(frozen_tables, ignore_index=True)
summary = pd.DataFrame(summary_rows)

assert len(genome) == 107746
assert len(frozen) == 680
assert len(summary) == 28

outside = frozen.loc[~frozen["IFN224_member"]]
inside = frozen.loc[frozen["IFN224_member"]]

assert len(outside) == 492
assert len(inside) == 188

save(genome, "GENOME_WIDE_ORIGINAL_VS_IFN220.tsv")
save(frozen, "FROZEN170_CONDITIONAL_COMPARISON.tsv")
save(outside, "FROZEN123_OUTSIDE_IFN224.tsv")
save(inside, "FROZEN47_IFN224_MEMBERS.tsv")
save(summary, "CONDITIONAL_RETENTION_SUMMARY.tsv")

# ==================================================
# 5. Joint architecture retention
# ==================================================

wide = frozen.pivot(
    index="frozen_gene_symbol",
    columns="contrast",
    values=[
        "logFC_original",
        "logFC_conditional",
        "original_significant",
        "conditional_significant",
        "same_direction",
        "retained",
        "evaluable"
    ]
)

wide.columns = [
    f"{metric}__{contrast}"
    for metric, contrast in wide.columns
]

joint = architecture.merge(
    wide.reset_index(),
    on="frozen_gene_symbol",
    validate="one_to_one"
)

infection = ["flu", "rsv6884", "rsv10558"]

joint["all_three_infection_contrasts_evaluable"] = (
    joint[
        [f"evaluable__{c}" for c in infection]
    ].eq(True).all(axis=1)
)

joint["original_three_contrast_retention"] = (
    joint[
        [f"original_significant__{c}" for c in infection]
    ].eq(True).all(axis=1)
)

joint["conditional_three_contrast_retention"] = (
    joint[
        [f"retained__{c}" for c in infection]
    ].eq(True).all(axis=1)
)

joint["direct_contrast_retention"] = (
    joint["retained__flu_vs_rsv"].eq(True)
)

joint["original_architecture_evidence_retained"] = (
    joint["conditional_three_contrast_retention"] &
    (
        joint["architecture_class"].eq("Shared core") |
        joint["direct_contrast_retention"]
    )
)

joint["strict_direct_nonsignificance_retained_core"] = (
    joint["architecture_class"].eq("Shared core") &
    joint["conditional_three_contrast_retention"] &
    joint["evaluable__flu_vs_rsv"].eq(True) &
    joint["conditional_significant__flu_vs_rsv"].eq(False)
)

assert len(joint) == 170

save(joint, "JOINT_ARCHITECTURE_RETENTION.tsv")

strata = {
    "ALL_170": joint,
    "Shared core": joint.loc[
        joint["architecture_class"].eq("Shared core")
    ],
    "Influenza-amplified": joint.loc[
        joint["architecture_class"].eq("Influenza-amplified")
    ],
    "RSV-amplified": joint.loc[
        joint["architecture_class"].eq("RSV-amplified")
    ],
    "IFN224_members": joint.loc[joint["IFN224_member"]],
    "Outside_IFN224": joint.loc[~joint["IFN224_member"]]
}

joint_rows = []

for label, subset in strata.items():

    joint_rows.append({
        "stratum": label,
        "original_genes": len(subset),
        "three_contrast_evaluable": int(
            subset["all_three_infection_contrasts_evaluable"].sum()
        ),
        "original_three_contrast_FDR05": int(
            subset["original_three_contrast_retention"].sum()
        ),
        "conditional_three_contrast_retained": int(
            subset["conditional_three_contrast_retention"].sum()
        ),
        "original_architecture_evidence_retained": int(
            subset["original_architecture_evidence_retained"].sum()
        ),
        "core_direct_nonsignificance_retained": int(
            subset["strict_direct_nonsignificance_retained_core"].sum()
        ),
        "direct_contrast_retained": int(
            subset["direct_contrast_retention"].sum()
        )
    })

joint_summary = pd.DataFrame(joint_rows)

save(joint_summary, "JOINT_ARCHITECTURE_SUMMARY.tsv")

# ==================================================
# 6. Mapping sensitivity
# ==================================================

common = joint["common_background_eligible"]

mapping_rows = []

for label, subset in [
    ("Original_symbol_architecture", joint),
    ("Strict_common_background_subset", joint.loc[common]),
    ("Outside_IFN224_original", joint.loc[
        ~joint["IFN224_member"]
    ]),
    ("Outside_IFN224_strict_common", joint.loc[
        common & ~joint["IFN224_member"]
    ])
]:

    mapping_rows.append({
        "stratum": label,
        "genes": len(subset),
        "three_contrast_retained": int(
            subset["conditional_three_contrast_retention"].sum()
        ),
        "architecture_evidence_retained": int(
            subset["original_architecture_evidence_retained"].sum()
        ),
        "direct_contrast_retained": int(
            subset["direct_contrast_retention"].sum()
        )
    })

mapping_summary = pd.DataFrame(mapping_rows)

save(mapping_summary, "MAPPING_SENSITIVITY_SUMMARY.tsv")

# ==================================================
# 7. Direct pathogen contrast details
# ==================================================

direct = frozen.loc[frozen["contrast"].eq("flu_vs_rsv")]

save(
    direct,
    "FROZEN170_DIRECT_PATHOGEN_CONTRAST.tsv"
)

save(
    direct.loc[direct["retained"]],
    "DIRECT_PATHOGEN_CONTRAST_RETAINED_GENES.tsv"
)

save(
    direct.loc[direct["FDR_gain"]],
    "DIRECT_PATHOGEN_CONTRAST_FDR_GAIN_GENES.tsv"
)

save(
    joint.loc[joint["conditional_three_contrast_retention"]],
    "THREE_CONTRAST_RETAINED_GENES.tsv"
)

# ==================================================
# 8. Final verification
# ==================================================

for row in inputs.itertuples(index=False):
    assert sha(ROOT / row.path) == row.sha256

for row in protected.itertuples(index=False):
    assert sha(ROOT / row.path) == row.sha256

for row in source_records:
    assert sha(ROOT / row["path"]) == row["sha256"]

verify(B1, "FREEZE_SHA256.txt")
verify(B2A, "FREEZE_SHA256.txt")
verify(SRC, "PROTOCOL_SHA256.txt")

save(
    pd.DataFrame(source_records),
    "COMPLETED_DE_SOURCE_SHA256.tsv"
)

save(replay, "ORIGINAL_REPLAY_NUMERIC_AUDIT.tsv")
save(audit, "PRIMARY_CONDITIONAL_MODEL_AUDIT.tsv")

# Preserve original correction record.
correction = json.loads(
    (REC / "CORRECTION_REGISTER.json").read_text()
)

assert correction["correction_id"] == "B2-B-CORR-001"

correction.update({
    "execution_verified": True,
    "original_replay_discrepancies": 0,
    "original_contrasts_replayed": 4,
    "conditional_contrasts_completed": 4,
    "resolved_utc": datetime.now(timezone.utc).isoformat(),
    "status": "RESOLVED"
})

save_json(
    correction,
    "FINALIZED_CORRECTION_REGISTER.json"
)

save_json({
    "incident_id": "B2-B-EXEC-002",
    "root_cause": (
        "Original shell execution stopped before "
        "comparison producer creation"
    ),
    "completed_statistical_models_reused": 4,
    "statistical_models_refitted": 0,
    "scientific_results_modified": False,
    "original_producer_preserved": True,
    "status": "RESOLVED"
}, "EXECUTION_RECOVERY_REGISTER.json")

save_json({
    "conditional_association_not_causality": True,
    "biological_IFN_independence_claim_authorized": False,
    "IFN_reference_member_inference_provisional": True,
    "self_inclusion_sensitivity_pending": True,
    "additional_IFN_sensitivity_models_pending": True,
    "sample_influence_analysis_pending": True,
    "cross_platform_pooling_performed": False,
    "architecture_reclassification_performed": False,
    "nonsignificance_does_not_establish_equivalence": True,
    "retention_summaries_are_descriptive": True
}, "INTERPRETATION_RESTRICTIONS.json")

# ==================================================
# 9. Report scientific results
# ==================================================

cols = [
    "contrast",
    "stratum",
    "evaluable_rows",
    "original_FDR05",
    "conditional_FDR05",
    "baseline_FDR_and_direction_retained",
    "retention_percent",
    "FDR_loss",
    "FDR_gain"
]

print("\n=== GENOME-WIDE RESULTS ===")

print(summary.loc[
    summary["stratum"].eq("GENOME_WIDE"), cols
].to_string(index=False))

print("\n=== FROZEN ARCHITECTURE RESULTS ===")

print(summary.loc[
    ~summary["stratum"].eq("GENOME_WIDE"), cols
].to_string(index=False))

print("\n=== JOINT ARCHITECTURE RETENTION ===")

print(joint_summary.to_string(index=False))

print("\n=== MAPPING SENSITIVITY ===")

print(mapping_summary.to_string(index=False))

print("\n=== RETAINED DIRECT PATHOGEN GENES ===")

print(direct.loc[
    direct["retained"],
    [
        "frozen_gene_symbol",
        "architecture_class",
        "IFN224_member",
        "logFC_original",
        "logFC_conditional",
        "adj.P.Val_original",
        "adj.P.Val_conditional"
    ]
].to_string(index=False))

print("\n=== THREE-CONTRAST RETAINED GENES ===")

print(joint.loc[
    joint["conditional_three_contrast_retention"],
    [
        "frozen_gene_symbol",
        "architecture_class",
        "IFN224_member"
    ]
].to_string(index=False))

final = {
    "task": "B2-B-II-R03",
    "utc": datetime.now(timezone.utc).isoformat(),
    "primary_protocol_frozen": True,
    "original_contrasts_replayed": 4,
    "original_numeric_comparisons": 24,
    "original_replay_discrepancies": 0,
    "conditional_contrasts_completed": 4,
    "statistical_models_refitted_in_recovery": 0,
    "genome_wide_comparison_records": len(genome),
    "frozen_architecture_genes": 170,
    "architecture_comparison_records": len(frozen),
    "IFN224_member_genes": 47,
    "outside_IFN224_genes": 123,
    "outside_IFN224_comparison_records": len(outside),
    "reference_member_comparison_records": len(inside),
    "strict_common_background_genes": int(common.sum()),
    "joint_architecture_records": len(joint),
    "retention_summary_records": len(summary),
    "protected_sources_verified": 4,
    "protected_sources_modified": 0,
    "frozen_membership_modified": False,
    "correction_resolved": True,
    "canonical_R_producer": str(producer.relative_to(ROOT)),
    "canonical_R_producer_sha256": sha(producer),
    "primary_conditional_DE_complete": True,
    "sensitivity_analysis_complete": False,
    "github_sync_verified": False,
    "final_freeze_complete": False,
    "status": "PRIMARY_CONDITIONAL_ANALYSIS_COMPLETE"
}

save_json(final, "FINAL_SUMMARY.json")

with (OUT / "OUTPUT_SHA256.txt").open("w") as f:
    for p in sorted(OUT.iterdir()):
        if p.is_file() and p.name not in {
            "OUTPUT_SHA256.txt",
            "EXECUTION.log"
        }:
            f.write(f"{sha(p)}  {p.name}\n")

verify(OUT, "OUTPUT_SHA256.txt")

print("\n=== FINAL SUMMARY ===")
print(json.dumps(final, indent=2))

print("\nB2_B_CORR_001=RESOLVED")
print("B2_B_02_07=PASS")
print("B2_B_II_R03=PASS")
