from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json

import numpy as np
import pandas as pd

ROOT = Path.cwd()
PREV = ROOT / "runtime_test_logs/P3-04-F04-A"
OUT = ROOT / "runtime_test_logs/P3-04-F04-B"

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()

def boolean(s):
    x = s.astype(str).str.lower()
    assert x.isin(["true", "false"]).all()
    return x.eq("true")

registry = pd.read_csv(
    PREV / "FIGURE4_SOURCE_AUTHORITY_REGISTRY.tsv",
    sep="\t"
)

assert len(registry) == 22
assert registry.role.is_unique

sources = {}

for r in registry.itertuples(index=False):
    p = ROOT / r.path
    assert p.is_file()
    assert sha(p) == r.sha256, r.role
    sources[r.role] = p

print("Scientific authorities: 22/22 PASS")

def load(role):
    return pd.read_csv(
        sources[role],
        sep="\t",
        low_memory=False
    )

def save(d, name):
    p = OUT / name
    d.to_csv(p, sep="\t", index=False)
    print("SAVED:", name, d.shape)

# --------------------------------------------------
# PANEL A — SAMPLE-LEVEL IFN220 RESPONSE
# --------------------------------------------------

print("\n=== PANEL A: IFN220 SAMPLE DISTRIBUTIONS ===")

a = load("IFN220_sample_scores")

assert len(a) == 241

assert not a.duplicated([
    "platform", "expression_sample_id"
]).any()

assert np.isfinite(a.IFN220_score).all()

group_order = {
    ("GPL6884", "Healthy control"): 1,
    ("GPL6884", "Influenza A acute"): 2,
    ("GPL6884", "RSV acute"): 3,
    ("GPL6884", "RSV recovery"): 4,
    ("GPL6884", "HRV acute"): 5,
    ("GPL10558", "Healthy control"): 6,
    ("GPL10558", "RSV acute"): 7
}

expected_n = {
    ("GPL6884", "Healthy control"): 31,
    ("GPL6884", "Influenza A acute"): 16,
    ("GPL6884", "RSV acute"): 107,
    ("GPL6884", "RSV recovery"): 21,
    ("GPL6884", "HRV acute"): 30,
    ("GPL10558", "Healthy control"): 8,
    ("GPL10558", "RSV acute"): 28
}

observed = a.groupby([
    "platform", "clinical_group"
]).size().to_dict()

assert observed == expected_n

a["display_order"] = [
    group_order[(p, g)]
    for p, g in zip(a.platform, a.clinical_group)
]

a = a.sort_values([
    "display_order",
    "expression_sample_id"
])

save(a, "FIGURE4A_IFN220_SAMPLE_DATA.tsv")

a_summary = (
    a.groupby([
        "display_order",
        "platform",
        "clinical_group"
    ])["IFN220_score"]
    .agg(["count", "mean", "median", "std", "min", "max"])
    .reset_index()
)

save(a_summary, "FIGURE4A_GROUP_SUMMARY.tsv")

print(a_summary.to_string(index=False))

# --------------------------------------------------
# PANEL B — CONDITIONAL ARCHITECTURE RETENTION
# --------------------------------------------------

print("\n=== PANEL B: CONDITIONAL RETENTION ===")

b = load("primary_conditional_comparison")

assert len(b) == 680

assert not b.duplicated([
    "frozen_gene_symbol", "contrast"
]).any()

for col in [
    "evaluable",
    "original_significant",
    "conditional_significant",
    "same_direction",
    "retained",
    "FDR_loss",
    "FDR_gain",
    "IFN224_member",
    "common_background_eligible"
]:
    b[col] = boolean(b[col])

assert b.evaluable.all()

assert (
    b.retained ==
    (
        b.original_significant
        & b.conditional_significant
        & b.same_direction
    )
).all()

contrasts = [
    "flu",
    "rsv6884",
    "rsv10558",
    "flu_vs_rsv"
]

classes = [
    "Shared core",
    "Influenza-amplified",
    "RSV-amplified"
]

assert set(b.contrast) == set(contrasts)
assert set(b.architecture_class) == set(classes)

strata = [
    "ALL_170",
    *classes,
    "WITHIN_IFN224",
    "OUTSIDE_IFN224"
]

records = []

for contrast in contrasts:

    x = b[b.contrast.eq(contrast)]

    assert len(x) == 170

    for stratum in strata:

        if stratum == "ALL_170":
            z = x

        elif stratum == "WITHIN_IFN224":
            z = x[x.IFN224_member]

        elif stratum == "OUTSIDE_IFN224":
            z = x[~x.IFN224_member]

        else:
            z = x[x.architecture_class.eq(stratum)]

        denominator = int(z.original_significant.sum())
        retained = int(z.retained.sum())

        records.append({
            "contrast": contrast,
            "stratum": stratum,
            "genes": len(z),
            "original_FDR05": denominator,
            "conditional_FDR05":
                int(z.conditional_significant.sum()),
            "retained": retained,
            "retention_percent": (
                100 * retained / denominator
                if denominator > 0 else np.nan
            ),
            "FDR_loss": int(z.FDR_loss.sum()),
            "FDR_gain": int(z.FDR_gain.sum()),
            "conditional_significant_reversed": int(
                (
                    z.original_significant
                    & z.conditional_significant
                    & ~z.same_direction
                ).sum()
            )
        })

panel_b = pd.DataFrame(records)

assert len(panel_b) == 24

expected_retention = {
    "flu": (170, 19),
    "rsv6884": (170, 71),
    "rsv10558": (170, 3),
    "flu_vs_rsv": (40, 23)
}

for contrast, (denom, retained) in expected_retention.items():

    r = panel_b[
        panel_b.contrast.eq(contrast)
        & panel_b.stratum.eq("ALL_170")
    ].iloc[0]

    assert r.original_FDR05 == denom
    assert r.retained == retained

# Reconcile with the original frozen summary.

authority = load("primary_retention_summary")

for r in panel_b[
    panel_b.stratum.isin(["ALL_170", *classes])
].itertuples(index=False):

    x = authority[
        authority.contrast.eq(r.contrast)
        & authority.stratum.eq(r.stratum)
    ]

    assert len(x) == 1

    q = x.iloc[0]

    assert r.original_FDR05 == q.original_FDR05
    assert r.conditional_FDR05 == q.conditional_FDR05

    assert r.retained == (
        q.baseline_FDR_and_direction_retained
    )

save(panel_b, "FIGURE4B_RETENTION_DATA.tsv")

save(
    b,
    "FIGURE4B_GENE_LEVEL_EVIDENCE.tsv"
)

print(panel_b.to_string(index=False))

# Preserve the cross-contrast negative finding.

joint = load("joint_architecture_summary")

all_joint = joint[
    joint.stratum.eq("ALL_170")
].iloc[0]

assert all_joint.conditional_three_contrast_retained == 2

outside = b[
    ~b.IFN224_member
    & b.contrast.isin([
        "flu", "rsv6884", "rsv10558"
    ])
]

outside_joint = outside.pivot(
    index="frozen_gene_symbol",
    columns="contrast",
    values="retained"
)

assert len(outside_joint) == 123
assert outside_joint.notna().all().all()
assert outside_joint.all(axis=1).sum() == 0

print("Three-contrast retained genes: 2")
print("Outside IFN224 retained across all three: 0")

# --------------------------------------------------
# PANEL C — ROBUST DIRECT-CONTRAST CANDIDATES
# --------------------------------------------------

print("\n=== PANEL C: ROBUST CANDIDATES ===")

c = load("final_integrated_candidates")

assert len(c) == 12
assert c.frozen_gene_symbol.is_unique
assert c.contrast.eq("flu_vs_rsv").all()

for col in [
    "primary_retained",
    "all_refits_direction_preserved",
    "all_refits_significance_preserved",
    "IFN224_member",
    "common_background_eligible",
    "adjusted_retained",
    "MCP_marker_overlap",
    "all_evaluated_sensitivities_pass",
    "strict_priority_candidate"
]:
    c[col] = boolean(c[col])

assert c.all_evaluated_sensitivities_pass.all()
assert c.strict_priority_candidate.sum() == 10

assert c.refits.eq(205).all()
assert c.direction_preserved_refits.eq(205).all()
assert c.significance_preserved_refits.eq(205).all()

assert c.primary_FDR.lt(0.05).all()
assert c.FDR_adjusted.lt(0.05).all()
assert c.maximum_FDR.lt(0.05).all()

assert c.minimum_logFC.le(c.primary_logFC).all()
assert c.maximum_logFC.ge(c.primary_logFC).all()

assert (
    np.sign(c.primary_logFC)
    == np.sign(c.logFC_adjusted)
).all()

assert not c.MCP_marker_overlap.any()

# Recover actual alternative-model and self-exclusion
# evidence rather than assuming all sensitivity results.

s = load("self_exclusion_robustness")

s = s[s.contrast.eq("flu_vs_rsv")]

assert len(s) == 170

sensitivity_fields = [
    "primary_IFN220_retained",
    "retained__IFN_PLATFORM_SPECIFIC",
    "retained__IFN_alpha96",
    "retained__IFN_gamma196",
    "reference_feature_excluded",
    "exclusion_retained",
    "retained_all_four_plus_self_exclusion"
]

for col in sensitivity_fields:
    s[col] = boolean(s[col])

c = c.merge(
    s[[
        "frozen_gene_symbol",
        "contrast",
        *sensitivity_fields
    ]],
    on=["frozen_gene_symbol", "contrast"],
    validate="one_to_one"
)

assert len(c) == 12

assert c.retained_all_four_plus_self_exclusion.all()

strict_outside = c[
    c.strict_priority_candidate
    & ~c.IFN224_member
]

assert strict_outside.frozen_gene_symbol.tolist() == [
    "TIMD4"
]

assert set(
    c.loc[
        ~c.strict_priority_candidate,
        "frozen_gene_symbol"
    ]
) == {"CCR2", "LOC650518"}

c["mapping_status"] = np.where(
    c.strict_priority_candidate,
    "Strict mapping-qualified",
    "Mapping-limited"
)

c["self_exclusion_status"] = np.where(
    c.reference_feature_excluded,
    "Outcome feature excluded",
    "Outcome not in primary score"
)

c = c.sort_values(
    "logFC_adjusted",
    ascending=False
)

save(c, "FIGURE4C_ROBUST_CANDIDATES.tsv")

print(c[[
    "frozen_gene_symbol",
    "primary_logFC",
    "minimum_logFC",
    "maximum_logFC",
    "logFC_adjusted",
    "FDR_adjusted",
    "mapping_status",
    "IFN224_member"
]].to_string(index=False))

# --------------------------------------------------
# PANEL D — FOCUSED CONDITIONAL SENSITIVITY
# --------------------------------------------------

print("\n=== PANEL D: FOCUSED GENE EVIDENCE ===")

d = load("focused_gene_evidence")

assert len(d) == 18

assert set(d.frozen_gene_symbol) == {
    "IFI27", "IFI44", "TIMD4"
}

assert not d.duplicated([
    "frozen_gene_symbol",
    "contrast",
    "model"
]).any()

for col in [
    "IFN224_member",
    "common_background_eligible",
    "MCP_marker_overlap",
    "primary_retained",
    "adjusted_retained"
]:
    d[col] = boolean(d[col])

for col in [
    "logFC_original",
    "FDR_original",
    "logFC_primary",
    "FDR_primary",
    "logFC_adjusted",
    "FDR_adjusted"
]:
    assert np.isfinite(d[col]).all(), col

d["original_significant"] = d.FDR_original.lt(0.05)
d["primary_significant"] = d.FDR_primary.lt(0.05)
d["adjusted_significant"] = d.FDR_adjusted.lt(0.05)

d["adjusted_direction_matches_original"] = (
    np.sign(d.logFC_adjusted)
    == np.sign(d.logFC_original)
)

# Main panel uses the same PC3 composition adjustment
# for each of the four clinical contrasts.

main_d = d[d.model.eq("IFN220_PC3")].copy()

assert len(main_d) == 12
assert set(main_d.contrast) == set(contrasts)

assert main_d.groupby(
    "frozen_gene_symbol"
).size().eq(4).all()

# Verify the lack of conditional replication after
# composition adjustment on GPL10558.

rsv_small = main_d[
    main_d.contrast.eq("rsv10558")
]

assert len(rsv_small) == 3
assert not rsv_small.adjusted_significant.any()

timd4 = main_d[
    main_d.frozen_gene_symbol.eq("TIMD4")
    & main_d.contrast.eq("flu_vs_rsv")
].iloc[0]

assert timd4.adjusted_retained
assert timd4.logFC_adjusted < 0

assert np.isclose(
    timd4.logFC_adjusted,
    c.loc[
        c.frozen_gene_symbol.eq("TIMD4"),
        "logFC_adjusted"
    ].iloc[0]
)

# Convert the verified wide evidence to long plotting
# format without changing effect sizes or FDR values.

long = []

for r in main_d.itertuples(index=False):

    for model, effect, fdr in [
        ("Original", r.logFC_original, r.FDR_original),
        ("IFN220", r.logFC_primary, r.FDR_primary),
        ("IFN220 + PC3", r.logFC_adjusted, r.FDR_adjusted)
    ]:

        long.append({
            "gene": r.frozen_gene_symbol,
            "contrast": r.contrast,
            "platform": r.platform,
            "model": model,
            "logFC": effect,
            "FDR": fdr,
            "FDR05": fdr < 0.05,
            "IFN224_member": r.IFN224_member
        })

panel_d = pd.DataFrame(long)

assert len(panel_d) == 36

save(panel_d, "FIGURE4D_FOCUSED_PLOTTING_DATA.tsv")
save(d, "FIGURE4D_COMPLETE_FOCUSED_EVIDENCE.tsv")

print(panel_d.to_string(index=False))

# --------------------------------------------------
# FINAL SCIENTIFIC CLAIM AND LIMITATION REGISTER
# --------------------------------------------------

print("\n=== FINAL SCIENTIFIC ACCEPTANCE ===")

protocol = {
    "figure": 4,
    "panel_A": {
        "samples": 241,
        "groups": 7,
        "platforms": 2,
        "score": "IFN220",
        "pool_platforms": False,
        "new_inferential_tests": False
    },
    "panel_B": {
        "contrasts": 4,
        "strata": 6,
        "retention_definition":
            "Original FDR < 0.05, conditional FDR < 0.05 "
            "and preserved effect direction",
        "zero_denominator_display": "Not applicable",
        "three_contrast_retained": 2,
        "outside_IFN224_three_contrast_retained": 0
    },
    "panel_C": {
        "candidates": 12,
        "strict_candidates": 10,
        "mapping_limited": ["CCR2", "LOC650518"],
        "sample_exclusion_refits_per_gene": 205,
        "range_definition":
            "Minimum and maximum sample-exclusion logFC; "
            "not confidence intervals",
        "strict_outside_IFN224": ["TIMD4"]
    },
    "panel_D": {
        "genes": ["IFI27", "IFI44", "TIMD4"],
        "contrasts": 4,
        "models": 3,
        "effect_FDR_cells": 36,
        "composition_model": "IFN220_PC3",
        "GPL10558_composition_adjusted_significant": 0
    },
    "interpretation_boundaries": [
        "IFN conditioning is statistical, not causal.",
        "Outside IFN224 does not establish biological "
        "IFN independence.",
        "Composition estimates are expression-derived proxies.",
        "Sample-exclusion refits are not donor-exclusion refits.",
        "Sensitivity tests were evaluated separately.",
        "TIMD4 is not independently validated as an "
        "IFN-conditional pathogen-associated candidate.",
        "No new statistical models were fitted."
    ]
}

(OUT / "FIGURE4_PANEL_SELECTION_PROTOCOL.json").write_text(
    json.dumps(protocol, indent=2) + "\n"
)

save(
    registry,
    "FIGURE4_SOURCE_AUTHORITY_REGISTRY.tsv"
)

# Reverify all sources after plotting-data preparation.

for r in registry.itertuples(index=False):
    assert sha(ROOT / r.path) == r.sha256

summary = {
    "status": "FIGURE4_PANEL_PREPARATION_PASS",
    "scientific_authorities_verified": 22,
    "panel_A_samples": len(a),
    "panel_A_groups": len(a_summary),
    "panel_B_summary_records": len(panel_b),
    "panel_B_gene_contrast_records": len(b),
    "panel_C_candidates": len(c),
    "panel_C_strict_candidates": int(
        c.strict_priority_candidate.sum()
    ),
    "panel_C_strict_outside_IFN224": ["TIMD4"],
    "panel_D_focused_genes": 3,
    "panel_D_effect_FDR_cells": len(panel_d),
    "panel_D_complete_evidence_records": len(d),
    "three_contrast_retained": 2,
    "outside_IFN224_three_contrast_retained": 0,
    "scientific_sources_modified": 0,
    "new_statistical_analyses": 0,
    "figure_generation_authorized": True,
    "created_utc": datetime.now(
        timezone.utc
    ).isoformat()
}

(OUT / "FINAL_SUMMARY.json").write_text(
    json.dumps(summary, indent=2) + "\n"
)

print(json.dumps(summary, indent=2))

