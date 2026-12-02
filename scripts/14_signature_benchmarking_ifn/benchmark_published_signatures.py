from pathlib import Path
from datetime import datetime, timezone
from collections import Counter
import hashlib
import json
import pandas as pd

ROOT = Path.cwd()

OUT = ROOT / "runtime_test_logs/B2-A-04B"
PREV = ROOT / "runtime_test_logs/B2-A-04A"
ELIG = ROOT / "runtime_test_logs/B2-A-03"

FREEZE = (
    ROOT / "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

print("=== B2-A-04B: PUBLISHED SIGNATURE BENCHMARKING ===")
print("UTC:", datetime.now(timezone.utc).isoformat())

def read(path):
    assert path.is_file(), f"Missing input: {path}"
    return pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False
    )

def save(df, name):
    df.to_csv(
        OUT / name,
        sep="\t",
        index=False
    )

def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()

def boolean(series):
    s = series.str.strip().str.lower()
    assert set(s.unique()) <= {"true", "false"}
    return s.eq("true")

def percent(n, d):
    return 100.0 * n / d if d else None

# ==================================================
# 1. Verify preceding checkpoint
# ==================================================

print("\n=== 1. PRECEDING CHECKPOINT ===")

previous = json.loads(
    (PREV / "FINAL_SUMMARY.json").read_text()
)

assert previous["status"] == (
    "BACKGROUND_EVIDENCE_READY_FOR_RELEASE_REVIEW"
)

assert previous["protected_sources_verified"] == 4
assert previous["planned_descriptive_comparisons"] == 52
assert previous["fisher_tests_authorized"] is False

protected = read(
    FREEZE / "PROTECTED_SOURCE_SHA256.tsv"
)

assert len(protected) == 4

for row in protected.itertuples(index=False):
    assert sha256(ROOT / row.path) == row.sha256
    print("PASS", row.path)

# ==================================================
# 2. Load authoritative benchmarking inputs
# ==================================================

print("\n=== 2. AUTHORITATIVE INPUTS ===")

inputs = {
    "identity":
        PREV / "FROZEN170_BACKGROUND_ELIGIBILITY.tsv",

    "registry":
        ELIG / "ELIGIBLE_SIGNATURE_REGISTRY.tsv",

    "membership":
        ELIG / "HARMONIZED_ELIGIBLE_SIGNATURE_MEMBERSHIP.tsv",

    "background":
        ELIG / "COMMON_BACKGROUND_CANDIDATE.tsv",

    "comparison_eligibility":
        PREV / "COMPARISON_ELIGIBILITY_REGISTRY.tsv"
}

input_hashes = {
    key: sha256(path)
    for key, path in inputs.items()
}

identity = read(inputs["identity"])
registry = read(inputs["registry"])
membership = read(inputs["membership"])
background = read(inputs["background"])
eligibility = read(inputs["comparison_eligibility"])

for name, df in [
    ("identity", identity),
    ("registry", registry),
    ("membership", membership),
    ("background", background),
    ("eligibility", eligibility)
]:
    print(name, df.shape)
    print("Columns:", list(df.columns))

assert len(identity) == 170
assert identity["frozen_gene_symbol"].is_unique
assert len(registry) == 13
assert registry["signature_id"].is_unique
assert len(eligibility) == 52

assert set(membership["signature_id"]) == set(
    registry["signature_id"]
)

assert not boolean(
    eligibility["fisher_test_authorized"]
).any()

common = set(background["entrez_id"])

assert len(common) == 17578

identity["common_flag"] = boolean(
    identity["eligible_common"]
)

identity["probe_flag"] = boolean(
    identity["probe_specificity_flag"]
)

membership["strict_flag"] = boolean(
    membership["strict_mapping"]
)

assert identity["common_flag"].sum() == 165
assert identity["probe_flag"].sum() == 2

expected_counts = {
    "Shared core": 130,
    "Influenza-amplified": 37,
    "RSV-amplified": 3
}

assert (
    identity["architecture_class"]
    .value_counts()
    .to_dict()
    == expected_counts
)

assert (
    identity["current_entrez_id"].isin(common)
    == identity["common_flag"]
).all()

print("Input eligibility: PASS")

# ==================================================
# 3. Construct descriptive reference sets
# ==================================================

print("\n=== 3. REFERENCE MEMBERSHIP ===")

def valid_ids(series):
    return {
        x.strip()
        for x in series
        if x.strip().isdigit()
        and int(x.strip()) > 0
    }

references = {}
reference_records = []

for ref in registry.itertuples(index=False):

    subset = membership.loc[
        membership["signature_id"].eq(ref.signature_id)
    ]

    mapped = valid_ids(subset["entrez_id"])

    strict = valid_ids(
        subset.loc[
            subset["strict_flag"],
            "entrez_id"
        ]
    )

    assert strict <= mapped
    assert len(strict) > 0

    references[ref.signature_id] = {
        "family": ref.reference_family,
        "mapped": mapped,
        "strict": strict
    }

    reference_records.append({
        "signature_id": ref.signature_id,
        "reference_family": ref.reference_family,
        "mapped_unique_ids": len(mapped),
        "strict_unique_ids": len(strict),
        "strict_common_ids": len(strict & common),
        "mapped_non_strict_ids": len(mapped - strict)
    })

reference_summary = pd.DataFrame(reference_records)

save(
    reference_summary,
    "REFERENCE_MEMBERSHIP_SUMMARY.tsv"
)

print(reference_summary.to_string(index=False))

assert len(
    references["IFN_ORIGINAL_224"]["strict"]
) == 224

assert len(
    references["RSV_META2020_17"]["strict"]
) == 17

# ==================================================
# 4. Execute 52 comparisons in four modes
# ==================================================

print("\n=== 4. DESCRIPTIVE BENCHMARKING ===")

architectures = [
    "ALL_170",
    "Shared core",
    "Influenza-amplified",
    "RSV-amplified"
]

modes = [
    "MAPPED",
    "STRICT",
    "STRICT_COMMON",
    "STRICT_PROBE_SENSITIVITY"
]

records = []
overlap_records = []

for signature_id, ref in references.items():

    for architecture in architectures:

        original = (
            identity.copy()
            if architecture == "ALL_170"
            else identity.loc[
                identity["architecture_class"].eq(
                    architecture
                )
            ].copy()
        )

        for mode in modes:

            selected = original.copy()

            reference_ids = (
                ref["mapped"].copy()
                if mode == "MAPPED"
                else ref["strict"].copy()
            )

            if mode == "STRICT_COMMON":

                selected = selected.loc[
                    selected["common_flag"]
                ].copy()

                reference_ids &= common

            elif mode == "STRICT_PROBE_SENSITIVITY":

                selected = selected.loc[
                    ~selected["probe_flag"]
                ].copy()

            selected_ids = valid_ids(
                selected["current_entrez_id"]
            )

            matched_ids = selected_ids & reference_ids

            matched_rows = selected.loc[
                selected["current_entrez_id"].isin(
                    matched_ids
                )
            ]

            union_ids = selected_ids | reference_ids

            records.append({
                "signature_id": signature_id,
                "reference_family": ref["family"],
                "architecture": architecture,
                "comparison_mode": mode,

                "original_architecture_rows":
                    len(original),

                "evaluated_architecture_rows":
                    len(selected),

                "evaluated_architecture_unique_ids":
                    len(selected_ids),

                "evaluated_reference_unique_ids":
                    len(reference_ids),

                "overlap_unique_ids":
                    len(matched_ids),

                "overlap_architecture_rows":
                    len(matched_rows),

                "original_architecture_coverage_pct":
                    percent(len(matched_rows), len(original)),

                "evaluated_architecture_coverage_pct":
                    percent(len(matched_rows), len(selected)),

                "architecture_identifier_coverage_pct":
                    percent(len(matched_ids), len(selected_ids)),

                "reference_coverage_pct":
                    percent(len(matched_ids), len(reference_ids)),

                "jaccard_similarity":
                    len(matched_ids) / len(union_ids)
                    if union_ids else None,

                "overlap_entrez_ids":
                    ";".join(sorted(matched_ids, key=int)),

                "overlap_frozen_gene_symbols":
                    ";".join(sorted(
                        matched_rows["frozen_gene_symbol"]
                    )),

                "fisher_p_value": "NOT_TESTED",
                "odds_ratio": "NOT_TESTED",
                "BH_FDR": "NOT_TESTED",

                "independent_validation_claim": False
            })

            for gene in matched_rows.itertuples(index=False):

                overlap_records.append({
                    "signature_id": signature_id,
                    "reference_family": ref["family"],
                    "comparison_architecture": architecture,
                    "comparison_mode": mode,
                    "frozen_gene_symbol":
                        gene.frozen_gene_symbol,
                    "current_gene_symbol":
                        gene.current_gene_symbol,
                    "entrez_id":
                        gene.current_entrez_id,
                    "original_architecture":
                        gene.architecture_class,
                    "common_background_eligible":
                        gene.common_flag,
                    "probe_specificity_flag":
                        gene.probe_flag
                })

results = pd.DataFrame(records)
details = pd.DataFrame(overlap_records)

assert len(results) == 208

assert not results.duplicated([
    "signature_id",
    "architecture",
    "comparison_mode"
]).any()

assert (
    results["overlap_unique_ids"]
    <= results["evaluated_reference_unique_ids"]
).all()

assert (
    results["overlap_unique_ids"]
    <= results["evaluated_architecture_unique_ids"]
).all()

assert (
    results["jaccard_similarity"]
    .dropna()
    .between(0, 1)
    .all()
)

save(
    results,
    "ALL_208_DESCRIPTIVE_COMPARISONS.tsv"
)

save(
    details,
    "GENE_LEVEL_OVERLAP_EVIDENCE.tsv"
)

primary = results.loc[
    results["comparison_mode"].eq("STRICT")
].copy()

assert len(primary) == 52

save(
    primary,
    "PRIMARY_52_STRICT_COMPARISONS.tsv"
)

print("\nPRIMARY STRICT COMPARISONS:")

print(
    primary[[
        "signature_id",
        "architecture",
        "original_architecture_rows",
        "evaluated_reference_unique_ids",
        "overlap_unique_ids",
        "overlap_architecture_rows",
        "original_architecture_coverage_pct",
        "reference_coverage_pct",
        "jaccard_similarity"
    ]].round(4).to_string(index=False)
)

# ==================================================
# 5. Validate comparison-mode relationships
# ==================================================

print("\n=== 5. SENSITIVITY CONSISTENCY ===")

wide = results.pivot(
    index=["signature_id", "architecture"],
    columns="comparison_mode",
    values="overlap_unique_ids"
).reset_index()

assert len(wide) == 52

assert (wide["STRICT"] <= wide["MAPPED"]).all()

assert (
    wide["STRICT_COMMON"] <= wide["STRICT"]
).all()

assert (
    wide["STRICT_PROBE_SENSITIVITY"] <= wide["STRICT"]
).all()

wide["mapped_to_strict_loss"] = (
    wide["MAPPED"] - wide["STRICT"]
)

wide["strict_to_common_loss"] = (
    wide["STRICT"] - wide["STRICT_COMMON"]
)

wide["strict_to_probe_sensitivity_loss"] = (
    wide["STRICT"] - wide["STRICT_PROBE_SENSITIVITY"]
)

save(
    wide,
    "BENCHMARKING_SENSITIVITY_COMPARISON.tsv"
)

print(wide.to_string(index=False))

# ==================================================
# 6. Build Frozen170 prior-reporting registry
# ==================================================

print("\n=== 6. GENE-LEVEL PRIOR REPORTING ===")

gene_records = []

for gene in identity.itertuples(index=False):

    entrez = gene.current_entrez_id

    mejias_mapped = sorted([
        sid for sid, ref in references.items()
        if ref["family"] == "MEJIAS_2013"
        and entrez in ref["mapped"]
    ])

    mejias_strict = sorted([
        sid for sid, ref in references.items()
        if ref["family"] == "MEJIAS_2013"
        and entrez in ref["strict"]
    ])

    rsv17 = (
        entrez in
        references["RSV_META2020_17"]["strict"]
    )

    ifn224 = (
        entrez in
        references["IFN_ORIGINAL_224"]["strict"]
    )

    any_published_strict = bool(
        mejias_strict or rsv17
    )

    any_published_mapped = bool(
        mejias_mapped or rsv17
    )

    if any_published_strict:
        status = "STRICT_PRIOR_SIGNATURE_MATCH"
    elif any_published_mapped:
        status = "MAPPED_NON_STRICT_MATCH_ONLY"
    else:
        status = "NO_MATCH_IN_RECOVERED_SIGNATURES"

    gene_records.append({
        "frozen_gene_symbol": gene.frozen_gene_symbol,
        "architecture_class": gene.architecture_class,
        "current_entrez_id": entrez,
        "current_gene_symbol": gene.current_gene_symbol,
        "common_background_eligible": gene.common_flag,
        "probe_specificity_flag": gene.probe_flag,

        "mejias_mapped_signature_count":
            len(mejias_mapped),

        "mejias_strict_signature_count":
            len(mejias_strict),

        "mejias_mapped_signatures":
            ";".join(mejias_mapped),

        "mejias_strict_signatures":
            ";".join(mejias_strict),

        "RSV_META2020_17_match": rsv17,

        "IFN_ORIGINAL_224_match": ifn224,

        "any_published_strict_match":
            any_published_strict,

        "any_published_mapped_match":
            any_published_mapped,

        "prior_reporting_status": status,

        "novel_gene_claim_authorized": False
    })

gene_registry = pd.DataFrame(gene_records)

assert len(gene_registry) == 170

assert gene_registry[
    "frozen_gene_symbol"
].is_unique

save(
    gene_registry,
    "FROZEN170_PRIOR_REPORTING_REGISTRY.tsv"
)

print(
    gene_registry["prior_reporting_status"]
    .value_counts()
    .to_string()
)

# ==================================================
# 7. Summarize architecture-specific prior reporting
# ==================================================

print("\n=== 7. ARCHITECTURE SUMMARY ===")

architecture_records = []

for architecture in architectures:

    z = (
        gene_registry
        if architecture == "ALL_170"
        else gene_registry.loc[
            gene_registry["architecture_class"].eq(
                architecture
            )
        ]
    )

    mejias_n = int(
        z["mejias_strict_signature_count"].gt(0).sum()
    )

    rsv17_n = int(
        z["RSV_META2020_17_match"].sum()
    )

    ifn_n = int(
        z["IFN_ORIGINAL_224_match"].sum()
    )

    published_n = int(
        z["any_published_strict_match"].sum()
    )

    architecture_records.append({
        "architecture": architecture,
        "original_genes": len(z),
        "Mejias_strict_overlap": mejias_n,
        "RSV17_strict_overlap": rsv17_n,
        "any_published_strict_overlap": published_n,
        "any_published_strict_overlap_pct":
            percent(published_n, len(z)),
        "no_strict_published_match":
            len(z) - published_n,
        "IFN224_overlap": ifn_n,
        "IFN224_overlap_pct":
            percent(ifn_n, len(z)),
        "outside_IFN224_reference":
            len(z) - ifn_n,
        "novel_gene_claim_authorized": False
    })

architecture_summary = pd.DataFrame(
    architecture_records
)

save(
    architecture_summary,
    "ARCHITECTURE_PRIOR_REPORTING_SUMMARY.tsv"
)

print(
    architecture_summary.round(4)
    .to_string(index=False)
)

# ==================================================
# 8. Compare historical Mejias overlap
# ==================================================

print("\n=== 8. HISTORICAL CONCORDANCE CHECK ===")

historical_path = (
    ROOT / "logs/session43/43.02B-02-03/"
    "FROZEN170_FINAL_MEJIAS_COMPARISON.tsv"
)

historical = read(historical_path)

assert len(historical) == 170
assert historical["frozen_gene_symbol"].is_unique

historical["historical_strict_match"] = boolean(
    historical["strict_publication_match"]
)

comparison = gene_registry[[
    "frozen_gene_symbol",
    "architecture_class",
    "mejias_strict_signature_count"
]].merge(
    historical[[
        "frozen_gene_symbol",
        "historical_strict_match"
    ]],
    on="frozen_gene_symbol",
    how="inner",
    validate="one_to_one"
)

assert len(comparison) == 170

comparison["current_strict_match"] = (
    comparison["mejias_strict_signature_count"].gt(0)
)

comparison["historical_current_agreement"] = (
    comparison["historical_strict_match"]
    == comparison["current_strict_match"]
)

save(
    comparison,
    "HISTORICAL_MEJIAS_CONCORDANCE.tsv"
)

discordance = comparison.loc[
    ~comparison["historical_current_agreement"]
]

save(
    discordance,
    "HISTORICAL_MEJIAS_DISCORDANCE.tsv"
)

print(
    "Historical strict matches:",
    int(comparison["historical_strict_match"].sum())
)

print(
    "Current strict matches:",
    int(comparison["current_strict_match"].sum())
)

print(
    "Gene-level discordance:",
    len(discordance)
)

if len(discordance):
    print(discordance.to_string(index=False))

# ==================================================
# 9. Interpretation restrictions
# ==================================================

print("\n=== 9. INTERPRETATION RESTRICTIONS ===")

restrictions = [
    (
        "MEJIAS_2013",
        "Same discovery dataset; prior reporting only."
    ),
    (
        "RSV_META2020",
        "Includes GSE38900; not independent validation."
    ),
    (
        "RSV_META2020",
        "Logistic coefficients are not DE effect directions."
    ),
    (
        "COMMON_BACKGROUND",
        "Coverage sensitivity only; not an approved null universe."
    ),
    (
        "FROZEN170",
        "Original membership remains unchanged."
    ),
    (
        "RSV_AMPLIFIED",
        "Only one of three genes is strict common-background eligible."
    ),
    (
        "UNMATCHED_GENES",
        "Absence from recovered signatures does not establish novelty."
    ),
    (
        "IFN224",
        "Outside-reference membership does not establish IFN independence."
    ),
    (
        "IDENTIFIERS",
        "Strict matching refers to reference mapping; "
        "architecture identifier limitations remain."
    ),
    (
        "STATISTICS",
        "No Fisher tests, odds ratios or enrichment FDR calculated."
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
# 10. Final integrity verification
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
    "task": "B2-A-04B",
    "protected_sources_verified": 4,
    "frozen_architecture_genes": 170,
    "reference_signatures": 13,
    "primary_comparisons": 52,
    "comparison_modes": 4,
    "total_descriptive_comparisons": 208,
    "gene_level_overlap_records": len(details),
    "prior_reporting_registry_genes": len(gene_registry),

    "mejias_strict_matched_genes": int(
        gene_registry[
            "mejias_strict_signature_count"
        ].gt(0).sum()
    ),

    "RSV17_strict_matched_genes": int(
        gene_registry["RSV_META2020_17_match"].sum()
    ),

    "any_published_strict_matched_genes": int(
        gene_registry["any_published_strict_match"].sum()
    ),

    "IFN224_matched_genes": int(
        gene_registry["IFN_ORIGINAL_224_match"].sum()
    ),

    "historical_mejias_discordance": len(discordance),

    "historical_reconciliation_required":
        bool(len(discordance)),

    "fisher_tests_performed": 0,
    "inferential_enrichment_authorized": False,
    "directional_concordance_recomputed": False,
    "independent_validation_claim_authorized": False,
    "novel_gene_claim_authorized": False,
    "frozen_membership_modified": False,
    "protected_sources_modified": 0,

    "status": (
        "DESCRIPTIVE_BENCHMARKING_COMPLETE"
        if len(discordance) == 0
        else "DESCRIPTIVE_BENCHMARKING_REVIEW_REQUIRED"
    )
}

(OUT / "FINAL_SUMMARY.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

manifest_files = sorted(
    list(OUT.glob("*.tsv"))
    + [
        OUT / "FINAL_SUMMARY.json",
        OUT / "benchmark_published_signatures.py"
    ]
)

with (OUT / "OUTPUT_SHA256.txt").open("w") as f:
    for p in manifest_files:
        f.write(f"{sha256(p)}  {p.name}\n")

print(json.dumps(report, indent=2))

print("\nB2_A_04B=" + report["status"])

