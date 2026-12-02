from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import subprocess
import pandas as pd

ROOT = Path.cwd()
OUT = ROOT / "runtime_test_logs/B2-A-03"

FREEZE = (
    ROOT / "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

S43 = ROOT / "logs/session43"
RAW = S43 / "43.02A-03"
HARM = S43 / "43.02A-04E-B01"
CONC = S43 / "43.02B-02-03"

print("=== B2-A-03: SIGNATURE ELIGIBILITY AUDIT ===")
print("UTC:", datetime.now(timezone.utc).isoformat())

def read(path):
    return pd.read_csv(
        path, sep="\t", dtype=str,
        keep_default_na=False
    )

def save(df, name):
    df.to_csv(OUT / name, sep="\t", index=False)

def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()

def ids(series):
    return {
        str(x).strip()
        for x in series
        if str(x).strip().isdigit()
        and int(str(x).strip()) > 0
    }

# ==================================================
# 1. Protected source verification
# ==================================================

print("\n=== 1. PROTECTED SOURCE VERIFICATION ===")

protected = read(
    FREEZE / "PROTECTED_SOURCE_SHA256.tsv"
)

assert len(protected) == 4

protected_records = []

for row in protected.itertuples(index=False):

    p = ROOT / row.path

    assert p.is_file(), f"Missing protected source: {p}"

    observed = sha256(p)

    status = (
        "PASS" if observed == row.sha256
        else "FAIL"
    )

    protected_records.append({
        "path": row.path,
        "expected_sha256": row.sha256,
        "observed_sha256": observed,
        "status": status
    })

    print(status, row.path)

save(
    pd.DataFrame(protected_records),
    "PROTECTED_SOURCE_VERIFICATION.tsv"
)

assert all(
    r["status"] == "PASS"
    for r in protected_records
)

# ==================================================
# 2. Historical checksum verification
# ==================================================

print("\n=== 2. HISTORICAL CHECKSUM VERIFICATION ===")

manifest_records = []

for directory in [RAW, HARM, CONC]:

    manifest = directory / "OUTPUT_SHA256.txt"

    assert manifest.is_file()

    result = subprocess.run(
        ["sha256sum", "-c", manifest.name],
        cwd=directory,
        capture_output=True,
        text=True
    )

    output = result.stdout + result.stderr

    print("\nDIRECTORY:", directory.relative_to(ROOT))
    print(output)

    (OUT / (
        directory.name + "_CHECKSUM_VERIFICATION.txt"
    )).write_text(output)

    manifest_records.append({
        "directory": str(directory.relative_to(ROOT)),
        "returncode": result.returncode,
        "status": (
            "PASS" if result.returncode == 0
            else "FAIL"
        )
    })

save(
    pd.DataFrame(manifest_records),
    "HISTORICAL_MANIFEST_VERIFICATION.tsv"
)

assert all(
    r["status"] == "PASS"
    for r in manifest_records
), "Historical checksum verification requires review"

# ==================================================
# 3. Frozen170 architecture concordance
# ==================================================

print("\n=== 3. FROZEN170 ARCHITECTURE CONCORDANCE ===")

architecture = read(
    ROOT / "results/figure2_influenza_centered/"
    "frozen_submission_v5/tables/"
    "Figure2C_v8_replicated_170_gene_architecture.tsv"
)

identity = read(
    HARM / "FROZEN170_COMPARISON_IDENTITIES.tsv"
)

comparison = read(
    CONC / "FROZEN170_FINAL_MEJIAS_COMPARISON.tsv"
)

expected = {
    "Shared core": 130,
    "Influenza-amplified": 37,
    "RSV-amplified": 3
}

assert len(architecture) == 170
assert len(identity) == 170
assert len(comparison) == 170

assert architecture["gene_symbol"].is_unique
assert identity["frozen_gene_symbol"].is_unique
assert comparison["frozen_gene_symbol"].is_unique

assert architecture[
    "architecture_class"
].value_counts().to_dict() == expected

canonical_pairs = set(zip(
    architecture["gene_symbol"],
    architecture["architecture_class"]
))

identity_pairs = set(zip(
    identity["frozen_gene_symbol"],
    identity["architecture_class"]
))

comparison_pairs = set(zip(
    comparison["frozen_gene_symbol"],
    comparison["architecture_class"]
))

assert canonical_pairs == identity_pairs
assert canonical_pairs == comparison_pairs

identity_columns = [
    "frozen_gene_symbol",
    "architecture_class",
    "current_entrez_id",
    "current_gene_symbol",
    "probe_specificity_flag"
]

assert set(map(
    tuple, identity[identity_columns].values
)) == set(map(
    tuple, comparison[identity_columns].values
))

print("Frozen membership concordance: 170/170")
print("Architecture concordance: 170/170")
print("Identifier registry concordance: PASS")
print(identity["architecture_class"].value_counts())

valid_identity = identity[
    identity["current_entrez_id"].str.fullmatch(
        r"[1-9][0-9]*"
    )
].copy()

duplicate_identity = valid_identity[
    valid_identity["current_entrez_id"].duplicated(
        keep=False
    )
]

flagged = identity[
    identity["probe_specificity_flag"]
    .str.lower().eq("true")
]

save(
    duplicate_identity,
    "FROZEN170_DUPLICATE_IDENTIFIER_AUDIT.tsv"
)

save(
    flagged,
    "FROZEN170_PROBE_SPECIFICITY_FLAGS.tsv"
)

print("Valid identifier rows:", len(valid_identity))
print("Unique valid identifiers:",
      len(ids(identity["current_entrez_id"])))
print("Duplicated identifier rows:",
      len(duplicate_identity))
print("Probe-specificity flagged rows:", len(flagged))

print("\nFLAGGED PROBES:")
print(flagged.to_string(index=False))

# ==================================================
# 4. Published signature reconciliation
# ==================================================

print("\n=== 4. PUBLISHED SIGNATURE RECONCILIATION ===")

registry = read(
    RAW / "PUBLISHED_SIGNATURE_REGISTRY.tsv"
)

raw = read(
    RAW / "PUBLISHED_SIGNATURE_MEMBERSHIP_RAW.tsv"
)

harm = read(
    HARM / "HARMONIZED_SIGNATURE_MEMBERSHIP.tsv"
)

keys = [
    "signature_id",
    "entry_id",
    "raw_identifier",
    "source_table",
    "origin"
]

assert len(registry) == 11
assert len(raw) == 754
assert len(harm) == 754

assert not raw.duplicated(keys).any()
assert not harm.duplicated(keys).any()

assert set(map(tuple, raw[keys].values)) == set(
    map(tuple, harm[keys].values)
)

assert set(registry["signature_id"]) == set(
    harm["signature_id"]
)

print("Raw/harmonized concordance: 754/754")
print("Published signature definitions: 11")

print("\nMAPPING STATUS:")
print(harm["mapping_status"].value_counts())

print("\nSTRICT MAPPING STATUS:")
print(harm["strict_mapping"].value_counts())

assert set(
    harm["strict_mapping"].str.lower()
).issubset({"true", "false"})

# ==================================================
# 5. Frozen reference membership
# ==================================================

print("\n=== 5. FROZEN REFERENCE MEMBERSHIP ===")

rsv17 = read(
    FREEZE / "evidence/B1-D/"
    "RSV_META2020_HARMONIZED_SIGNATURE.tsv"
)

ifn224 = read(
    FREEZE / "FROZEN_ORIGINAL_IFN224_REFERENCE.tsv"
)

ifn220 = read(
    FREEZE / "FROZEN_COMMON_IFN220_MEMBERSHIP.tsv"
)

rsv_ids = ids(rsv17["current_entrez_id"])
ifn224_ids = ids(ifn224["current_entrez_id"])
ifn220_ids = ids(ifn220["current_entrez_id"])

assert len(rsv17) == len(rsv_ids) == 17
assert len(ifn224) == len(ifn224_ids) == 224
assert len(ifn220) == len(ifn220_ids) == 220

assert ifn220_ids.issubset(ifn224_ids)

print("RSV17: 17 unique genes")
print("IFN224: 224 unique genes")
print("IFN220: 220 unique genes")
print("IFN220 subset of IFN224: PASS")

save(
    ifn224[
        ~ifn224["current_entrez_id"].isin(ifn220_ids)
    ],
    "IFN224_NOT_IN_COMMON_IFN220.tsv"
)

# ==================================================
# 6. Measurable background audit
# ==================================================

print("\n=== 6. MEASURABLE BACKGROUND AUDIT ===")

background = read(
    FREEZE / "evidence/B1-G/"
    "CLINICAL_BACKGROUND_MEMBERSHIP.tsv"
)

exclusions = read(
    FREEZE / "evidence/B1-H/"
    "FROZEN170_STRICT_EXCLUSIONS.tsv"
)

provisional = read(
    HARM / "PROVISIONAL_MEASURABLE_UNIVERSE.tsv"
)

assert len(exclusions) == 16

provisional_ids = ids(
    provisional["current_entrez_id"]
)

print("Historical provisional records:",
      len(provisional))

print("Historical provisional unique IDs:",
      len(provisional_ids))

print("\nCONTRAST-SPECIFIC EXCLUSIONS:")
print(exclusions.groupby("contrast").size())

frozen_ids = ids(identity["current_entrez_id"])

background_sets = {}
background_records = []

for contrast, group in background.groupby("contrast"):

    universe = ids(group["entrez_id"])
    background_sets[contrast] = universe

    record = {
        "contrast": contrast,
        "records": len(group),
        "unique_valid_ids": len(universe),
        "frozen170_ids_covered": len(
            frozen_ids & universe
        ),
        "rsv17_covered": len(rsv_ids & universe),
        "ifn224_covered": len(ifn224_ids & universe),
        "ifn220_covered": len(ifn220_ids & universe),
        "overlap_with_provisional_universe": len(
            universe & provisional_ids
        )
    }

    background_records.append(record)

assert background_sets

common = set.intersection(
    *background_sets.values()
)

union = set.union(
    *background_sets.values()
)

background_records.append({
    "contrast": "ALL_CONTRAST_INTERSECTION_CANDIDATE",
    "records": len(common),
    "unique_valid_ids": len(common),
    "frozen170_ids_covered": len(frozen_ids & common),
    "rsv17_covered": len(rsv_ids & common),
    "ifn224_covered": len(ifn224_ids & common),
    "ifn220_covered": len(ifn220_ids & common),
    "overlap_with_provisional_universe": len(
        common & provisional_ids
    )
})

bg_summary = pd.DataFrame(background_records)

print(bg_summary.to_string(index=False))

save(bg_summary, "BACKGROUND_COVERAGE_AUDIT.tsv")

print("All-contrast union:", len(union))
print("All-contrast intersection:", len(common))

save(
    pd.DataFrame({
        "entrez_id": sorted(common, key=int)
    }),
    "COMMON_BACKGROUND_CANDIDATE.tsv"
)

# ==================================================
# 7. Eligible reference registry
# ==================================================

print("\n=== 7. ELIGIBLE REFERENCE REGISTRY ===")

membership_records = []
eligibility_records = []

def register(
    signature_id, family, mapped, strict,
    entries, restriction
):

    assert strict.issubset(mapped)

    for gene in sorted(mapped, key=int):

        membership_records.append({
            "signature_id": signature_id,
            "reference_family": family,
            "entrez_id": gene,
            "strict_mapping": gene in strict
        })

    eligibility_records.append({
        "signature_id": signature_id,
        "reference_family": family,
        "source_entries": entries,
        "unique_mapped_genes": len(mapped),
        "strict_unique_genes": len(strict),
        "strict_genes_in_common_background": len(
            strict & common
        ),
        "descriptive_benchmarking": "ELIGIBLE",
        "enrichment_authorized": False,
        "restriction": restriction
    })

for sid, group in harm.groupby("signature_id"):

    mapped = ids(group["mapped_entrez_id"])

    strict_rows = group[
        group["strict_mapping"].str.lower().eq("true")
    ]

    strict = ids(strict_rows["mapped_entrez_id"])

    register(
        sid,
        "MEJIAS_2013",
        mapped,
        strict,
        len(group),
        "Same-cohort benchmarking; recovered entries only"
    )

register(
    "RSV_META2020_17",
    "RSV_META2020",
    rsv_ids, rsv_ids, len(rsv17),
    "Diagnostic coefficients are not DE effect directions; "
    "cohort independence requires verification"
)

register(
    "IFN_ORIGINAL_224",
    "IFN_REFERENCE",
    ifn224_ids, ifn224_ids, len(ifn224),
    "Reference membership, not independent validation"
)

eligible = pd.DataFrame(eligibility_records)

assert len(eligible) == 13

save(
    eligible,
    "ELIGIBLE_SIGNATURE_REGISTRY.tsv"
)

save(
    pd.DataFrame(membership_records),
    "HARMONIZED_ELIGIBLE_SIGNATURE_MEMBERSHIP.tsv"
)

print(eligible.to_string(index=False))

# ==================================================
# 8. Statistical release restrictions
# ==================================================

print("\n=== 8. STATISTICAL RELEASE RESTRICTIONS ===")

restrictions = [
    {
        "reference": "MEJIAS_2013",
        "issue": "Published selection backgrounds",
        "disposition": "REVIEW_REQUIRED_BEFORE_FISHER"
    },
    {
        "reference": "MEJIAS_2013",
        "issue": "Incomplete published table recovery",
        "disposition": "DESCRIPTIVE_RECOVERED_ENTRIES_ONLY"
    },
    {
        "reference": "RSV_META2020_17",
        "issue": "Original diagnostic selection universe",
        "disposition": "REVIEW_REQUIRED_BEFORE_FISHER"
    },
    {
        "reference": "RSV_META2020_17",
        "issue": "Logistic coefficient direction",
        "disposition": "DO_NOT_TREAT_AS_DE_DIRECTION"
    },
    {
        "reference": "IFN_ORIGINAL_224",
        "issue": "Frozen170 selection universe",
        "disposition": "VERIFY_ARCHITECTURE_SELECTION_BACKGROUND"
    },
    {
        "reference": "IFN_COMMON_220",
        "issue": "Reference purpose",
        "disposition": "PRIMARY_SAMPLE_LEVEL_SCORING"
    },
    {
        "reference": "ALL",
        "issue": "Historical provisional universe",
        "disposition": "NOT_AUTOMATICALLY_AUTHORIZED"
    },
    {
        "reference": "ALL",
        "issue": "Block 2 statistical release",
        "disposition": "EXPLICIT_RELEASE_CHECKPOINT_REQUIRED"
    }
]

save(
    pd.DataFrame(restrictions),
    "STATISTICAL_RELEASE_RESTRICTIONS.tsv"
)

print(pd.DataFrame(restrictions).to_string(index=False))

# ==================================================
# 9. Final verification and summary
# ==================================================

print("\n=== 9. FINAL EXECUTION SUMMARY ===")

for row in protected.itertuples(index=False):
    assert sha256(ROOT / row.path) == row.sha256

report = {
    "task": "B2-A-03",
    "protected_sources_verified": 4,
    "historical_manifests_verified": 3,
    "frozen170_membership_concordance": 170,
    "architecture_counts": expected,
    "published_membership_records_reconciled": 754,
    "mejias_signatures": 11,
    "rsv17_reference_genes": len(rsv_ids),
    "ifn224_reference_genes": len(ifn224_ids),
    "ifn220_reference_genes": len(ifn220_ids),
    "eligible_benchmarking_signatures": len(eligible),
    "strict_exclusion_records": len(exclusions),
    "clinical_background_contrasts": len(background_sets),
    "common_background_candidate_genes": len(common),
    "provisional_universe_unique_ids": len(provisional_ids),
    "final_selection_universe_authorized": False,
    "statistical_enrichment_authorized": False,
    "statistical_enrichment_performed": False,
    "frozen_membership_modified": False,
    "protected_sources_modified": 0,
    "new_downloads": 0,
    "status": "SIGNATURE_ELIGIBILITY_AUDIT_COMPLETE"
}

(OUT / "FINAL_SUMMARY.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print(json.dumps(report, indent=2))

print("\nB2_A_03=SIGNATURE_ELIGIBILITY_AUDIT_COMPLETE")

