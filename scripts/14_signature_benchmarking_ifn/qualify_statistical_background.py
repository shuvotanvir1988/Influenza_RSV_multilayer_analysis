from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import re
import pandas as pd

ROOT = Path.cwd()
OUT = ROOT / "runtime_test_logs/B2-A-04A"
PREV = ROOT / "runtime_test_logs/B2-A-03"

FREEZE = (
    ROOT / "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

S43 = ROOT / "logs/session43"
S44 = ROOT / "logs/session44"

print("=== B2-A-04A: STATISTICAL BACKGROUND QUALIFICATION ===")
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

# ==================================================
# 1. Verify preceding checkpoint
# ==================================================

print("\n=== 1. PRECEDING CHECKPOINT ===")

previous = json.loads(
    (PREV / "FINAL_SUMMARY.json").read_text()
)

assert previous["status"] == (
    "SIGNATURE_ELIGIBILITY_AUDIT_COMPLETE"
)

assert previous["protected_sources_verified"] == 4
assert previous["eligible_benchmarking_signatures"] == 13
assert previous["common_background_candidate_genes"] == 17578

print("B2-A-03 checkpoint: PASS")

protected = read(
    FREEZE / "PROTECTED_SOURCE_SHA256.tsv"
)

for row in protected.itertuples(index=False):
    assert sha256(ROOT / row.path) == row.sha256
    print("PASS", row.path)

# ==================================================
# 2. Recover original architecture selection rules
# ==================================================

print("\n=== 2. ORIGINAL ARCHITECTURE SELECTION RULES ===")

SCRIPT_ROOT = (
    ROOT / "scripts/manuscript_reproducibility/"
    "04_signature_architecture"
)

script_names = [
    "scripts_signature_analysis__build_gene_evidence_master.py",
    "scripts_signature_analysis__classify_pathogen_response_patterns.py",
    "scripts_signature_analysis__audit_signature_concordance.py",
    "scripts_signature_analysis__run_signature_sensitivity.py"
]

pattern = re.compile(
    r"replicat|shared_core|amplified|biased|"
    r"threshold|logfc|fdr|adj\.p|"
    r"universe|background|merge\(|"
    r"intersection|dropna|read_csv|"
    r"read_table|\.tsv",
    re.I
)

rule_records = []

for name in script_names:

    p = SCRIPT_ROOT / name

    assert p.is_file(), f"Missing script: {p}"

    lines = p.read_text().splitlines()

    selected = set()

    for i, line in enumerate(lines):
        if pattern.search(line):
            selected.update(
                range(
                    max(0, i - 2),
                    min(len(lines), i + 3)
                )
            )

    print("\nSCRIPT:", p.relative_to(ROOT))
    print("SHA256:", sha256(p))

    for i in sorted(selected):

        rule_records.append({
            "script": str(p.relative_to(ROOT)),
            "line": i + 1,
            "content": lines[i]
        })

        print(f"{i+1:04d}: {lines[i]}")

save(
    pd.DataFrame(rule_records),
    "ORIGINAL_SELECTION_RULE_EVIDENCE.tsv"
)

# ==================================================
# 3. Recover actual gene evidence master schema
# ==================================================

print("\n=== 3. ORIGINAL GENE EVIDENCE MASTER ===")

master_path = (
    ROOT / "results/DS001_GSE38900/"
    "signature_analysis/tables/"
    "DS001_GSE38900_gene_evidence_master_final_classification.tsv"
)

master = read(master_path)

print("PATH:", master_path.relative_to(ROOT))
print("SHAPE:", master.shape)
print("COLUMNS:", list(master.columns))
print(master.head(3).to_string(index=False))

column_records = []

for col in master.columns:

    values = master[col]

    column_records.append({
        "column": col,
        "nonempty": int(values.ne("").sum()),
        "empty": int(values.eq("").sum()),
        "unique_nonempty": int(
            values[values.ne("")].nunique()
        ),
        "examples": json.dumps(
            values[values.ne("")]
            .drop_duplicates()
            .head(5)
            .tolist()
        )
    })

save(
    pd.DataFrame(column_records),
    "GENE_EVIDENCE_MASTER_SCHEMA.tsv"
)

print("\nCLASSIFICATION AND ELIGIBILITY FIELDS:")

for col in master.columns:

    if re.search(
        r"class|replicat|shared|amplif|"
        r"eligible|measur|direction|bias",
        col, re.I
    ):

        if master[col].nunique() <= 25:

            print("\nCOLUMN:", col)
            print(
                master[col]
                .value_counts(dropna=False)
                .to_string()
            )

# ==================================================
# 4. Identify excluded Frozen170 genes
# ==================================================

print("\n=== 4. FROZEN170 BACKGROUND ELIGIBILITY ===")

identity = read(
    S43 / "43.02A-04E-B01/"
    "FROZEN170_COMPARISON_IDENTITIES.tsv"
)

background = read(
    FREEZE / "evidence/B1-G/"
    "CLINICAL_BACKGROUND_MEMBERSHIP.tsv"
)

exclusions = read(
    FREEZE / "evidence/B1-H/"
    "FROZEN170_STRICT_EXCLUSIONS.tsv"
)

common = set(
    read(
        PREV / "COMMON_BACKGROUND_CANDIDATE.tsv"
    )["entrez_id"]
)

assert len(identity) == 170
assert len(common) == 17578

for contrast, group in background.groupby("contrast"):

    eligible_ids = set(group["entrez_id"])

    identity[
        f"eligible_{contrast}"
    ] = identity["current_entrez_id"].isin(
        eligible_ids
    )

identity["eligible_common"] = (
    identity["current_entrez_id"].isin(common)
)

assert identity["eligible_common"].sum() == 165

outside = identity[
    ~identity["eligible_common"]
].copy()

assert len(outside) == 5

print("\nFIVE GENES OUTSIDE COMMON BACKGROUND:")
print(outside.to_string(index=False))

print("\nSTRICT EXCLUSION EVIDENCE:")
print(exclusions.to_string(index=False))

save(
    identity,
    "FROZEN170_BACKGROUND_ELIGIBILITY.tsv"
)

save(
    outside,
    "FROZEN170_OUTSIDE_COMMON_BACKGROUND.tsv"
)

print("\nARCHITECTURE-SPECIFIC ELIGIBILITY:")

coverage = (
    identity.groupby("architecture_class")
    .agg(
        original_genes=("frozen_gene_symbol", "size"),
        common_eligible=("eligible_common", "sum")
    )
    .reset_index()
)

coverage["excluded"] = (
    coverage["original_genes"]
    - coverage["common_eligible"]
)

print(coverage.to_string(index=False))

save(
    coverage,
    "ARCHITECTURE_BACKGROUND_COVERAGE.tsv"
)

# ==================================================
# 5. Review published selection-background evidence
# ==================================================

print("\n=== 5. PUBLISHED SELECTION BACKGROUND EVIDENCE ===")

publication_files = [
    S43 / "43.02A-03/"
    "PUBLICATION_DISCREPANCY_REGISTER.tsv",

    S43 / "43.02A-04E-B01/"
    "INTERPRETATION_LIMITATIONS.txt",

    S43 / "43.02B-02-03/"
    "INTERPRETATION_LIMITATIONS.txt",

    S44 / "B1-B/"
    "PUBLICATION_ACQUISITION_REGISTRY.tsv",

    S44 / "B1-H/"
    "PUBLICATION_METHOD_EVIDENCE.tsv",

    S44 / "B1-K/"
    "PUBLICATION_METHOD_EVIDENCE.tsv",

    S44 / "B1-C/"
    "TARGETED_PUBLICATION_ACQUISITION.tsv"
]

publication_pattern = re.compile(
    r"mejias|rsv_meta|1831|1001549|"
    r"classifier|selection|background|"
    r"universe|interferon|diagnostic",
    re.I
)

publication_records = []

for p in publication_files:

    assert p.is_file(), f"Missing evidence: {p}"

    print("\nFILE:", p.relative_to(ROOT))

    if p.suffix == ".tsv":

        df = read(p)

        mask = df.apply(
            lambda row: bool(
                publication_pattern.search(
                    " ".join(row.astype(str))
                )
            ),
            axis=1
        )

        selected = df[mask]

        print("SHAPE:", df.shape)
        print("COLUMNS:", list(df.columns))
        print("RELEVANT RECORDS:", len(selected))

        for i, row in selected.iterrows():

            record = {
                "source": str(p.relative_to(ROOT)),
                "record": int(i) + 1,
                "evidence": json.dumps(
                    row.to_dict(),
                    ensure_ascii=False
                )
            }

            publication_records.append(record)

            print(record["evidence"][:1500])

    else:

        content = p.read_text()

        publication_records.append({
            "source": str(p.relative_to(ROOT)),
            "record": 1,
            "evidence": content
        })

        print(content)

save(
    pd.DataFrame(publication_records),
    "PUBLISHED_SELECTION_BACKGROUND_EVIDENCE.tsv"
)

# ==================================================
# 6. Prepare comparison-specific eligibility
# ==================================================

print("\n=== 6. COMPARISON-SPECIFIC ELIGIBILITY ===")

registry = read(
    PREV / "ELIGIBLE_SIGNATURE_REGISTRY.tsv"
)

membership = read(
    PREV / "HARMONIZED_ELIGIBLE_SIGNATURE_MEMBERSHIP.tsv"
)

assert len(registry) == 13

records = []

for ref in registry.itertuples(index=False):

    subset = membership[
        membership["signature_id"].eq(
            ref.signature_id
        )
    ]

    strict = set(
        subset.loc[
            subset["strict_mapping"]
            .str.lower().eq("true"),
            "entrez_id"
        ]
    )

    for arch in [
        "ALL_170",
        "Shared core",
        "Influenza-amplified",
        "RSV-amplified"
    ]:

        selected = (
            identity
            if arch == "ALL_170"
            else identity[
                identity["architecture_class"].eq(arch)
            ]
        )

        eligible = set(
            selected["current_entrez_id"]
        ) & common

        records.append({
            "signature_id": ref.signature_id,
            "reference_family": ref.reference_family,
            "architecture": arch,
            "original_architecture_size": len(selected),
            "common_eligible_architecture_size": len(eligible),
            "strict_reference_size": len(strict),
            "common_eligible_reference_size": len(
                strict & common
            ),
            "candidate_background_size": len(common),
            "descriptive_comparison_eligible": True,
            "fisher_test_authorized": False
        })

comparison_registry = pd.DataFrame(records)

assert len(comparison_registry) == 52

save(
    comparison_registry,
    "COMPARISON_ELIGIBILITY_REGISTRY.tsv"
)

print(comparison_registry.to_string(index=False))

# ==================================================
# 7. Final integrity and release summary
# ==================================================

print("\n=== 7. FINAL INTEGRITY VERIFICATION ===")

for row in protected.itertuples(index=False):
    assert sha256(ROOT / row.path) == row.sha256

report = {
    "task": "B2-A-04A",
    "protected_sources_verified": 4,
    "original_selection_scripts_reviewed": len(script_names),
    "gene_evidence_master_rows": len(master),
    "gene_evidence_master_columns": len(master.columns),
    "frozen170_original": 170,
    "common_background_candidate": len(common),
    "frozen170_common_eligible": 165,
    "frozen170_outside_common": 5,
    "reference_signatures": 13,
    "planned_descriptive_comparisons": 52,
    "publication_evidence_records_recovered": len(
        publication_records
    ),
    "selection_background_finalized": False,
    "fisher_tests_authorized": False,
    "statistical_tests_performed": False,
    "frozen_membership_modified": False,
    "protected_sources_modified": 0,
    "status": "BACKGROUND_EVIDENCE_READY_FOR_RELEASE_REVIEW"
}

(OUT / "FINAL_SUMMARY.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print(json.dumps(report, indent=2))

print(
    "\nB2_A_04A="
    "BACKGROUND_EVIDENCE_READY_FOR_RELEASE_REVIEW"
)

