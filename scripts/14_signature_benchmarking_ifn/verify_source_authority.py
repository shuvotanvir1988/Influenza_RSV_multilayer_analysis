from pathlib import Path
from datetime import datetime, timezone
import hashlib
import json
import subprocess
import pandas as pd

ROOT = Path.cwd()
OUT = ROOT / "runtime_test_logs/B2-A-02"

FREEZE = (
    ROOT / "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

S43 = ROOT / "logs/session43"

print("=== B2-A-02: SOURCE AUTHORITY AUDIT ===")
print("UTC:", datetime.now(timezone.utc).isoformat())

def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()

# --------------------------------------------------
# 1. Verify canonical Block 1 freeze
# --------------------------------------------------

print("\n=== 1. CANONICAL FREEZE VERIFICATION ===")

assert FREEZE.is_dir(), "Block 1 freeze missing"

manifest = FREEZE / "FREEZE_SHA256.txt"

assert manifest.is_file(), "Freeze manifest missing"

verification = subprocess.run(
    ["sha256sum", "-c", manifest.name],
    cwd=FREEZE,
    capture_output=True,
    text=True
)

verification_text = (
    verification.stdout + verification.stderr
)

print(verification_text)

(OUT / "BLOCK1_CHECKSUM_VERIFICATION.txt").write_text(
    verification_text
)

assert verification.returncode == 0, (
    "Canonical Block 1 checksum verification failed"
)

print("BLOCK1_FREEZE_INTEGRITY=PASS")

# --------------------------------------------------
# 2. Recover frozen protocol and source authority
# --------------------------------------------------

print("\n=== 2. FROZEN STATISTICAL PROTOCOL ===")

protocol_path = FREEZE / "STATISTICAL_PROTOCOL_v1.0.json"

protocol = json.loads(protocol_path.read_text())

print(json.dumps(protocol, indent=2))

print("\n=== 3. BLOCK 1 FINAL SUMMARY ===")

summary = json.loads(
    (FREEZE / "FINAL_SUMMARY.json").read_text()
)

print(json.dumps(summary, indent=2))

# --------------------------------------------------
# 3. Inspect authoritative registries
# --------------------------------------------------

print("\n=== 4. FROZEN EVIDENCE REGISTRIES ===")

registry_names = [
    "FINAL_MODULE_ELIGIBILITY.tsv",
    "FINAL_LIMITATION_REGISTER.tsv",
    "CONSOLIDATED_EVIDENCE_REGISTRY.tsv",
    "PROTECTED_SOURCE_SHA256.tsv",
    "BLOCK1_FINAL_CHECKLIST.tsv"
]

for name in registry_names:
    p = FREEZE / name

    assert p.is_file(), f"Missing registry: {name}"

    df = pd.read_csv(
        p, sep="\t", dtype=str,
        keep_default_na=False
    )

    print("\nFILE:", name)
    print("SHAPE:", df.shape)
    print("COLUMNS:", list(df.columns))
    print(df.to_string(index=False))

# --------------------------------------------------
# 4. Inspect candidate analytical inputs
# --------------------------------------------------

print("\n=== 5. ANALYTICAL INPUT SCHEMAS ===")

sources = {
    "IFN224_REFERENCE":
        FREEZE / "FROZEN_ORIGINAL_IFN224_REFERENCE.tsv",

    "IFN220_MEMBERSHIP":
        FREEZE / "FROZEN_COMMON_IFN220_MEMBERSHIP.tsv",

    "IFN220_PLATFORM_FEATURES":
        FREEZE / "FROZEN_IFN220_PLATFORM_FEATURES.tsv",

    "IFN220_SAMPLE_SCORES":
        FREEZE / "FROZEN_IFN220_SAMPLE_SCORES.tsv",

    "IFN220_MODEL_FEASIBILITY":
        FREEZE / "FROZEN_IFN220_MODEL_FEASIBILITY.tsv",

    "RSV_META2020":
        FREEZE / "evidence/B1-D/"
        "RSV_META2020_HARMONIZED_SIGNATURE.tsv",

    "CLINICAL_BACKGROUND":
        FREEZE / "evidence/B1-G/"
        "CLINICAL_BACKGROUND_MEMBERSHIP.tsv",

    "STRICT_EXCLUSIONS":
        FREEZE / "evidence/B1-H/"
        "FROZEN170_STRICT_EXCLUSIONS.tsv",

    "PRIMARY_SAMPLE_ALIGNMENT":
        FREEZE / "evidence/B1-J-FINAL/"
        "VERIFIED_PRIMARY_SAMPLE_ALIGNMENT.tsv",

    "HISTORICAL_SIGNATURE_REGISTRY":
        S43 / "43.02A-03/"
        "PUBLISHED_SIGNATURE_REGISTRY.tsv",

    "HISTORICAL_SIGNATURE_RAW":
        S43 / "43.02A-03/"
        "PUBLISHED_SIGNATURE_MEMBERSHIP_RAW.tsv",

    "HISTORICAL_SIGNATURE_HARMONIZED":
        S43 / "43.02A-04E-B01/"
        "HARMONIZED_SIGNATURE_MEMBERSHIP.tsv",

    "HISTORICAL_MAPPING_COVERAGE":
        S43 / "43.02A-04E-B01/"
        "PUBLISHED_SIGNATURE_MAPPING_COVERAGE.tsv",

    "FROZEN170_IDENTITIES":
        S43 / "43.02A-04E-B01/"
        "FROZEN170_COMPARISON_IDENTITIES.tsv",

    "PROVISIONAL_UNIVERSE":
        S43 / "43.02A-04E-B01/"
        "PROVISIONAL_MEASURABLE_UNIVERSE.tsv",

    "HISTORICAL_OVERLAP":
        S43 / "43.02A-04E-B01/"
        "EXACT_SIGNATURE_OVERLAP.tsv",

    "HISTORICAL_GENE_OVERLAP":
        S43 / "43.02A-04E-B01/"
        "FROZEN170_PUBLICATION_OVERLAP_REGISTRY.tsv",

    "HISTORICAL_MEJIAS_COMPARISON":
        S43 / "43.02B-02-03/"
        "FROZEN170_FINAL_MEJIAS_COMPARISON.tsv",

    "FROZEN_FIGURE2_ARCHITECTURE":
        ROOT / "results/figure2_influenza_centered/"
        "frozen_submission_v5/tables/"
        "Figure2C_v8_replicated_170_gene_architecture.tsv"
}

records = []
schemas = {}

for role, path in sources.items():

    assert path.is_file(), (
        f"Missing source: {role}: {path}"
    )

    df = pd.read_csv(
        path, sep="\t", dtype=str,
        keep_default_na=False
    )

    authority = (
        "BLOCK1_FROZEN"
        if FREEZE in path.parents
        else "HISTORICAL_REQUIRES_REVIEW"
    )

    records.append({
        "role": role,
        "path": str(path.relative_to(ROOT)),
        "rows": len(df),
        "columns": len(df.columns),
        "sha256": sha256(path),
        "authority": authority
    })

    schemas[role] = {
        "shape": list(df.shape),
        "columns": list(df.columns),
        "preview": df.head(3).to_dict("records")
    }

    print("\nROLE:", role)
    print("PATH:", path.relative_to(ROOT))
    print("AUTHORITY:", authority)
    print("SHAPE:", df.shape)
    print("COLUMNS:", list(df.columns))
    print(df.head(3).to_string(index=False))

    if role in {
        "HISTORICAL_SIGNATURE_REGISTRY",
        "HISTORICAL_MAPPING_COVERAGE",
        "IFN220_MODEL_FEASIBILITY"
    }:
        print("\nCOMPLETE TABLE:")
        print(df.to_string(index=False))

# --------------------------------------------------
# 5. Inspect relevant historical provenance
# --------------------------------------------------

print("\n=== 6. HISTORICAL PROVENANCE FILES ===")

historical_dirs = [
    S43 / "43.02A-03",
    S43 / "43.02A-04E-B01",
    S43 / "43.02B-02-03"
]

for directory in historical_dirs:

    print("\nDIRECTORY:", directory.relative_to(ROOT))

    for p in sorted(directory.iterdir()):

        if not p.is_file():
            continue

        print(p.name, "| bytes:", p.stat().st_size)

        if (
            p.suffix == ".json"
            and "summary" in p.name.lower()
        ):
            print(p.read_text())

# --------------------------------------------------
# 6. Save audit outputs
# --------------------------------------------------

pd.DataFrame(records).to_csv(
    OUT / "ANALYTICAL_SOURCE_AUTHORITY.tsv",
    sep="\t", index=False
)

(OUT / "ANALYTICAL_INPUT_SCHEMAS.json").write_text(
    json.dumps(schemas, indent=2) + "\n"
)

report = {
    "task": "B2-A-02",
    "block1_freeze_integrity": "PASS",
    "sources_inspected": len(records),
    "block1_frozen_sources": sum(
        r["authority"] == "BLOCK1_FROZEN"
        for r in records
    ),
    "historical_sources_requiring_review": sum(
        r["authority"] == "HISTORICAL_REQUIRES_REVIEW"
        for r in records
    ),
    "historical_universe_finalized": False,
    "protected_source_registry_inspected": True,
    "protected_external_sources_reverified": False,
    "scientific_results_modified": False,
    "new_statistical_analyses": False,
    "new_downloads": False,
    "status": "CANONICAL_FREEZE_VERIFIED_SOURCE_REVIEW_READY"
}

(OUT / "FINAL_SUMMARY.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

print("\n=== 7. EXECUTION SUMMARY ===")
print(json.dumps(report, indent=2))

print("\nB2_A_02=CANONICAL_FREEZE_VERIFIED_SOURCE_REVIEW_READY")

