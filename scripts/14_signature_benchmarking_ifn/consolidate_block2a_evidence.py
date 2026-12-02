from pathlib import Path
from datetime import datetime, timezone
import hashlib
import subprocess
import shutil
import json
import pandas as pd

ROOT = Path.cwd()
LOG = ROOT / "runtime_test_logs"
OUT = LOG / "B2-A-08A"

STAGE = OUT / "BLOCK2A_EVIDENCE_STAGING_v1.0"

FREEZE = (
    ROOT / "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

print("=== B2-A-08A: FINAL EVIDENCE CONSOLIDATION ===")
print("UTC:", datetime.now(timezone.utc).isoformat())

def sha(path):
    h = hashlib.sha256()

    with path.open("rb") as f:
        for block in iter(
            lambda: f.read(1048576), b""
        ):
            h.update(block)

    return h.hexdigest()

def read(path):
    assert path.is_file(), f"Missing: {path}"

    return pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False
    )

def load_json(path):
    assert path.is_file(), f"Missing: {path}"
    return json.loads(path.read_text())

def write_json(path, obj):
    path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    path.write_text(
        json.dumps(obj, indent=2) + "\n"
    )

def save(df, path):
    path.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    df.to_csv(
        path,
        sep="\t",
        index=False
    )

assert not STAGE.exists(), (
    f"Staging directory already exists: {STAGE}. "
    "Preserve and review it before rerunning."
)

# ==================================================
# 1. Final scientific acceptance gate
# ==================================================

print("\n=== 1. FINAL SCIENTIFIC ACCEPTANCE ===")

audit = load_json(
    LOG / "B2-A-07/FINAL_SUMMARY.json"
)

assert audit["status"] == (
    "SCIENTIFIC_INTERPRETATION_AUDIT_COMPLETE"
)

expected = {
    "preceding_manifests_verified": 6,
    "protected_sources_verified": 4,
    "frozen_architecture_genes": 170,
    "published_strict_overlap": 48,
    "published_mapped_nonstrict_only": 4,
    "without_strict_published_match": 122,
    "without_any_mapped_published_match": 118,
    "Mejias_strict_overlap": 47,
    "RSV17_overlap": 2,
    "IFN224_members": 47,
    "outside_IFN224": 123,
    "IFN_membership_robustness_modes": 4,
    "sample_scores_verified": 241,
    "augmented_designs_verified": 8,
    "primary_designs_verified": 2,
    "sensitivity_designs_verified": 6,
    "historical_directional_sources_verified": 8,
    "historical_Mejias_discrepancies": 0,
    "scientific_claims_audited": 17,
    "supported_claims": 3,
    "supported_descriptive_claims": 5,
    "unauthorized_claims": 9,
    "Block2B_requirements": 18,
    "qualified_manuscript_statements": 7,
    "new_inferential_tests": 0,
    "protected_sources_modified": 0
}

for key, value in expected.items():

    assert audit[key] == value, (
        key, audit[key], value
    )

    print("PASS", key, value)

for key in [
    "conditional_DE_performed",
    "independent_validation_claim_authorized",
    "biological_IFN_independence_claim_authorized",
    "novel_gene_claim_authorized",
    "frozen_membership_modified",
    "preceding_evidence_modified"
]:

    assert audit[key] is False

assert audit["correction_register_finalized"]
assert audit["scoring_protocol_metadata_finalized"]

# ==================================================
# 2. Verify accepted analytical manifests
# ==================================================

print("\n=== 2. SOURCE MANIFEST VERIFICATION ===")

manifest_sources = [
    (
        "BLOCK1",
        FREEZE,
        "FREEZE_SHA256.txt"
    ),
    (
        "B2-A-04B",
        LOG / "B2-A-04B",
        "OUTPUT_SHA256.txt"
    ),
    (
        "B2-A-05",
        LOG / "B2-A-05",
        "OUTPUT_SHA256.txt"
    ),
    (
        "B2-A-06A",
        LOG / "B2-A-06A",
        "OUTPUT_SHA256.txt"
    ),
    (
        "B2-A-06B-R02",
        LOG / "B2-A-06B-R02",
        "OUTPUT_SHA256.txt"
    ),
    (
        "B2-A-07",
        LOG / "B2-A-07",
        "OUTPUT_SHA256.txt"
    ),
    (
        "SESSION43_DIRECTIONAL",
        ROOT / "logs/session43/43.02B-02-03",
        "OUTPUT_SHA256.txt"
    )
]

manifest_records = []

for label, directory, manifest in manifest_sources:

    result = subprocess.run(
        ["sha256sum", "-c", manifest],
        cwd=directory,
        text=True,
        capture_output=True
    )

    (OUT / f"{label}_VERIFICATION.txt").write_text(
        result.stdout + result.stderr
    )

    assert result.returncode == 0, label

    manifest_records.append({
        "source": label,
        "directory": str(directory.relative_to(ROOT)),
        "manifest": manifest,
        "sha256": sha(directory / manifest),
        "status": "PASS"
    })

    print("PASS", label)

# ==================================================
# 3. Verify protected scientific sources
# ==================================================

print("\n=== 3. PROTECTED SOURCE INTEGRITY ===")

protected = read(
    FREEZE / "PROTECTED_SOURCE_SHA256.tsv"
)

assert len(protected) == 4

for row in protected.itertuples(index=False):

    path = ROOT / row.path

    assert path.is_file()
    assert sha(path) == row.sha256

    print("PASS", row.path)

# ==================================================
# 4. Verify all task directories
# ==================================================

print("\n=== 4. TASK EVIDENCE INVENTORY ===")

task_specs = [
    (
        "B2-A-01",
        "Source inventory",
        "ACCEPTED"
    ),
    (
        "B2-A-02",
        "Source authority audit",
        "ACCEPTED"
    ),
    (
        "B2-A-03",
        "Signature eligibility",
        "ACCEPTED"
    ),
    (
        "B2-A-04A",
        "Selection-background qualification",
        "ACCEPTED_WITH_RESTRICTIONS"
    ),
    (
        "B2-A-04B",
        "Published signature benchmarking",
        "ACCEPTED"
    ),
    (
        "B2-A-05",
        "Gene-level IFN quantification",
        "ACCEPTED"
    ),
    (
        "B2-A-06A",
        "Sample-score input qualification",
        "ACCEPTED"
    ),
    (
        "B2-A-06B",
        "Original failed score reconstruction",
        "SUPERSEDED_FAILED_EXECUTION"
    ),
    (
        "B2-A-06B-R01",
        "Failure diagnosis",
        "ACCEPTED_DIAGNOSTIC"
    ),
    (
        "B2-A-06B-R02",
        "Corrected sample-score reconstruction",
        "ACCEPTED_CANONICAL"
    ),
    (
        "B2-A-07",
        "Scientific interpretation audit",
        "ACCEPTED"
    )
]

inventory = []

allowed_suffixes = {
    ".tsv", ".csv", ".json", ".txt",
    ".log", ".py", ".r", ".sh",
    ".md", ".diff", ".yaml", ".yml"
}

for task, description, disposition in task_specs:

    directory = LOG / task

    assert directory.is_dir(), (
        f"Missing task directory: {directory}"
    )

    files = sorted(
        p for p in directory.rglob("*")
        if p.is_file()
        and p.suffix.lower() in allowed_suffixes
        and "__pycache__" not in p.parts
    )

    assert files, f"No evidence files: {task}"

    print(
        task,
        disposition,
        "files:", len(files)
    )

    for path in files:

        assert not path.is_symlink(), (
            f"Unexpected symbolic link: {path}"
        )

        relative = path.relative_to(directory)

        category = (
            "historical_provenance"
            if task in {
                "B2-A-06B",
                "B2-A-06B-R01"
            }
            else "accepted_evidence"
        )

        destination = (
            STAGE / category / task / relative
        )

        inventory.append({
            "task": task,
            "description": description,
            "disposition": disposition,
            "source": path,
            "destination": destination,
            "sha256": sha(path),
            "bytes": path.stat().st_size
        })

# ==================================================
# 5. Consolidate evidence without changing sources
# ==================================================

print("\n=== 5. CONSOLIDATE ACCEPTED EVIDENCE ===")

STAGE.mkdir(
    parents=True,
    exist_ok=False
)

evidence_records = []

for item in inventory:

    source = item["source"]
    destination = item["destination"]

    destination.parent.mkdir(
        parents=True,
        exist_ok=True
    )

    assert not destination.exists()

    shutil.copy2(
        source,
        destination
    )

    assert sha(destination) == item["sha256"]
    assert sha(source) == item["sha256"]

    evidence_records.append({
        "task": item["task"],
        "description": item["description"],
        "disposition": item["disposition"],
        "source_path":
            str(source.relative_to(ROOT)),
        "staged_path":
            str(destination.relative_to(STAGE)),
        "sha256": item["sha256"],
        "bytes": item["bytes"],
        "copy_verified": True
    })

evidence = pd.DataFrame(evidence_records)

assert evidence["staged_path"].is_unique

save(
    evidence,
    STAGE / "provenance/"
    "CONSOLIDATED_EVIDENCE_REGISTRY.tsv"
)

save(
    pd.DataFrame(manifest_records),
    STAGE / "provenance/"
    "SOURCE_MANIFEST_REGISTRY.tsv"
)

save(
    protected,
    STAGE / "provenance/"
    "PROTECTED_SOURCE_SHA256.tsv"
)

print("Evidence files consolidated:", len(evidence))
print(
    "Total evidence bytes:",
    int(evidence["bytes"].sum())
)

# ==================================================
# 6. Establish canonical scientific authorities
# ==================================================

print("\n=== 6. CANONICAL SOURCE AUTHORITIES ===")

canonical_specs = [
    (
        "PUBLISHED_SIGNATURE_BENCHMARKING",
        "B2-A-04B",
        "PRIMARY_52_STRICT_COMPARISONS.tsv"
    ),
    (
        "PUBLISHED_SIGNATURE_SENSITIVITY",
        "B2-A-04B",
        "ALL_208_DESCRIPTIVE_COMPARISONS.tsv"
    ),
    (
        "PRIOR_REPORTING_REGISTRY",
        "B2-A-04B",
        "FROZEN170_PRIOR_REPORTING_REGISTRY.tsv"
    ),
    (
        "IFN_GENE_LEVEL_REGISTRY",
        "B2-A-05",
        "FROZEN170_IFN_GENE_LEVEL_REGISTRY.tsv"
    ),
    (
        "IFN_REFERENCE_PARTITION",
        "B2-A-05",
        "ARCHITECTURE_IFN_PARTITION_SUMMARY.tsv"
    ),
    (
        "IFN_EXPRESSION_EFFECTS",
        "B2-A-05",
        "IFN_PARTITION_EXPRESSION_EFFECTS.tsv"
    ),
    (
        "IFN_SAMPLE_SCORES",
        "B2-A-06B-R02",
        "VERIFIED_241_SAMPLE_IFN_SCORES.tsv"
    ),
    (
        "IFN_MODEL_FEASIBILITY",
        "B2-A-06B-R02",
        "IFN_AUGMENTED_MODEL_FEASIBILITY.tsv"
    ),
    (
        "IFN_PLATFORM_SENSITIVITY",
        "B2-A-06B-R02",
        "PLATFORM_REFERENCE_SENSITIVITY.tsv"
    ),
    (
        "CONSOLIDATED_ARCHITECTURE",
        "B2-A-07",
        "CONSOLIDATED_ARCHITECTURE_EVIDENCE.tsv"
    ),
    (
        "IFN_MEMBERSHIP_ROBUSTNESS",
        "B2-A-07",
        "IFN_MEMBERSHIP_ROBUSTNESS_AUDIT.tsv"
    ),
    (
        "IFN_SAMPLE_ROBUSTNESS",
        "B2-A-07",
        "SAMPLE_SCORE_ROBUSTNESS_AUDIT.tsv"
    ),
    (
        "BLOCK2B_DESIGN_AUTHORITY",
        "B2-A-07",
        "BLOCK2B_AUGMENTED_DESIGN_REGISTRY.tsv"
    ),
    (
        "CORRECTION_AUTHORITY",
        "B2-A-07",
        "FINALIZED_CORRECTION_REGISTER.json"
    ),
    (
        "SCORING_PROTOCOL_AUTHORITY",
        "B2-A-07",
        "FINALIZED_IFN_SCORING_PROTOCOL.json"
    ),
    (
        "CLAIM_AUTHORITY",
        "B2-A-07",
        "MANUSCRIPT_CLAIM_AUTHORIZATION_REGISTRY.tsv"
    ),
    (
        "BLOCK2B_REQUIREMENTS",
        "B2-A-07",
        "BLOCK2B_ANALYTICAL_REQUIREMENTS.tsv"
    ),
    (
        "MANUSCRIPT_EVIDENCE",
        "B2-A-07",
        "QUALIFIED_MANUSCRIPT_EVIDENCE_STATEMENTS.tsv"
    ),
    (
        "HISTORICAL_DIRECTIONAL_AUTHORITY",
        "B2-A-07",
        "HISTORICAL_DIRECTIONAL_EVIDENCE_REGISTRY.tsv"
    )
]

authority_records = []

for role, task, filename in canonical_specs:

    source = LOG / task / filename

    staged = (
        STAGE / "accepted_evidence" /
        task / filename
    )

    assert source.is_file(), source
    assert staged.is_file(), staged

    assert sha(source) == sha(staged)

    authority_records.append({
        "authority_role": role,
        "source_task": task,
        "source_path":
            str(source.relative_to(ROOT)),
        "staged_path":
            str(staged.relative_to(STAGE)),
        "sha256": sha(source),
        "status": "CANONICAL"
    })

    print("PASS", role)

authorities = pd.DataFrame(authority_records)

assert authorities["authority_role"].is_unique

save(
    authorities,
    STAGE / "provenance/"
    "CANONICAL_SOURCE_AUTHORITY.tsv"
)

# ==================================================
# 7. Verify and register eight model designs
# ==================================================

print("\n=== 7. BLOCK2B MODEL DESIGN AUTHORITY ===")

designs = read(
    LOG / "B2-A-07/"
    "BLOCK2B_AUGMENTED_DESIGN_REGISTRY.tsv"
)

assert len(designs) == 8
assert designs["status"].eq("PASS").all()

assert designs["role"].eq("PRIMARY").sum() == 2
assert designs["role"].eq("SENSITIVITY").sum() == 6

design_records = []

for row in designs.itertuples(index=False):

    source = ROOT / row.path

    assert source.is_file()
    assert sha(source) == row.sha256

    staged = (
        STAGE / "accepted_evidence" /
        "B2-A-06B-R02" / source.name
    )

    assert staged.is_file()
    assert sha(staged) == row.sha256

    design_records.append({
        "platform": row.platform,
        "model": row.model,
        "role": row.role,
        "samples": row.samples,
        "rank": row.rank,
        "residual_df": row.residual_df,
        "original_path": row.path,
        "staged_path":
            str(staged.relative_to(STAGE)),
        "sha256": row.sha256,
        "status": "PASS"
    })

    print(
        "PASS",
        row.platform,
        row.model
    )

save(
    pd.DataFrame(design_records),
    STAGE / "handover/"
    "BLOCK2B_VERIFIED_MODEL_DESIGNS.tsv"
)

# ==================================================
# 8. Final correction register
# ==================================================

print("\n=== 8. CUMULATIVE CORRECTION REGISTER ===")

correction = load_json(
    LOG / "B2-A-07/"
    "FINALIZED_CORRECTION_REGISTER.json"
)

assert correction["correction_id"] == (
    "B2-A-CORR-001"
)

assert correction["execution_verified"]
assert correction["execution_exit_status"] == 0

assert correction[
    "confirmed_frozen_scientific_result_changes"
] == 0

assert correction["status"] == (
    "CORRECTED_EXECUTION_VERIFIED"
)

write_json(
    STAGE / "provenance/"
    "CUMULATIVE_CORRECTION_REGISTER.json",
    {
        "correction_count": 1,
        "resolved_corrections": 1,
        "confirmed_frozen_result_changes": 0,
        "corrections": [correction]
    }
)

print("Resolved implementation corrections: 1")
print("Confirmed frozen result changes: 0")

# ==================================================
# 9. Consolidated limitation register
# ==================================================

print("\n=== 9. LIMITATION REGISTER ===")

limitations = [
    (
        "L01",
        "Published signature benchmarking",
        "Mejias and RSV17 comparisons involve "
        "overlapping source cohorts.",
        "Do not claim independent validation."
    ),
    (
        "L02",
        "Published selection backgrounds",
        "Original signature-selection universes "
        "are not sufficiently established.",
        "No Fisher enrichment tests released."
    ),
    (
        "L03",
        "Identifier mapping",
        "Strict and nonstrict mappings differ.",
        "Use strict results as primary and "
        "retain mapping sensitivity."
    ),
    (
        "L04",
        "Gene novelty",
        "Absence from evaluated signatures "
        "does not establish novelty.",
        "No novel-gene claims."
    ),
    (
        "L05",
        "IFN reference membership",
        "Reference nonmembership does not "
        "establish biological independence.",
        "Use outside-IFN224 terminology."
    ),
    (
        "L06",
        "IFN subtype specificity",
        "Alpha and gamma references overlap "
        "and produce highly correlated scores.",
        "Separate sensitivity models; "
        "no subtype dominance claims."
    ),
    (
        "L07",
        "Clinical score comparisons",
        "Clinical group means are descriptive.",
        "No significance claims."
    ),
    (
        "L08",
        "Platform standardization",
        "Scores are standardized separately "
        "within each platform.",
        "Do not pool platform scores."
    ),
    (
        "L09",
        "Expression-derived covariate",
        "Outcome expression and IFN scores "
        "originate from the same matrices.",
        "Address self-inclusion and "
        "interpret conditioning noncausally."
    ),
    (
        "L10",
        "RSV17 classifier coefficients",
        "Logistic regression coefficients "
        "are not DE effect estimates.",
        "No DE direction interpretation."
    ),
    (
        "L11",
        "Conditional differential expression",
        "Conditional models have not yet "
        "been fitted.",
        "Defer conclusions to Block2B."
    ),
    (
        "L12",
        "Repository synchronization",
        "Remote producer verification "
        "has not yet been completed.",
        "Complete B2-A-08B before final freeze."
    )
]

limitation_table = pd.DataFrame(
    limitations,
    columns=[
        "limitation_id",
        "topic",
        "limitation",
        "required_interpretation"
    ]
)

save(
    limitation_table,
    STAGE / "provenance/"
    "CONSOLIDATED_LIMITATION_REGISTER.tsv"
)

print("Limitations registered:", len(limitation_table))

# ==================================================
# 10. Script authority inventory
# ==================================================

print("\n=== 10. REPRODUCIBLE PRODUCER INVENTORY ===")

scripts = evidence.loc[
    evidence["source_path"].str.lower()
    .str.endswith((".py", ".r", ".sh"))
].copy()

scripts["repository_candidate"] = (
    ~scripts["task"].isin([
        "B2-A-06B",
        "B2-A-06B-R01"
    ])
    & ~scripts["source_path"].str.contains(
        "/FAILED_",
        regex=False
    )
)

scripts["github_sync_verified"] = False

save(
    scripts,
    STAGE / "provenance/"
    "REPRODUCIBLE_SCRIPT_REGISTRY.tsv"
)

print(
    scripts[[
        "task",
        "source_path",
        "repository_candidate"
    ]].to_string(index=False)
)

corrected = (
    LOG / "B2-A-06B-R02/"
    "reconstruct_ifn_sample_scores.py"
)

assert sha(corrected) == (
    "7ea2d38fbcfb56b77a16efd434aedb19be"
    "8372cad3c1a10d25563d5f85039afb"
)

print("Canonical corrected producer: PASS")

# ==================================================
# 11. Master checklist
# ==================================================

print("\n=== 11. BLOCK2A MASTER CHECKLIST ===")

checklist = [
    ("B2-A-01", "Source inventory", "PASS"),
    ("B2-A-02", "Source authority audit", "PASS"),
    ("B2-A-03", "Signature eligibility", "PASS"),
    ("B2-A-04", "Published benchmarking", "PASS"),
    ("B2-A-05", "Gene-level IFN quantification", "PASS"),
    ("B2-A-06", "Sample-level IFN quantification", "PASS"),
    ("B2-A-07", "Scientific interpretation audit", "PASS"),
    ("B2-A-08A", "Evidence consolidation", "PASS"),
    ("B2-A-08B", "GitHub synchronization", "PENDING"),
    ("B2-A-08C", "Final archive freeze", "PENDING"),
    ("B2-A-08D", "Block2B handover", "PENDING")
]

save(
    pd.DataFrame(
        checklist,
        columns=[
            "task",
            "description",
            "status"
        ]
    ),
    STAGE / "BLOCK2A_MASTER_CHECKLIST.tsv"
)

# ==================================================
# 12. Prepare Block2B handover
# ==================================================

print("\n=== 12. BLOCK2B HANDOVER ===")

handover = {
    "source_block": "B2-A",
    "destination_block": "B2-B",
    "primary_IFN_reference_genes": 220,
    "original_reference_exclusion_genes": 224,
    "frozen_architecture_genes": 170,
    "outside_IFN224_architecture_genes": 123,
    "GPL6884_samples": 205,
    "GPL10558_samples": 36,
    "primary_models": 2,
    "sensitivity_models": 6,
    "conditional_contrasts": [
        "GPL6884_INFLUENZA_VS_HEALTHY",
        "GPL6884_RSV_VS_HEALTHY",
        "GPL6884_INFLUENZA_VS_RSV",
        "GPL10558_RSV_VS_HEALTHY"
    ],
    "primary_method": "limma",
    "primary_covariate": "IFN220",
    "multiplicity_method": "BH",
    "FDR_threshold": 0.05,
    "original_model_reproduction_required": True,
    "self_inclusion_sensitivity_required": True,
    "analysis_specific_protocol_freeze_required": True,
    "conditional_DE_performed": False,
    "causal_IFN_independence_claim_authorized": False,
    "github_sync_verified": False,
    "block2a_final_freeze_complete": False,
    "block2b_execution_authorized": False
}

write_json(
    STAGE / "handover/"
    "BLOCK2B_HANDOVER_STATUS.json",
    handover
)

# ==================================================
# 13. Repository preflight — read only
# ==================================================

print("\n=== 13. GITHUB REPOSITORY PREFLIGHT ===")

git_commands = {
    "repository_root":
        ["git", "rev-parse", "--show-toplevel"],
    "branch":
        ["git", "branch", "--show-current"],
    "HEAD":
        ["git", "rev-parse", "HEAD"],
    "status":
        ["git", "status", "--short"],
    "remotes":
        ["git", "remote"]
}

git_report = {}

for label, command in git_commands.items():

    result = subprocess.run(
        command,
        cwd=ROOT,
        text=True,
        capture_output=True
    )

    git_report[label] = {
        "returncode": result.returncode,
        "stdout": result.stdout.strip(),
        "stderr": result.stderr.strip()
    }

    print(
        label,
        result.returncode,
        result.stdout.strip()[:4000]
    )

write_json(
    OUT / "GITHUB_PREFLIGHT.json",
    git_report
)

print("Repository changes made: 0")
print("Remote synchronization performed: False")

# ==================================================
# 14. Final source and copy integrity
# ==================================================

print("\n=== 14. FINAL INTEGRITY ===")

for item in inventory:

    assert sha(item["source"]) == item["sha256"]

    assert sha(
        item["destination"]
    ) == item["sha256"]

for row in protected.itertuples(index=False):

    assert sha(ROOT / row.path) == row.sha256

    print("PASS", row.path)

for record in manifest_records:

    directory = ROOT / record["directory"]

    assert sha(
        directory / record["manifest"]
    ) == record["sha256"]

    result = subprocess.run(
        [
            "sha256sum",
            "-c",
            record["manifest"]
        ],
        cwd=directory,
        text=True,
        capture_output=True
    )

    assert result.returncode == 0

# Preserve the consolidation producer itself.

producer = (
    OUT / "consolidate_block2a_evidence.py"
)

producer_copy = (
    STAGE / "provenance" /
    producer.name
)

shutil.copy2(producer, producer_copy)

assert sha(producer) == sha(producer_copy)

summary = {
    "task": "B2-A-08A",
    "accepted_major_tasks": 7,
    "task_directories_consolidated": len(task_specs),
    "source_manifests_verified": len(manifest_records),
    "protected_sources_verified": 4,
    "evidence_files_consolidated": len(evidence),
    "evidence_bytes_consolidated":
        int(evidence["bytes"].sum()),
    "canonical_source_authorities": len(authorities),
    "producer_files_registered": len(scripts),
    "repository_script_candidates":
        int(scripts["repository_candidate"].sum()),
    "verified_augmented_designs": 8,
    "resolved_corrections": 1,
    "confirmed_frozen_result_changes": 0,
    "limitations_registered": len(limitation_table),
    "frozen_architecture_genes": 170,
    "published_strict_overlap": 48,
    "IFN224_members": 47,
    "outside_IFN224": 123,
    "sample_scores_verified": 241,
    "scientific_claims_audited": 17,
    "Block2B_requirements": 18,
    "new_inferential_tests": 0,
    "conditional_DE_performed": False,
    "source_files_modified": 0,
    "protected_sources_modified": 0,
    "github_sync_verified": False,
    "final_freeze_complete": False,
    "block2b_execution_authorized": False,
    "status": "EVIDENCE_CONSOLIDATION_COMPLETE"
}

write_json(
    STAGE / "STAGING_SUMMARY.json",
    summary
)

write_json(
    OUT / "FINAL_SUMMARY.json",
    summary
)

# ==================================================
# 15. Staging checksum manifest
# ==================================================

print("\n=== 15. STAGING MANIFEST ===")

manifest = STAGE / "STAGING_SHA256.txt"

files = sorted(
    p for p in STAGE.rglob("*")
    if p.is_file()
    and p != manifest
)

with manifest.open("w") as f:

    for path in files:

        f.write(
            f"{sha(path)}  "
            f"{path.relative_to(STAGE)}\n"
        )

result = subprocess.run(
    ["sha256sum", "-c", manifest.name],
    cwd=STAGE,
    text=True,
    capture_output=True
)

(OUT / "STAGING_VERIFICATION.txt").write_text(
    result.stdout + result.stderr
)

assert result.returncode == 0

print("Staging manifest entries:", len(files))
print("Staging checksum verification: PASS")

print("\n=== FINAL SUMMARY ===")
print(json.dumps(summary, indent=2))

print("\nB2_A_08A=" + summary["status"])

