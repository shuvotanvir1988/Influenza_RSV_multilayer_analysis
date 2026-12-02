from pathlib import Path
from datetime import datetime, timezone
from collections import defaultdict
import hashlib
import subprocess
import json
import numpy as np
import pandas as pd

ROOT = Path.cwd()
OUT = ROOT / "runtime_test_logs/B2-A-06A"
PREV = ROOT / "runtime_test_logs/B2-A-05"

FREEZE = (
    ROOT / "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

print("=== B2-A-06A: IFN SCORING INPUT QUALIFICATION ===")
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

def verify_manifest(directory, manifest, output):

    result = subprocess.run(
        ["sha256sum", "-c", manifest],
        cwd=directory,
        capture_output=True,
        text=True
    )

    (OUT / output).write_text(
        result.stdout + result.stderr
    )

    assert result.returncode == 0, (
        f"Manifest failed: {directory}"
    )

    print("PASS", directory, manifest)

def boolean(series):

    s = series.astype(str).str.strip().str.lower()

    assert set(s.unique()) <= {
        "true", "false", "1", "0"
    }

    return s.isin(["true", "1"])

# ==================================================
# 1. Verify preceding checkpoints
# ==================================================

print("\n=== 1. PRECEDING CHECKPOINTS ===")

previous = json.loads(
    (PREV / "FINAL_SUMMARY.json").read_text()
)

assert previous["status"] == (
    "IFN_GENE_LEVEL_QUANTIFICATION_COMPLETE"
)

assert previous["architecture_IFN224_members"] == 47
assert previous["architecture_IFN220_members"] == 47
assert previous["architecture_outside_IFN224"] == 123

verify_manifest(
    PREV,
    "OUTPUT_SHA256.txt",
    "B2_A_05_MANIFEST_VERIFICATION.txt"
)

verify_manifest(
    FREEZE,
    "FREEZE_SHA256.txt",
    "BLOCK1_MANIFEST_VERIFICATION.txt"
)

protected = read(
    FREEZE / "PROTECTED_SOURCE_SHA256.tsv"
)

assert len(protected) == 4

for row in protected.itertuples(index=False):

    assert sha256(ROOT / row.path) == row.sha256
    print("PASS", row.path)

# ==================================================
# 2. Load frozen scoring evidence
# ==================================================

print("\n=== 2. FROZEN SCORING EVIDENCE ===")

inputs = {
    "IFN224":
        FREEZE / "FROZEN_ORIGINAL_IFN224_REFERENCE.tsv",

    "IFN220":
        FREEZE / "FROZEN_COMMON_IFN220_MEMBERSHIP.tsv",

    "platform_features":
        FREEZE / "FROZEN_IFN220_PLATFORM_FEATURES.tsv",

    "sample_scores":
        FREEZE / "FROZEN_IFN220_SAMPLE_SCORES.tsv",

    "model_feasibility":
        FREEZE / "FROZEN_IFN220_MODEL_FEASIBILITY.tsv",

    "sample_alignment":
        FREEZE / "evidence/B1-J-FINAL/"
        "VERIFIED_PRIMARY_SAMPLE_ALIGNMENT.tsv"
}

input_hashes = {
    key: sha256(path)
    for key, path in inputs.items()
}

ref224 = read(inputs["IFN224"])
ref220 = read(inputs["IFN220"])
features = read(inputs["platform_features"])
scores = read(inputs["sample_scores"])
feasibility = read(inputs["model_feasibility"])
alignment = read(inputs["sample_alignment"])

for name, df in [
    ("IFN224", ref224),
    ("IFN220", ref220),
    ("Features", features),
    ("Scores", scores),
    ("Feasibility", feasibility),
    ("Alignment", alignment)
]:
    print(name, df.shape)
    print("Columns:", list(df.columns))

assert len(ref224) == 224
assert len(ref220) == 220
assert len(features) == 440
assert len(scores) == 241
assert len(feasibility) == 2

assert ref220["current_entrez_id"].is_unique

assert set(ref220["current_entrez_id"]) <= set(
    ref224["current_entrez_id"]
)

alpha = boolean(ref220["IFN_ALPHA"])
gamma = boolean(ref220["IFN_GAMMA"])

assert alpha.sum() == 96
assert gamma.sum() == 196
assert (alpha & gamma).sum() == 72
assert (alpha | gamma).sum() == 220

# ==================================================
# 3. Platform-specific feature qualification
# ==================================================

print("\n=== 3. PLATFORM FEATURE QUALIFICATION ===")

platforms = {
    "GPL6884": 205,
    "GPL10558": 36
}

assert set(features["platform"]) == set(platforms)
assert set(scores["platform"]) == set(platforms)
assert set(feasibility["platform"]) == set(platforms)

reference_ids = set(
    ref220["current_entrez_id"]
)

feature_records = []

for platform, expected_n in platforms.items():

    z = features.loc[
        features["platform"].eq(platform)
    ].copy()

    assert len(z) == 220
    assert z["entrez_id"].is_unique
    assert z["probe_id"].is_unique

    assert set(z["entrez_id"]) == reference_ids

    assert z["probe_id"].str.strip().ne("").all()

    z = z.merge(
        ref220[[
            "current_entrez_id",
            "IFN_ALPHA",
            "IFN_GAMMA"
        ]],
        left_on="entrez_id",
        right_on="current_entrez_id",
        validate="one_to_one"
    )

    a = boolean(z["IFN_ALPHA"])
    g = boolean(z["IFN_GAMMA"])

    assert a.sum() == 96
    assert g.sum() == 196

    feature_records.append({
        "platform": platform,
        "expected_samples": expected_n,
        "IFN220_features": len(z),
        "unique_probes": z["probe_id"].nunique(),
        "IFN_alpha_features": int(a.sum()),
        "IFN_gamma_features": int(g.sum()),
        "alpha_gamma_shared": int((a & g).sum()),
        "status": "PASS"
    })

feature_summary = pd.DataFrame(
    feature_records
)

save(
    feature_summary,
    "PLATFORM_FEATURE_QUALIFICATION.tsv"
)

print(feature_summary.to_string(index=False))

# ==================================================
# 4. Frozen sample score qualification
# ==================================================

print("\n=== 4. SAMPLE SCORE QUALIFICATION ===")

scores["IFN220_score"] = pd.to_numeric(
    scores["IFN220_score"],
    errors="raise"
)

assert np.isfinite(
    scores["IFN220_score"]
).all()

assert not scores.duplicated([
    "platform",
    "expression_sample_id"
]).any()

assert not scores.duplicated([
    "platform",
    "canonical_sample_id"
]).any()

sample_records = []
group_records = []

for platform, expected_n in platforms.items():

    z = scores.loc[
        scores["platform"].eq(platform)
    ].copy()

    assert len(z) == expected_n

    x = z["IFN220_score"]

    sample_records.append({
        "platform": platform,
        "samples": len(z),
        "unique_expression_samples":
            z["expression_sample_id"].nunique(),
        "unique_canonical_samples":
            z["canonical_sample_id"].nunique(),
        "score_mean": x.mean(),
        "score_sd": x.std(ddof=1),
        "score_median": x.median(),
        "score_min": x.min(),
        "score_max": x.max(),
        "missing_scores": int(x.isna().sum())
    })

    for group, g in z.groupby("clinical_group"):

        xg = g["IFN220_score"]

        group_records.append({
            "platform": platform,
            "clinical_group": group,
            "samples": len(g),
            "mean_IFN220": xg.mean(),
            "median_IFN220": xg.median(),
            "sd_IFN220": xg.std(ddof=1),
            "Q1_IFN220": xg.quantile(0.25),
            "Q3_IFN220": xg.quantile(0.75),
            "min_IFN220": xg.min(),
            "max_IFN220": xg.max(),
            "source": "FROZEN_BLOCK1_SCORES"
        })

sample_summary = pd.DataFrame(sample_records)
group_summary = pd.DataFrame(group_records)

assert sample_summary["samples"].sum() == 241
assert group_summary["samples"].sum() == 241

save(
    sample_summary,
    "FROZEN_SAMPLE_SCORE_QUALIFICATION.tsv"
)

save(
    group_summary,
    "FROZEN_CLINICAL_GROUP_SCORE_SUMMARY.tsv"
)

print(sample_summary.round(8).to_string(index=False))

print("\nClinical group summaries:")
print(group_summary.round(6).to_string(index=False))

# ==================================================
# 5. Verify sample alignment
# ==================================================

print("\n=== 5. SAMPLE ALIGNMENT ===")

required = {
    "platform_id",
    "expression_sample_id",
    "canonical_sample_id",
    "expression_column_position",
    "design_row"
}

assert required <= set(alignment.columns)

aligned = scores.merge(
    alignment,
    left_on=[
        "platform",
        "expression_sample_id",
        "canonical_sample_id"
    ],
    right_on=[
        "platform_id",
        "expression_sample_id",
        "canonical_sample_id"
    ],
    how="left",
    validate="one_to_one",
    indicator=True
)

assert len(aligned) == 241
assert aligned["_merge"].eq("both").all()

for platform, expected_n in platforms.items():

    z = aligned.loc[
        aligned["platform"].eq(platform)
    ]

    assert len(z) == expected_n

    assert z[
        "expression_column_position"
    ].is_unique

    assert z["design_row"].is_unique

    print(
        platform,
        "verified aligned samples:",
        len(z)
    )

save(
    aligned.drop(columns="_merge"),
    "VERIFIED_IFN220_SAMPLE_ALIGNMENT.tsv"
)

# ==================================================
# 6. Review frozen model feasibility
# ==================================================

print("\n=== 6. FROZEN MODEL FEASIBILITY ===")

print(feasibility.to_string(index=False))

expected_rank = {
    "GPL6884": 8,
    "GPL10558": 3
}

targets = {}

for row in feasibility.itertuples(index=False):

    platform = row.platform

    assert int(row.samples) == platforms[platform]
    assert int(row.reference_genes) == 220

    assert int(row.augmented_rank) == (
        expected_rank[platform]
    )

    assert int(row.augmented_coefficients) == (
        expected_rank[platform]
    )

    assert np.isfinite(float(row.ifn_vif))

    assert float(
        row.correlation_with_platform_specific_score
    ) > 0.99

    targets[(platform, "expression")] = (
        row.expression_sha256
    )

    targets[(platform, "original_design")] = (
        row.original_design_sha256
    )

assert len(set(targets.values())) == 4

# ==================================================
# 7. Recover exact expression and design sources
# ==================================================

print("\n=== 7. EXACT SOURCE RECOVERY ===")

print("Target SHA256 values:")

for key, digest in targets.items():
    print(key, digest)

# Prioritize files in project data and result directories.
# Do not scan Git objects, archives, or unrelated environments.

search_roots = [
    ROOT / "data",
    ROOT / "results",
    ROOT / "logs/session44",
    ROOT / "logs/session43"
]

extensions = {
    ".tsv", ".csv", ".txt", ".gz",
    ".rds", ".rdata", ".parquet"
}

candidates = set()

for directory in search_roots:

    if not directory.is_dir():
        continue

    for path in directory.rglob("*"):

        if not path.is_file():
            continue

        if path.suffix.lower() not in extensions:
            continue

        name = str(path.relative_to(ROOT)).lower()

        if any(token in name for token in [
            "expression",
            "design",
            "normalized",
            "normalised",
            "expr",
            "matrix"
        ]):
            candidates.add(path)

candidates = sorted(candidates)

print("Candidate files:", len(candidates))

digest_to_targets = defaultdict(list)

for key, digest in targets.items():
    digest_to_targets[digest].append(key)

matches = defaultdict(list)
inventory = []

for i, path in enumerate(candidates, start=1):

    digest = sha256(path)

    matched = digest in digest_to_targets

    inventory.append({
        "path": str(path.relative_to(ROOT)),
        "bytes": path.stat().st_size,
        "sha256": digest,
        "matches_frozen_source": matched
    })

    if matched:

        for key in digest_to_targets[digest]:

            matches[key].append(path)

            print(
                "EXACT MATCH",
                key,
                path.relative_to(ROOT)
            )

    if i % 100 == 0:
        print(
            "Hashed",
            i,
            "of",
            len(candidates)
        )

save(
    pd.DataFrame(inventory),
    "SCORING_SOURCE_CANDIDATE_INVENTORY.tsv"
)

source_records = []

for key, digest in targets.items():

    platform, role = key
    paths = sorted(matches[key])

    if not paths:

        source_records.append({
            "platform": platform,
            "source_role": role,
            "path": "",
            "expected_sha256": digest,
            "exact_match": False,
            "identical_copies": 0
        })

    else:

        for path in paths:

            source_records.append({
                "platform": platform,
                "source_role": role,
                "path": str(path.relative_to(ROOT)),
                "expected_sha256": digest,
                "exact_match": True,
                "identical_copies": len(paths)
            })

source_registry = pd.DataFrame(source_records)

save(
    source_registry,
    "EXACT_SCORING_SOURCE_REGISTRY.tsv"
)

print(source_registry.to_string(index=False))

recovered = sum(
    bool(matches[key])
    for key in targets
)

print("Recovered source roles:", recovered, "/ 4")

# ==================================================
# 8. Source schema inspection
# ==================================================

print("\n=== 8. SOURCE SCHEMA INSPECTION ===")

schema_records = []

for key, paths in matches.items():

    platform, role = key

    for path in sorted(paths):

        assert sha256(path) == targets[key]

        record = {
            "platform": platform,
            "source_role": role,
            "path": str(path.relative_to(ROOT)),
            "bytes": path.stat().st_size,
            "suffix": path.suffix,
            "sha256_verified": True
        }

        if path.suffix.lower() in {
            ".tsv", ".csv", ".txt", ".gz"
        }:

            try:

                separator = (
                    ","
                    if ".csv" in path.name.lower()
                    else "\t"
                )

                preview = pd.read_csv(
                    path,
                    sep=separator,
                    nrows=3,
                    dtype=str
                )

                record["preview_columns"] = len(
                    preview.columns
                )

                record["first_columns"] = json.dumps(
                    list(preview.columns[:10])
                )

                record["preview_status"] = "READABLE"

                print("\nSOURCE:", path.relative_to(ROOT))
                print("Columns:", len(preview.columns))
                print(
                    preview.iloc[:, :6].to_string(
                        index=False
                    )
                )

            except Exception as exc:

                record["preview_status"] = (
                    "FORMAT_REVIEW_REQUIRED"
                )

                record["preview_error"] = str(exc)

        else:

            record["preview_status"] = (
                "NATIVE_FORMAT_READER_REQUIRED"
            )

        schema_records.append(record)

save(
    pd.DataFrame(schema_records),
    "EXACT_SOURCE_SCHEMA_INSPECTION.tsv"
)

# ==================================================
# 9. Final integrity verification
# ==================================================

print("\n=== 9. FINAL INTEGRITY ===")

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
            "sha256": digest
        }
        for key, digest in input_hashes.items()
    ]),
    "INPUT_SHA256.tsv"
)

report = {
    "task": "B2-A-06A",

    "preceding_manifest_verified": True,
    "block1_manifest_verified": True,
    "protected_sources_verified": 4,

    "IFN224_reference_genes": 224,
    "IFN220_reference_genes": 220,
    "IFN_alpha_common_genes": 96,
    "IFN_gamma_common_genes": 196,
    "IFN_alpha_gamma_shared": 72,

    "platform_feature_records": len(features),
    "frozen_sample_scores_verified": len(scores),
    "sample_alignment_verified": len(aligned),

    "GPL6884_samples": 205,
    "GPL10558_samples": 36,

    "frozen_model_feasibility_verified": True,
    "candidate_source_files_hashed": len(candidates),
    "required_exact_source_roles": 4,
    "exact_source_roles_recovered": recovered,

    "sample_scores_reconstructed": False,
    "new_IFN_alpha_scores_calculated": False,
    "new_IFN_gamma_scores_calculated": False,
    "conditional_DE_performed": False,
    "new_inferential_tests": 0,

    "protected_sources_modified": 0,
    "frozen_membership_modified": False,

    "status": (
        "IFN_SCORING_INPUTS_QUALIFIED"
        if recovered == 4
        else "EXACT_SOURCE_RECOVERY_REQUIRED"
    )
}

(OUT / "FINAL_SUMMARY.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

manifest_files = sorted(
    list(OUT.glob("*.tsv"))
    + list(OUT.glob("*_VERIFICATION.txt"))
    + [
        OUT / "FINAL_SUMMARY.json",
        OUT / "qualify_ifn_scoring_inputs.py"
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

print("\nB2_A_06A=" + report["status"])

