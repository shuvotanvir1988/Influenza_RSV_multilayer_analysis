from pathlib import Path
from datetime import datetime, timezone
import hashlib
import subprocess
import json
import re
import pandas as pd

ROOT = Path.cwd()
LOG = ROOT / "runtime_test_logs"
OUT = LOG / "B2-B-I"

HANDOVER = LOG / "B2-A-08D"

B1 = (
    ROOT / "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

B2A = (
    ROOT / "logs/session44/B2-A-FREEZE/"
    "BLOCK2A_FINAL_FREEZE_v1.0"
)

EXPECTED_ARCHIVE_SHA = (
    "2cdf222e569245977a6a86e24d86ec3ef"
    "63df1622d24b46356e26e0ac9e8bd0c"
)

ARCHIVE = B2A.parent / (
    "BLOCK2A_FINAL_FREEZE_v1.0.tar.gz"
)

def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(
            lambda: f.read(1048576), b""
        ):
            h.update(block)
    return h.hexdigest()

def read(path):
    return pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False
    )

def load(path):
    return json.loads(path.read_text())

def save_json(path, obj):
    path.write_text(
        json.dumps(obj, indent=2) + "\n"
    )

def save_table(records, filename):
    pd.DataFrame(records).to_csv(
        OUT / filename,
        sep="\t",
        index=False
    )

def verify(directory, manifest):
    subprocess.run(
        ["sha256sum", "-c", manifest, "--quiet"],
        cwd=directory,
        check=True
    )

print("=== B2-B-I: ORIGINAL MODEL QUALIFICATION ===")
print("UTC:", datetime.now(timezone.utc).isoformat())

# --------------------------------------------------
# 1. Accepted handover and source integrity
# --------------------------------------------------

print("\n=== 1. ACCEPTED HANDOVER ===")

handover = load(HANDOVER / "FINAL_SUMMARY.json")

assert handover["status"] == "BLOCK2A_COMPLETE"
assert handover["block2a_complete"]
assert handover["formal_handover_accepted"]
assert handover["github_sync_verified"]
assert handover["block2b_protocol_preparation_authorized"]

assert sha(ARCHIVE) == EXPECTED_ARCHIVE_SHA

verify(HANDOVER, "OUTPUT_SHA256.txt")
verify(B1, "FREEZE_SHA256.txt")
verify(B2A, "FREEZE_SHA256.txt")

protected = read(
    B1 / "PROTECTED_SOURCE_SHA256.tsv"
)

assert len(protected) == 4

for row in protected.itertuples(index=False):
    assert sha(ROOT / row.path) == row.sha256

print("Accepted Block 2A handover: PASS")
print("Protected sources: 4/4 PASS")

# --------------------------------------------------
# 2. Original expression and design authorities
# --------------------------------------------------

print("\n=== 2. ORIGINAL MODEL INPUTS ===")

authority = read(
    B2A / "dependencies/"
    "SCORING_DEPENDENCY_AUTHORITY.tsv"
)

assert len(authority) == 6

canonical = authority.loc[
    authority["authority"].eq("CANONICAL")
].copy()

assert len(canonical) == 4

inputs = []

for row in authority.itertuples(index=False):

    path = ROOT / row.path

    assert path.is_file()
    assert sha(path) == row.sha256

    if row.authority != "CANONICAL":
        continue

    if row.source_role == "expression":

        df = pd.read_csv(
            path,
            sep="\t",
            compression="infer",
            nrows=3
        )

    else:

        df = pd.read_csv(
            path,
            sep="\t"
        )

    inputs.append({
        "platform": row.platform,
        "source_role": row.source_role,
        "path": row.path,
        "sha256": row.sha256,
        "columns": len(df.columns),
        "column_names": "|".join(
            map(str, df.columns)
        )
    })

    print(
        row.platform,
        row.source_role,
        df.shape,
        "PASS"
    )

    if row.source_role == "original_design":
        print(df.head(3).to_string(index=False))

save_table(
    inputs,
    "CANONICAL_ORIGINAL_MODEL_INPUTS.tsv"
)

# --------------------------------------------------
# 3. Locate original differential-expression scripts
# --------------------------------------------------

print("\n=== 3. ORIGINAL LIMMA PRODUCER DISCOVERY ===")

patterns = {
    "lmFit": r"\blmFit\s*\(",
    "contrasts.fit": r"\bcontrasts\.fit\s*\(",
    "makeContrasts": r"\bmakeContrasts\s*\(",
    "eBayes": r"\beBayes\s*\(",
    "treat": r"\btreat\s*\(",
    "topTable": r"\btopTable\s*\(",
    "duplicateCorrelation":
        r"\bduplicateCorrelation\s*\(",
    "arrayWeights": r"\barrayWeights\s*\(",
    "model.matrix": r"\bmodel\.matrix\s*\(",
    "p.adjust": r"\bp\.adjust\s*\(",
    "filtering": (
        r"filterByExpr|complete\.cases|"
        r"rowSums|is\.finite"
    ),
    "normalization": (
        r"normalizeBetweenArrays|"
        r"normalize.quantiles|neqc|voom"
    )
}

compiled = {
    key: re.compile(value, re.I)
    for key, value in patterns.items()
}

candidates = []
evidence = []

script_root = ROOT / "scripts"

assert script_root.is_dir()

for path in sorted(script_root.rglob("*")):

    if not path.is_file():
        continue

    if path.suffix.lower() not in {
        ".r", ".py", ".sh"
    }:
        continue

    if path.stat().st_size > 5_000_000:
        continue

    text = path.read_text(errors="replace")

    if not re.search(
        r"\blmFit\s*\(",
        text
    ):
        continue

    relative = str(path.relative_to(ROOT))

    calls = {
        key: len(pattern.findall(text))
        for key, pattern in compiled.items()
    }

    relevant = bool(
        re.search(
            r"GSE38900|GPL6884|GPL10558|"
            r"DS001|primary_design",
            text,
            re.I
        )
    )

    candidates.append({
        "path": relative,
        "sha256": sha(path),
        "bytes": path.stat().st_size,
        "DS001_relevant": relevant,
        "manuscript_reproducibility":
            "manuscript_reproducibility" in relative,
        **calls
    })

    lines = text.splitlines()

    if not relevant:
        continue

    for index, line in enumerate(lines):

        matches = [
            key
            for key, pattern in compiled.items()
            if pattern.search(line)
        ]

        if not matches:
            continue

        start = max(0, index - 4)
        end = min(len(lines), index + 12)

        evidence.append({
            "path": relative,
            "line": index + 1,
            "model_operation": "|".join(matches),
            "source_context": "\n".join(
                f"{j+1}: {lines[j]}"
                for j in range(start, end)
            )
        })

assert candidates, "No original limma producers found"

candidate_df = pd.DataFrame(candidates)

candidate_df.to_csv(
    OUT / "LIMMA_PRODUCER_REGISTRY.tsv",
    sep="\t",
    index=False
)

save_table(
    evidence,
    "ORIGINAL_MODEL_SOURCE_EVIDENCE.tsv"
)

relevant_df = candidate_df.loc[
    candidate_df["DS001_relevant"]
]

print("Limma script candidates:", len(candidate_df))
print("DS001-relevant candidates:", len(relevant_df))

assert len(relevant_df) > 0

print(
    relevant_df[
        [
            "path",
            "manuscript_reproducibility",
            "lmFit",
            "contrasts.fit",
            "makeContrasts",
            "eBayes",
            "topTable"
        ]
    ].to_string(index=False)
)

# --------------------------------------------------
# 4. Original DE outputs and contrast authorities
# --------------------------------------------------

print("\n=== 4. ORIGINAL DE OUTPUT INVENTORY ===")

DE = (
    ROOT / "results/DS001_GSE38900/"
    "differential_expression"
)

assert DE.is_dir()

outputs = []

for path in sorted(DE.rglob("*")):

    if not path.is_file():
        continue

    name = path.name.lower()

    if not name.endswith((
        ".tsv", ".tsv.gz", ".csv",
        ".csv.gz", ".rds", ".txt",
        ".json", ".rdata"
    )):
        continue

    record = {
        "path": str(path.relative_to(ROOT)),
        "bytes": path.stat().st_size,
        "sha256": sha(path),
        "columns": "",
        "DE_table_candidate": False
    }

    if name.endswith((
        ".tsv", ".tsv.gz",
        ".csv", ".csv.gz"
    )):

        separator = (
            "," if ".csv" in name else "\t"
        )

        df = pd.read_csv(
            path,
            sep=separator,
            compression="infer",
            nrows=3
        )

        columns = list(map(str, df.columns))

        record["columns"] = "|".join(columns)

        lower = {
            c.lower() for c in columns
        }

        record["DE_table_candidate"] = bool(
            {"logfc", "p.value"}.issubset(lower)
            or {"logfc", "adj.p.val"}.issubset(lower)
            or {"logfc", "fdr"}.issubset(lower)
        )

    outputs.append(record)

output_df = pd.DataFrame(outputs)

output_df.to_csv(
    OUT / "ORIGINAL_DE_OUTPUT_REGISTRY.tsv",
    sep="\t",
    index=False
)

de_tables = output_df.loc[
    output_df["DE_table_candidate"]
]

print("Original DE files:", len(output_df))
print("DE table candidates:", len(de_tables))

print(
    de_tables[
        ["path", "columns"]
    ].to_string(index=False)
)

print("\nDesign and contrast files:")

for row in output_df.itertuples(index=False):

    if re.search(
        r"design|contrast",
        row.path,
        re.I
    ):
        print(row.path)

# --------------------------------------------------
# 5. Frozen IFN score and augmented designs
# --------------------------------------------------

print("\n=== 5. CONDITIONAL MODEL INPUTS ===")

designs = read(
    B2A / "handover/"
    "BLOCK2B_VERIFIED_MODEL_DESIGNS.tsv"
)

assert len(designs) == 8

design_records = []

for row in designs.itertuples(index=False):

    path = ROOT / row.original_path

    assert sha(path) == row.sha256

    df = pd.read_csv(path, sep="\t")

    expected_n = (
        205 if row.platform == "GPL6884" else 36
    )

    assert len(df) == expected_n

    design_records.append({
        "platform": row.platform,
        "model": row.model,
        "path": row.original_path,
        "sha256": row.sha256,
        "samples": len(df),
        "columns": "|".join(df.columns)
    })

    print(
        row.platform,
        row.model,
        df.shape,
        "PASS"
    )

save_table(
    design_records,
    "CONDITIONAL_DESIGN_INPUT_REGISTRY.tsv"
)

# --------------------------------------------------
# 6. Software environment
# --------------------------------------------------

print("\n=== 6. R AND LIMMA ENVIRONMENT ===")

r = subprocess.run(
    [
        "Rscript",
        "--vanilla",
        "-e",
        (
            'library(limma); '
            'cat("R_VERSION=", R.version.string, "\\n", sep=""); '
            'cat("LIMMA_VERSION=", '
            'as.character(packageVersion("limma")), "\\n", sep=""); '
            'sessionInfo()'
        )
    ],
    text=True,
    capture_output=True
)

(OUT / "R_SESSION_INFO.txt").write_text(
    r.stdout + "\n" + r.stderr
)

assert r.returncode == 0, r.stderr

print(r.stdout)

# --------------------------------------------------
# 7. Draft conditional protocol
# --------------------------------------------------

print("\n=== 7. CONDITIONAL PROTOCOL PREPARATION ===")

protocol = {
    "version": "0.1",
    "status": "DRAFT_PENDING_ORIGINAL_MODEL_QUALIFICATION",
    "primary_IFN_reference_genes": 220,
    "reference_exclusion_genes": 224,
    "frozen_architecture_genes": 170,
    "outside_IFN224_genes": 123,
    "platforms": {
        "GPL6884": {
            "samples": 205,
            "contrasts": [
                "Influenza_A_acute_vs_Healthy_control",
                "RSV_acute_vs_Healthy_control",
                "Influenza_A_acute_vs_RSV_acute"
            ]
        },
        "GPL10558": {
            "samples": 36,
            "contrasts": [
                "RSV_acute_vs_Healthy_control"
            ]
        }
    },
    "primary_model": (
        "Original platform-specific model plus IFN220"
    ),
    "original_model_settings_preserved": True,
    "original_model_replay_required": True,
    "multiple_testing": {
        "method": "BH",
        "FDR_threshold": 0.05,
        "family": (
            "All eligible genes within each "
            "platform-specific contrast"
        )
    },
    "comparison_metrics": [
        "original_logFC",
        "conditional_logFC",
        "signed_effect_change",
        "absolute_effect_change",
        "direction_retention",
        "FDR_retention",
        "FDR_loss",
        "FDR_gain"
    ],
    "architecture_strata": [
        "ALL_170",
        "Shared core",
        "Influenza-amplified",
        "RSV-amplified",
        "IFN224_members",
        "Outside_IFN224"
    ],
    "sensitivity_models": [
        "IFN_alpha96",
        "IFN_gamma196",
        "IFN_PLATFORM_SPECIFIC",
        "Leave_one_reference_gene_out",
        "Eligible_sample_influence",
        "Eligible_covariate_sensitivity"
    ],
    "restrictions": [
        "No cross-platform sample pooling",
        "No biological IFN independence claim",
        "No causal interpretation",
        "No redefinition of frozen architecture",
        "No gene-specific self-inclusion model "
        "without a qualified inference procedure"
    ],
    "seed": 20261201,
    "conditional_execution_authorized": False
}

save_json(
    OUT / "CONDITIONAL_PROTOCOL_DRAFT_v0.1.json",
    protocol
)

# --------------------------------------------------
# 8. Source evidence for review
# --------------------------------------------------

print("\n=== 8. ORIGINAL MODEL SETTINGS ===")

for row in evidence:

    if (
        "manuscript_reproducibility" in row["path"]
        and re.search(
            r"lmFit|eBayes|makeContrasts|topTable|"
            r"contrasts.fit",
            row["model_operation"]
        )
    ):

        print(
            "\nFILE:", row["path"],
            "\nOPERATION:", row["model_operation"]
        )

        print(row["source_context"])

# --------------------------------------------------
# 9. Final integrity and acceptance
# --------------------------------------------------

verify(B1, "FREEZE_SHA256.txt")
verify(B2A, "FREEZE_SHA256.txt")

for row in protected.itertuples(index=False):
    assert sha(ROOT / row.path) == row.sha256

summary = {
    "task": "B2-B-I",
    "utc": datetime.now(timezone.utc).isoformat(),
    "block2a_handover_verified": True,
    "protected_sources_verified": 4,
    "canonical_original_inputs_verified": 4,
    "all_scoring_source_paths_verified": 6,
    "limma_script_candidates": len(candidate_df),
    "DS001_relevant_script_candidates": len(relevant_df),
    "original_model_source_evidence_records": len(evidence),
    "original_DE_files": len(output_df),
    "original_DE_table_candidates": len(de_tables),
    "augmented_designs_verified": 8,
    "R_limma_environment_verified": True,
    "protocol_draft_created": True,
    "protocol_frozen": False,
    "original_DE_replayed": False,
    "conditional_DE_performed": False,
    "protected_sources_modified": 0,
    "status": "ORIGINAL_MODEL_EVIDENCE_READY"
}

save_json(
    OUT / "FINAL_SUMMARY.json",
    summary
)

with (OUT / "OUTPUT_SHA256.txt").open("w") as f:

    for path in sorted(OUT.iterdir()):

        if path.is_file() and path.name not in {
            "OUTPUT_SHA256.txt",
            "EXECUTION.log"
        }:

            f.write(f"{sha(path)}  {path.name}\n")

verify(OUT, "OUTPUT_SHA256.txt")

print("\n=== FINAL SUMMARY ===")
print(json.dumps(summary, indent=2))

print("\nB2_B_I_SOURCE_QUALIFICATION=PASS")
