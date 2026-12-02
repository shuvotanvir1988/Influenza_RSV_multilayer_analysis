from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import spearmanr
import hashlib
import subprocess
import json
import re

ROOT = Path.cwd()
PREV = ROOT/"runtime_test_logs/B2-D-II-D"
OUT = ROOT/"runtime_test_logs/B2-D-II-E"

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""):
            h.update(b)
    return h.hexdigest()

def read(p):
    return pd.read_csv(p,sep="\t",low_memory=False)

def save(d,name):
    d.to_csv(OUT/name,sep="\t",index=False)

print("=== 1. VERIFY PRECEDING EVIDENCE ===")

subprocess.run(
    ["sha256sum","-c","OUTPUT_SHA256.txt"],
    cwd=PREV,check=True
)

print("\n=== 2. RECONSTRUCT RNA-SEQ CONCORDANCE ===")

d = read(
    PREV/"GSE155925_HISTORICAL_MODEL_AUDIT.tsv"
)

assert len(d)==159
assert d.gene_symbol.nunique()==159

reference = "microarray_RSV_GPL6884_logFC"

effects = [
    "RNAseq_adjusted_log2FC",
    "RNAseq_unadjusted_VST_mean_difference",
    "RNAseq_unadjusted_VST_median_difference"
]

rows = []

for effect in effects:

    for ref in [
        reference,
        "microarray_RSV_GPL10558_logFC"
    ]:

        x = d[[ref,effect]].dropna()

        assert np.isfinite(x.to_numpy()).all()

        n = len(x)

        same = (
            np.sign(x[ref]) ==
            np.sign(x[effect])
        )

        rho,p = spearmanr(x[ref],x[effect])

        rows.append({
            "RNAseq_effect":effect,
            "microarray_reference":ref,
            "evaluable":n,
            "direction_concordant":int(same.sum()),
            "concordance_fraction":float(same.mean()),
            "spearman_rho":rho,
            "spearman_p":p,
            "matches_historical_59":int(same.sum())==59,
            "matches_historical_rho":
                abs(rho-0.281)<0.001,
            "matches_historical_p":
                abs(p-0.000329)<0.000005
        })

comparison = pd.DataFrame(rows)

save(
    comparison,
    "GSE155925_RECONSTRUCTED_CONCORDANCE.tsv"
)

print(comparison.to_string(index=False))

print("\n=== 3. INSPECT HISTORICAL DIRECTION FLAGS ===")

for c in [
    "raw_direction_matches_microarray",
    "adjusted_direction_matches_microarray"
]:

    print(c)
    print(d[c].value_counts(dropna=False))

print("\n=== 4. RECOVER MANUSCRIPT MODEL AUTHORITY ===")

for name in [
    "GSE155925_FROZEN_PRODUCER_EVIDENCE.tsv",
    "GSE155925_PRODUCER_SOURCE_EVIDENCE.tsv"
]:

    p = PREV/name

    if p.stat().st_size <= 1:
        continue

    x = read(p)

    print("\nSOURCE:",name)

    mask = x.source_text.str.contains(
        r"read_csv|read\.table|read\.delim|"
        r"readRDS|M3_full|M0_unadjusted|"
        r"DESeq|Figure7|figure7|"
        r"37\.11|0\.281|raw_vs_adjusted|"
        r"validation_master|validation_summary",
        case=False,regex=True,na=False
    )

    selected = x.loc[mask]

    print(selected.to_string(index=False))

    save(
        selected,
        name.replace(".tsv","_TARGETED.tsv")
    )

print("\n=== 5. IDENTIFY MODEL-SPECIFIC DE TABLES ===")

registry = read(
    PREV/"GSE155925_MODEL_FILE_REGISTRY.tsv"
)

selected = registry[
    registry.path.str.contains(
        r"model_sensitivity|full_DE|"
        r"DESeq2|unadjusted|adjusted|"
        r"M0_|M1_|M2_|M3_",
        case=False,regex=True,na=False
    )
].copy()

print(selected.to_string(index=False))

save(
    selected,
    "GSE155925_MODEL_AUTHORITY_CANDIDATES.tsv"
)

print("\n=== 6. FUNCTIONAL AND REGULATORY INPUT INVENTORY ===")

roots = [
    ROOT/"results",
    ROOT/"data",
    ROOT/"scripts",
    ROOT/"logs/session44"
]

patterns = {
    "FUNCTIONAL_SCREEN":
        r"crispr|mageck|iav_p01|rsv_p01|rsv_p02",
    "REGULATORY_NETWORK":
        r"collectri|regulon|regulatory_network|"
        r"tf_target|tf_activity",
    "CLINICAL_BACKGROUND":
        r"clinical_background|screen_background|"
        r"functional_screen_membership",
    "FROZEN_REGULATORY_DRIVERS":
        r"frozen37|frozen13|pathogen_biased"
}

records = []

for base in roots:

    if not base.exists():
        continue

    for p in sorted(base.rglob("*")):

        if not p.is_file():
            continue

        if p.suffix.lower() not in {
            ".tsv",".gz",".csv",".txt",".rds",
            ".parquet",".xlsx",".py",".r",
            ".json",".gmt",".zip"
        }:
            continue

        rel = str(p.relative_to(ROOT))

        matches = [
            role for role,pattern in patterns.items()
            if re.search(pattern,rel,re.I)
        ]

        if not matches:
            continue

        columns = ""
        preview_error = ""

        try:

            if p.name.endswith((".tsv",".tsv.gz")):

                columns = "|".join(
                    pd.read_csv(
                        p,sep="\t",nrows=3
                    ).columns.astype(str)
                )

            elif p.name.endswith((".csv",".csv.gz")):

                columns = "|".join(
                    pd.read_csv(
                        p,nrows=3
                    ).columns.astype(str)
                )

        except Exception as e:
            preview_error = str(e)

        records.append({
            "path":rel,
            "roles":"|".join(matches),
            "bytes":p.stat().st_size,
            "columns":columns,
            "preview_error":preview_error
        })

inventory = pd.DataFrame(records)

assert len(inventory)>0

save(
    inventory,
    "FUNCTIONAL_REGULATORY_INPUT_INVENTORY.tsv"
)

for role in patterns:

    x = inventory[
        inventory.roles.str.contains(
            role,regex=False
        )
    ]

    print("\nROLE:",role)
    print("Candidate files:",len(x))

    preferred = x[
        x.path.str.contains(
            r"genomewide|genome_wide|collectri|"
            r"background|membership|"
            r"driver_target|frozen37|"
            r"rank_enrichment|primary_screen",
            case=False,regex=True
        )
    ]

    print(
        preferred[
            ["path","bytes","columns"]
        ].head(60).to_string(index=False)
    )

print("\n=== 7. FROZEN STATISTICAL PROTOCOL ===")

protocol = (
    ROOT/"logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0/"
    "STATISTICAL_PROTOCOL_v1.0.json"
)

assert protocol.is_file()

print(protocol.read_text())

print("\n=== 8. FINAL INTEGRITY ===")

subprocess.run(
    ["sha256sum","-c","OUTPUT_SHA256.txt"],
    cwd=PREV,check=True
)

matches = comparison[
    comparison.matches_historical_59 &
    comparison.matches_historical_rho &
    comparison.matches_historical_p
]

final = {
    "task":"B2-D-II-E",
    "RNAseq_concordance_comparisons":len(comparison),
    "historical_numeric_match_count":len(matches),
    "RNAseq_model_authority_candidates":len(selected),
    "functional_regulatory_candidate_files":
        len(inventory),
    "frozen_protocol_sha256":sha(protocol),
    "RNAseq_authority_resolved":False,
    "statistical_models_repeated":0,
    "scientific_sources_modified":False,
    "new_statistical_claims_authorized":False,
    "status":"AUTHORITY_AND_INPUT_QUALIFICATION_PASS"
}

(OUT/"FINAL_SUMMARY.json").write_text(
    json.dumps(final,indent=2)+"\n"
)

files = sorted(
    p for p in OUT.iterdir()
    if p.is_file()
    and p.name not in {
        "EXECUTION.log",
        "OUTPUT_SHA256.txt"
    }
)

(OUT/"OUTPUT_SHA256.txt").write_text(
    "".join(
        f"{sha(p)}  {p.name}\n"
        for p in files
    )
)

print("\n=== FINAL SUMMARY ===")
print(json.dumps(final,indent=2))
print("\nB2_D_II_E=PASS")
