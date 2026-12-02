from pathlib import Path
from collections import Counter
import hashlib
import json
import subprocess
import pandas as pd
import re

ROOT = Path.cwd()
OUT = ROOT/"runtime_test_logs/B2-D-I"
BASE = ROOT/"logs/session44"

OUT.mkdir(parents=True,exist_ok=True)

FREEZES = {
    "BLOCK1":BASE/(
        "B1-FREEZE/"
        "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
    ),
    "BLOCK2A":BASE/(
        "B2-A-FREEZE/"
        "BLOCK2A_FINAL_FREEZE_v1.0"
    ),
    "BLOCK2B":BASE/(
        "B2-B-FREEZE/"
        "BLOCK2B_FINAL_FREEZE_v1.0"
    ),
    "BLOCK2C":BASE/(
        "B2-C-FREEZE/"
        "BLOCK2C_FINAL_FREEZE_v1.0"
    )
}

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(
            lambda:f.read(1048576),b""
        ):
            h.update(block)
    return h.hexdigest()

def read(p):
    return pd.read_csv(
        p,sep="\t",low_memory=False
    )

def save(rows,name):
    pd.DataFrame(rows).to_csv(
        OUT/name,sep="\t",index=False
    )

def rel(p):
    return str(p.relative_to(ROOT))

print("=== 1. CANONICAL FREEZE VERIFICATION ===")

freeze_records = []

for name,p in FREEZES.items():

    manifest = p/"FREEZE_SHA256.txt"

    assert manifest.is_file(),manifest

    subprocess.run(
        ["sha256sum","-c",manifest.name],
        cwd=p,
        stdout=subprocess.DEVNULL,
        check=True
    )

    summary = json.loads(
        (p/"FINAL_SUMMARY.json").read_text()
    )

    archive = p.parent/(p.name+".tar.gz")

    checksum_file = p.parent/"ARCHIVE_SHA256.txt"

    if archive.is_file():

        assert checksum_file.is_file(),checksum_file

        expected = checksum_file.read_text().split()[0]
        actual = sha(archive)

        assert actual==expected,archive

        archive_status = "VERIFIED"

    elif name=="BLOCK1":

        # Block 1 directory manifest was verified above.
        # Do not invent or require an unconfirmed archive.

        actual = ""
        archive_status = "DIRECTORY_MANIFEST_ONLY"

        print(
            "BLOCK1: directory manifest verified;",
            "expected archive not found"
        )

        print("Block 1 parent directory contents:")

        for item in sorted(p.parent.iterdir()):
            print(" ",item.name)

    else:

        raise FileNotFoundError(archive)

    freeze_records.append({
        "block":name,
        "freeze_path":rel(p),
        "archive_path":rel(archive) if archive.is_file() else "",
        "archive_sha256":actual,
        "archive_verification":archive_status,
        "manifest_entries":len(
            manifest.read_text().splitlines()
        ),
        "reported_status":summary.get(
            "status","NOT_SPECIFIED"
        ),
        "integrity":"PASS"
    })

    print(
        name,
        "PASS",
        summary.get("status","")
    )

save(
    freeze_records,
    "CANONICAL_FREEZE_REGISTRY.tsv"
)

print("\n=== 2. PROTECTED DISCOVERY SOURCES ===")

protected = read(
    FREEZES["BLOCK1"]/
    "PROTECTED_SOURCE_SHA256.tsv"
)

assert len(protected)==4

for r in protected.itertuples():
    p = ROOT/r.path
    assert sha(p)==r.sha256,p

protected.to_csv(
    OUT/"PROTECTED_DISCOVERY_SOURCES.tsv",
    sep="\t",index=False
)

print("Protected sources: 4/4 PASS")

architecture = ROOT/(
    "results/figure2_influenza_centered/"
    "frozen_submission_v5/tables/"
    "Figure2C_v8_replicated_170_gene_architecture.tsv"
)

a = read(architecture)

assert len(a)==170
assert a["gene_symbol"].nunique()==170

print(
    a["architecture_class"]
    .value_counts()
    .to_string()
)

a.to_csv(
    OUT/"PROTECTED_FROZEN170_ARCHITECTURE.tsv",
    sep="\t",index=False
)

print("\n=== 3. RECOVER FROZEN ANALYTICAL AUTHORITIES ===")

targets = {
    "B2A_GENE_REGISTRY":(
        "BLOCK2A",
        "FROZEN170_IFN_GENE_LEVEL_REGISTRY.tsv"
    ),
    "B2A_CLAIMS":(
        "BLOCK2A",
        "MANUSCRIPT_CLAIM_AUTHORIZATION_REGISTRY.tsv"
    ),
    "B2B_CONDITIONAL":(
        "BLOCK2B",
        "FROZEN170_CONDITIONAL_COMPARISON.tsv"
    ),
    "B2B_JOINT_RETENTION":(
        "BLOCK2B",
        "JOINT_ARCHITECTURE_RETENTION.tsv"
    ),
    "B2B_IFN_ROBUSTNESS":(
        "BLOCK2B",
        "INTEGRATED_IFN_ROBUSTNESS.tsv"
    ),
    "B2B_SAMPLE_INFLUENCE":(
        "BLOCK2B",
        "FROZEN170_LOSO_STABILITY.tsv"
    ),
    "B2B_PRIORITY_CANDIDATES":(
        "BLOCK2B",
        "FINAL_INTEGRATED_CANDIDATES.tsv"
    ),
    "B2B_FOCUSED_GENES":(
        "BLOCK2B",
        "FINAL_FOCUSED_GENE_EVIDENCE.tsv"
    ),
    "B2C_EXTERNAL_VALIDATION":(
        "BLOCK2C",
        "FROZEN170_EXTERNAL_VALIDATION.tsv"
    ),
    "B2C_EXTERNAL_SUMMARY":(
        "BLOCK2C",
        "EXTERNAL_VALIDATION_SUMMARY.tsv"
    ),
    "B2C_PRIORITY_VALIDATION":(
        "BLOCK2C",
        "STRICT10_EXTERNAL_VALIDATION.tsv"
    ),
    "B2C_CLAIMS":(
        "BLOCK2C",
        "MANUSCRIPT_CLAIM_AUTHORIZATION_REGISTRY.tsv"
    )
}

authorities = []

for role,(block,name) in targets.items():

    hits = sorted(
        FREEZES[block].rglob(name)
    )

    assert hits,(role,name)

    hashes = {
        sha(p) for p in hits
    }

    if len(hashes)>1:

        for p in hits:
            authorities.append({
                "role":role,
                "block":block,
                "path":rel(p),
                "sha256":sha(p),
                "rows":len(read(p)),
                "authority_status":
                    "MULTIPLE_NONIDENTICAL_CANDIDATES"
            })

        print(role,"REVIEW REQUIRED")
        continue

    p = hits[0]
    d = read(p)

    authorities.append({
        "role":role,
        "block":block,
        "path":rel(p),
        "sha256":sha(p),
        "rows":len(d),
        "authority_status":"VERIFIED",
        "identical_copies":len(hits)
    })

    print(
        role,
        "rows=",len(d),
        "PASS"
    )

save(
    authorities,
    "FROZEN_ANALYTICAL_AUTHORITY_REGISTRY.tsv"
)

print("\n=== 4. EXISTING VALIDATION EVIDENCE INVENTORY ===")

patterns = {
    "INDEPENDENT_RNASEQ":
        r"gse155925|rna.?seq.*valid|valid.*rna.?seq",
    "SEASONAL_INFLUENZA":
        r"seasonal|seasonality|season.*influenza",
    "CELLULAR_EVIDENCE":
        r"cellular|cell.?type|mcp.?counter|deconvol",
    "PROTEOMIC_EVIDENCE":
        r"proteom|plasma.?protein|protein.?valid|olink",
    "FUNCTIONAL_SCREEN":
        r"crispr|functional.?screen|host.?factor|dependency",
    "REGULATORY_EVIDENCE":
        r"collectri|regulon|transcription.?factor|"
        r"regulatory|tf.?activity|tf.?prior"
}

extensions = {
    ".tsv",".csv",".json",".txt",
    ".xlsx",".rds",".parquet",".gz"
}

roots = [
    ROOT/"results",
    ROOT/"docs",
    ROOT/"logs",
    ROOT/"data/processed"
]

inventory = []

for base in roots:

    if not base.exists():
        continue

    for p in base.rglob("*"):

        if not p.is_file():
            continue

        if p.suffix.lower() not in extensions:
            continue

        path = rel(p)
        lower = path.lower()

        if any(
            x in lower for x in [
                "/.git/",
                "/__pycache__/",
                "github_release_checkout/",
                "github_remote_verification/"
            ]
        ):
            continue

        categories = [
            category
            for category,pattern in patterns.items()
            if re.search(pattern,lower)
        ]

        if not categories:
            continue

        frozen = bool(
            re.search(
                r"freeze|frozen|canonical|submission",
                lower
            )
        )

        for category in categories:

            inventory.append({
                "category":category,
                "path":path,
                "filename":p.name,
                "bytes":p.stat().st_size,
                "frozen_path_indicator":frozen
            })

inv = pd.DataFrame(inventory)

assert len(inv)>0

inv = inv.drop_duplicates(
    ["category","path"]
)

inv.to_csv(
    OUT/"EXISTING_EVIDENCE_INVENTORY.tsv",
    sep="\t",index=False
)

print(
    inv.groupby("category")
    .size()
    .to_string()
)

print("\n=== 5. PRIORITIZE EXISTING EVIDENCE TABLES ===")

priority = inv.loc[
    inv["frozen_path_indicator"]
    & inv["filename"].str.contains(
        r"summary|validation|concordance|overlap|"
        r"evidence|audit|master|registry|signature|"
        r"correlation|enrichment|score|figure8",
        case=False,regex=True
    )
].copy()

priority = priority.sort_values(
    ["category","path"]
)

priority.to_csv(
    OUT/"PRIORITY_EVIDENCE_CANDIDATES.tsv",
    sep="\t",index=False
)

print("Priority evidence candidates:",len(priority))

print("\n=== 6. INSPECT PRIORITY TABLE SCHEMAS ===")

schemas = []

for r in priority.itertuples():

    p = ROOT/r.path

    if p.suffix.lower() not in {
        ".tsv",".csv"
    }:
        continue

    try:
        sep = "\t" if p.suffix==".tsv" else ","

        d = pd.read_csv(
            p,sep=sep,nrows=3
        )

        schemas.append({
            "category":r.category,
            "path":r.path,
            "columns":len(d.columns),
            "column_names":" | ".join(
                map(str,d.columns)
            ),
            "sha256":sha(p),
            "status":"READABLE"
        })

    except Exception as e:

        schemas.append({
            "category":r.category,
            "path":r.path,
            "status":"REVIEW_REQUIRED",
            "reason":str(e)
        })

save(
    schemas,
    "PRIORITY_EVIDENCE_SCHEMAS.tsv"
)

print("Inspected table schemas:",len(schemas))

print("\n=== 7. RECOVER MODULE PROTOCOL ===")

protocol = (
    FREEZES["BLOCK1"]/
    "STATISTICAL_PROTOCOL_v1.0.json"
)

assert protocol.is_file()

protocol_data = json.loads(
    protocol.read_text()
)

(OUT/"FROZEN_STATISTICAL_PROTOCOL.json").write_text(
    json.dumps(protocol_data,indent=2)+"\n"
)

print(json.dumps(protocol_data,indent=2))

print("\n=== 8. STRICT OUTSIDE-IFN224 SUBSET ===")

verified = [
    r for r in authorities
    if r["role"]=="B2A_GENE_REGISTRY"
    and r["authority_status"]=="VERIFIED"
]

assert len(verified)==1

g = read(ROOT/verified[0]["path"])

def boolean(s):
    x = s.astype(str).str.strip().str.lower()
    assert x.isin(
        ["true","false","1","0","1.0","0.0"]
    ).all()
    return x.isin(["true","1","1.0"])

outside = ~boolean(g["IFN224_member"])
strict = boolean(g["common_background_eligible"])

assert outside.sum()==123
assert strict.sum()==165

strict_outside = g.loc[
    outside & strict
].copy()

assert len(strict_outside)==118

strict_outside.to_csv(
    OUT/"STRICT118_OUTSIDE_IFN224_MEMBERSHIP.tsv",
    sep="\t",index=False
)

print("Full outside-reference subset: 123")
print("Strict outside-reference subset: 118")

print("\n=== 9. EXTERNAL VALIDATION SENSITIVITY ===")

verified = [
    r for r in authorities
    if r["role"]=="B2C_EXTERNAL_VALIDATION"
    and r["authority_status"]=="VERIFIED"
]

assert len(verified)==1

v = read(ROOT/verified[0]["path"])

assert len(v)==2720

strict_v = v.loc[
    v["frozen_gene_symbol"].isin(
        strict_outside["frozen_gene_symbol"]
    )
].copy()

assert len(strict_v)==118*16

strict_v.to_csv(
    OUT/"STRICT118_EXTERNAL_VALIDATION.tsv",
    sep="\t",index=False
)

records = []

for key,d in strict_v.groupby(
    ["dataset","study","model"]
):

    measurable = boolean(d["measurable"])
    evaluable = boolean(d["direction_evaluable"])
    concordant = boolean(d["direction_concordant"])

    fdr = pd.to_numeric(
        d["adj.P.Val"],errors="coerce"
    )

    significant = measurable & fdr.lt(0.05)

    records.append({
        "dataset":key[0],
        "study":key[1],
        "model":key[2],
        "reference_genes":118,
        "measurable":int(measurable.sum()),
        "direction_evaluable":int(evaluable.sum()),
        "direction_concordant":int(
            (evaluable & concordant).sum()
        ),
        "external_FDR05":int(significant.sum()),
        "significant_concordant":int(
            (significant & evaluable & concordant).sum()
        )
    })

strict_summary = pd.DataFrame(records)

assert len(strict_summary)==16

strict_summary.to_csv(
    OUT/"STRICT118_EXTERNAL_VALIDATION_SUMMARY.tsv",
    sep="\t",index=False
)

print(strict_summary.to_string(index=False))

print("\n=== 10. FINAL INTEGRITY CHECK ===")

for r in protected.itertuples():
    assert sha(ROOT/r.path)==r.sha256

summary = {
    "task":"B2-D-I",
    "canonical_freezes_verified":4,
    "protected_sources_verified":4,
    "frozen170_genes":170,
    "frozen_authority_roles":len(targets),
    "verified_authority_roles":len({
        r["role"] for r in authorities
        if r["authority_status"]=="VERIFIED"
    }),
    "unresolved_authority_roles":sorted({
        r["role"] for r in authorities
        if r["authority_status"]!="VERIFIED"
    }),
    "existing_evidence_inventory_records":len(inv),
    "priority_evidence_candidates":len(priority),
    "inspected_table_schemas":len(schemas),
    "strict_outside_reference_genes":118,
    "strict_external_validation_records":len(strict_v),
    "strict_external_validation_models":16,
    "statistical_models_repeated":0,
    "frozen170_modified":False,
    "GSE157240_confirmatory_claim":False,
    "biological_IFN_independence_claim":False,
    "status":"B2_D_I_INVENTORY_PASS"
}

(OUT/"FINAL_SUMMARY.json").write_text(
    json.dumps(summary,indent=2)+"\n"
)

print("\n=== FINAL SUMMARY ===")
print(json.dumps(summary,indent=2))

print("\nB2_D_I=PASS")
