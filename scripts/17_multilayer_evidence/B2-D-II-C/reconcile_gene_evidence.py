from pathlib import Path
import pandas as pd
import numpy as np
import hashlib
import subprocess
import json
import re

ROOT = Path.cwd()
PREV = ROOT/"runtime_test_logs/B2-D-II-B"
OUT = ROOT/"runtime_test_logs/B2-D-II-C"

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""):
            h.update(b)
    return h.hexdigest()

def read(p):
    return pd.read_csv(
        p,sep="\t",low_memory=False
    )

print("=== 1. VERIFY CONSOLIDATED EVIDENCE ===")

subprocess.run(
    ["sha256sum","-c","OUTPUT_SHA256.txt"],
    cwd=PREV,check=True
)

registry = read(
    PREV/"HISTORICAL_EVIDENCE_AUTHORITY_REGISTRY.tsv"
)

assert len(registry)==25

for r in registry.itertuples():
    assert sha(ROOT/r.source_path)==r.sha256
    assert sha(ROOT/r.consolidated_path)==r.sha256

print("All 25 original sources: PASS")

print("\n=== 2. RECOVER FROZEN170 AUTHORITY ===")

architecture_path = (
    ROOT/"results/figure2_influenza_centered/"
    "frozen_submission_v5/tables/"
    "Figure2C_v8_replicated_170_gene_architecture.tsv"
)

arch = read(architecture_path)

assert len(arch)==170
assert arch.gene_symbol.nunique()==170

arch_hash = sha(architecture_path)

print(arch.architecture_class.value_counts())

print("\n=== 3. RECONCILE GSE155925 RESULTS ===")

candidates = []

for base in [
    ROOT/"results",
    ROOT/"logs",
    ROOT/"runtime_test_logs"
]:

    for p in base.rglob("*"):

        if not p.is_file():
            continue

        name = p.name.lower()

        if not (
            "gse155925" in name
            and (
                "summary" in name
                or "concordance" in name
                or "audit" in name
            )
            and (
                name.endswith(".tsv")
                or name.endswith(".tsv.gz")
            )
        ):
            continue

        try:
            d = read(p)
        except Exception:
            continue

        candidates.append({
            "path":str(p.relative_to(ROOT)),
            "sha256":sha(p),
            "rows":len(d),
            "columns":len(d.columns),
            "column_names":"|".join(d.columns)
        })

        if len(d)<=30:
            print("\nSOURCE:",p.relative_to(ROOT))
            print(d.to_string(index=False))

candidate_df = pd.DataFrame(candidates)

assert len(candidate_df)>0

candidate_df.to_csv(
    OUT/"GSE155925_SOURCE_RECONCILIATION.tsv",
    sep="\t",index=False
)

print("\nGSE155925 candidate files:",len(candidate_df))
print("Unique content hashes:",
      candidate_df.sha256.nunique())

print("\n=== 4. BUILD SOURCE-RESOLVED GENE EVIDENCE ===")

gene_sources = {
    "RSV_RNASEQ":
        "GSE155925_frozen170_validation_master.tsv",

    "SEASONAL_INFLUENZA":
        "SIG_four_season_frozen170_validation_master.tsv",

    "CELLULAR":
        "GSE283746_frozen170_celltype_validation_master.tsv.gz",

    "PROTEOMIC":
        "Influenza-P01_frozen84_gene_level_validation_v1.0.tsv",

    "FUNCTIONAL":
        "CRISPR_FROZEN170_DIRECTION_AWARE_CLASSIFICATION_v1.0.tsv"
}

schemas = []
coverage = []
evidence = []
unresolved = []

frozen = set(arch.gene_symbol.astype(str))

for layer,name in gene_sources.items():

    hits = list(
        (PREV/"historical_evidence").rglob(name)
    )

    assert len(hits)==1,(layer,hits)

    p = hits[0]
    d = read(p)

    print("\nLAYER:",layer)
    print("SOURCE:",p.relative_to(ROOT))
    print("SHAPE:",d.shape)

    for c in d.columns:

        s = d[c]

        schemas.append({
            "layer":layer,
            "column":c,
            "dtype":str(s.dtype),
            "nonmissing":int(s.notna().sum()),
            "unique_nonmissing":int(s.nunique()),
            "examples":" | ".join(
                s.dropna().astype(str).unique()[:3]
            )
        })

        print(
            c,
            str(s.dtype),
            "nonmissing=",s.notna().sum(),
            "examples=",
            s.dropna().astype(str).unique()[:3]
        )

    key_candidates = []

    for c in d.columns:

        if not re.search(
            r"gene|symbol",c,re.I
        ):
            continue

        values = set(
            d[c].dropna().astype(str)
        )

        overlap = len(values & frozen)

        if overlap>0:

            key_candidates.append(
                (c,overlap)
            )

    key_candidates.sort(
        key=lambda x:x[1],reverse=True
    )

    print("GENE KEY CANDIDATES:",key_candidates)

    # Prefer explicit frozen identifiers.
    preferred = [
        "frozen_gene_symbol",
        "frozen_gene",
        "frozen_symbol"
    ]

    explicit = [
        c for c in preferred
        if c in d.columns
        and any(
            x[0]==c for x in key_candidates
        )
    ]

    if explicit:
        key = explicit[0]

    elif key_candidates:

        best = key_candidates[0][1]

        tied = [
            c for c,n in key_candidates
            if n==best
        ]

        if len(tied)>1:

            equivalent = all(
                d[c].fillna("").astype(str).equals(
                    d[tied[0]].fillna("").astype(str)
                )
                for c in tied[1:]
            )

            if not equivalent:
                unresolved.append({
                    "layer":layer,
                    "reason":"Ambiguous gene key",
                    "candidates":str(tied)
                })
                continue

        key = tied[0]

    else:
        unresolved.append({
            "layer":layer,
            "reason":"No exact frozen gene key",
            "candidates":""
        })
        continue

    print("SELECTED KEY:",key)

    matched = d[
        d[key].astype(str).isin(frozen)
    ].copy()

    matched["integration_frozen_gene"] = (
        matched[key].astype(str)
    )

    matched["integration_source_row"] = (
        matched.index+1
    )

    matched["integration_layer"] = layer

    matched["integration_source_path"] = str(
        p.relative_to(ROOT)
    )

    matched["integration_source_sha256"] = sha(p)

    matched.to_csv(
        OUT/f"{layer}_SOURCE_RESOLVED_EVIDENCE.tsv",
        sep="\t",index=False
    )

    present = set(
        matched.integration_frozen_gene
    )

    coverage.append({
        "layer":layer,
        "gene_key":key,
        "source_rows":len(d),
        "matched_rows":len(matched),
        "matched_frozen_genes":len(present),
        "absent_frozen_genes":170-len(present),
        "source_sha256":sha(p),
        "coverage_is_statistical_support":False
    })

    counts = (
        matched.integration_frozen_gene
        .value_counts()
        .to_dict()
    )

    for gene in arch.gene_symbol:

        evidence.append({
            "frozen_gene_symbol":gene,
            "layer":layer,
            "source_record_count":counts.get(gene,0),
            "source_record_present":gene in present,
            "statistical_support":
                "PENDING_SOURCE_SPECIFIC_CLASSIFICATION",
            "source_sha256":sha(p)
        })

pd.DataFrame(schemas).to_csv(
    OUT/"GENE_EVIDENCE_FIELD_REGISTRY.tsv",
    sep="\t",index=False
)

pd.DataFrame(coverage).to_csv(
    OUT/"GENE_EVIDENCE_COVERAGE.tsv",
    sep="\t",index=False
)

pd.DataFrame(
    unresolved,
    columns=["layer","reason","candidates"]
).to_csv(
    OUT/"UNRESOLVED_GENE_KEYS.tsv",
    sep="\t",index=False
)

ev = pd.DataFrame(evidence)

assert len(ev)==170*len(coverage)

ev = ev.merge(
    arch[
        ["gene_symbol","architecture_class"]
    ].rename(
        columns={"gene_symbol":"frozen_gene_symbol"}
    ),
    on="frozen_gene_symbol",
    how="left",
    validate="many_to_one"
)

ev.to_csv(
    OUT/"FROZEN170_SOURCE_COVERAGE_LONG.tsv",
    sep="\t",index=False
)

print("\n=== 5. COVERAGE SUMMARY ===")
print(pd.DataFrame(coverage).to_string(index=False))

print("\n=== 6. UNRESOLVED MAPPING ===")
print(pd.DataFrame(unresolved).to_string(index=False))

print("\n=== 7. REGULATORY EVIDENCE SCHEMAS ===")

reg_fields = []

for r in registry.itertuples():

    if not r.layer.startswith("REGULATORY"):
        continue

    p = ROOT/r.consolidated_path
    d = read(p)

    print("\nSOURCE:",p.name)
    print("SHAPE:",d.shape)

    for c in d.columns:

        examples = " | ".join(
            d[c].dropna().astype(str).unique()[:3]
        )

        reg_fields.append({
            "layer":r.layer,
            "file":p.name,
            "column":c,
            "dtype":str(d[c].dtype),
            "nonmissing":int(d[c].notna().sum()),
            "examples":examples
        })

        print(c,examples)

pd.DataFrame(reg_fields).to_csv(
    OUT/"REGULATORY_EVIDENCE_FIELD_REGISTRY.tsv",
    sep="\t",index=False
)

print("\n=== 8. FINAL SOURCE INTEGRITY ===")

assert sha(architecture_path)==arch_hash

for r in registry.itertuples():

    assert sha(ROOT/r.source_path)==r.sha256
    assert sha(ROOT/r.consolidated_path)==r.sha256

print("Frozen170 and 25 historical sources: PASS")

summary = {
    "task":"B2-D-II-C",
    "historical_sources_verified":25,
    "frozen_genes":170,
    "gene_evidence_layers_requested":5,
    "gene_evidence_layers_resolved":len(coverage),
    "unresolved_gene_keys":len(unresolved),
    "gene_layer_records":len(ev),
    "gene_evidence_fields":len(schemas),
    "regulatory_evidence_fields":len(reg_fields),
    "GSE155925_candidate_files":len(candidate_df),
    "GSE155925_unique_hashes":
        int(candidate_df.sha256.nunique()),
    "GSE155925_authority_resolved":False,
    "statistical_models_repeated":0,
    "scientific_sources_modified":False,
    "new_statistical_claims_authorized":False,
    "status":"SOURCE_RESOLVED_EVIDENCE_PREPARATION_PASS"
}

(OUT/"FINAL_SUMMARY.json").write_text(
    json.dumps(summary,indent=2)+"\n"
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
print(json.dumps(summary,indent=2))
print("\nB2_D_II_C=PASS")
