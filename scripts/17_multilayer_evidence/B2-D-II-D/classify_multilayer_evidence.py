from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import spearmanr
import hashlib
import subprocess
import tarfile
import json
import re

ROOT = Path.cwd()
PREV = ROOT/"runtime_test_logs/B2-D-II-C"
HIST = ROOT/"runtime_test_logs/B2-D-II-B"
OUT = ROOT/"runtime_test_logs/B2-D-II-D"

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

def boolean(x):
    if pd.isna(x):
        return False
    if isinstance(x,(bool,np.bool_)):
        return bool(x)
    s = str(x).strip().lower()
    assert s in {"true","false","1","0","1.0","0.0"},x
    return s in {"true","1","1.0"}

def classify(effect,q,concordant):
    if pd.isna(effect) or pd.isna(q):
        return "UNAVAILABLE"
    assert np.isfinite(effect)
    assert 0 <= q <= 1
    if effect == 0:
        return "ZERO_EFFECT"
    if boolean(concordant):
        return (
            "CONCORDANT_FDR"
            if q < 0.05
            else "CONCORDANT_NONSIGNIFICANT"
        )
    return (
        "DISCORDANT_FDR"
        if q < 0.05
        else "DISCORDANT_NONSIGNIFICANT"
    )

print("=== 1. VERIFY INPUT AUTHORITY ===")

for base in [PREV,HIST]:
    subprocess.run(
        ["sha256sum","-c","OUTPUT_SHA256.txt"],
        cwd=base,check=True
    )

registry = read(
    HIST/"HISTORICAL_EVIDENCE_AUTHORITY_REGISTRY.tsv"
)

assert len(registry)==25

for r in registry.itertuples():
    assert sha(ROOT/r.source_path)==r.sha256
    assert sha(ROOT/r.consolidated_path)==r.sha256

arch_path = (
    ROOT/"results/figure2_influenza_centered/"
    "frozen_submission_v5/tables/"
    "Figure2C_v8_replicated_170_gene_architecture.tsv"
)

arch = read(arch_path)
arch_hash = sha(arch_path)

assert len(arch)==170
assert arch.gene_symbol.nunique()==170

genes = set(arch.gene_symbol)

print("\n=== 2. GSE155925 RAW VS ADJUSTED AUDIT ===")

audit_path = (
    HIST/"historical_evidence/INDEPENDENT_RNASEQ/"
    "GSE155925_frozen170_raw_vs_adjusted_audit.tsv"
)

audit = read(audit_path)

print("Audit shape:",audit.shape)
print("Audit columns:",audit.columns.tolist())

if len(audit)<=30:
    print(audit.to_string(index=False))
else:
    print(audit.head(8).to_string(index=False))

save(audit,"GSE155925_HISTORICAL_MODEL_AUDIT.tsv")

print("\n=== 3. RECOVER MODEL OUTPUTS AND PRODUCERS ===")

model_files = []
producer_hits = []

base = ROOT/"results/rnaseq_validation"

for p in sorted(base.rglob("*")):

    if not p.is_file():
        continue

    if not p.name.endswith((".tsv",".tsv.gz",".csv")):
        continue

    try:
        if p.name.endswith(".csv"):
            d = pd.read_csv(p,nrows=5)
        else:
            d = pd.read_csv(p,sep="\t",nrows=5)
    except Exception:
        continue

    model_files.append({
        "path":str(p.relative_to(ROOT)),
        "sha256":sha(p),
        "bytes":p.stat().st_size,
        "columns":"|".join(d.columns)
    })

save(
    pd.DataFrame(model_files),
    "GSE155925_MODEL_FILE_REGISTRY.tsv"
)

print("Candidate analytical files:",len(model_files))

for p in sorted((ROOT/"scripts").rglob("*")):

    if not p.is_file():
        continue

    if p.suffix.lower() not in {".py",".r",".sh"}:
        continue

    try:
        txt = p.read_text(errors="replace")
    except Exception:
        continue

    if "GSE155925" not in txt:
        continue

    for i,line in enumerate(txt.splitlines(),1):

        if re.search(
            r"155925|M0_unadjusted|M3_full|"
            r"raw_vs_adjusted|37\.11|0\.281|"
            r"frozen170_validation",
            line,re.I
        ):
            producer_hits.append({
                "path":str(p.relative_to(ROOT)),
                "line":i,
                "source_text":line.strip(),
                "sha256":sha(p)
            })

save(
    pd.DataFrame(producer_hits),
    "GSE155925_PRODUCER_SOURCE_EVIDENCE.tsv"
)

print("Producer evidence lines:",len(producer_hits))

print("\n=== 4. INSPECT FROZEN REPRODUCIBILITY ARCHIVE ===")

archive = (
    ROOT/"results/session40_script_organization/frozen/"
    "Session40_Manuscript_Reproducibility_v1.0.tar.gz"
)

archive_hits = []

with tarfile.open(archive,"r:gz") as tar:

    for m in tar.getmembers():

        if not m.isfile():
            continue

        if not m.name.lower().endswith(
            (".py",".r",".sh")
        ):
            continue

        f = tar.extractfile(m)
        if f is None:
            continue

        txt = f.read().decode(errors="replace")

        if "GSE155925" not in txt:
            continue

        for i,line in enumerate(txt.splitlines(),1):

            if re.search(
                r"155925|M0_unadjusted|M3_full|"
                r"raw_vs_adjusted|37\.11|0\.281|"
                r"frozen170_validation",
                line,re.I
            ):
                archive_hits.append({
                    "archive_member":m.name,
                    "line":i,
                    "source_text":line.strip()
                })

save(
    pd.DataFrame(archive_hits),
    "GSE155925_FROZEN_PRODUCER_EVIDENCE.tsv"
)

print("Frozen producer evidence lines:",len(archive_hits))

for r in archive_hits:
    if re.search(
        r"raw_vs_adjusted|M3_full|37\.11|0\.281|"
        r"frozen170_validation_master|"
        r"frozen170_validation_summary",
        r["source_text"],re.I
    ):
        print(
            r["archive_member"],
            r["line"],
            r["source_text"]
        )

print("\n=== 5. CLASSIFY GENE-LEVEL EVIDENCE ===")

records = []

def add(gene,layer,context,status,effect=None,q=None,
        authority="HISTORICAL_VERIFIED"):

    assert gene in genes

    records.append({
        "frozen_gene_symbol":gene,
        "layer":layer,
        "context":context,
        "evidence_status":status,
        "effect":effect,
        "FDR":q,
        "authority":authority
    })

# RSV RNA-seq: retain recovered model separately.
# Do not authorize it as final manuscript authority.

d = read(PREV/"RSV_RNASEQ_SOURCE_RESOLVED_EVIDENCE.tsv")

assert len(d)==170

for r in d.itertuples():

    status = classify(
        r.rnaseq_RSV_log2FC,
        r.rnaseq_padj,
        r.direction_concordant_both_RSV_arrays
    )

    add(
        r.gene_symbol,
        "RSV_RNASEQ",
        "RECOVERED_HISTORICAL_MODEL",
        status,
        r.rnaseq_RSV_log2FC,
        r.rnaseq_padj,
        "MODEL_AUTHORITY_PENDING"
    )

# Seasonal influenza: separate season-specific results.

d = read(
    PREV/"SEASONAL_INFLUENZA_SOURCE_RESOLVED_EVIDENCE.tsv"
)

assert len(d)==170

for _,r in d.iterrows():

    for year in [2018,2019,2020,2022]:

        effect = r[f"logFC_{year}"]
        q = r[f"FDR_{year}"]

        add(
            r.gene_symbol,
            "SEASONAL_INFLUENZA",
            str(year),
            classify(
                effect,q,
                r[f"direction_match_{year}"]
            ),
            effect,q
        )

# Cellular evidence: separate all 11 cell types.

d = read(PREV/"CELLULAR_SOURCE_RESOLVED_EVIDENCE.tsv")

assert len(d)==1870
assert d.cell_type.nunique()==11
assert not d.duplicated(
    ["gene_symbol","cell_type"]
).any()

for r in d.itertuples():

    add(
        r.gene_symbol,
        "CELLULAR",
        r.cell_type,
        classify(
            r.logFC,r.FDR,
            r.direction_matches_both
        ),
        r.logFC,r.FDR
    )

# Proteomics: preserve historical assay-aware categories.
# Do not replace assay-level FDR with a new gene-level FDR.

d = read(PREV/"PROTEOMIC_SOURCE_RESOLVED_EVIDENCE.tsv")

assert len(d)==84
assert d.gene_symbol.nunique()==84

protein = d.set_index("gene_symbol")

for g in sorted(genes):

    if g not in protein.index:
        add(g,"PROTEOMIC","PLASMA","UNAVAILABLE")
        continue

    r = protein.loc[g]

    add(
        g,"PROTEOMIC","PLASMA",
        r.validation_category,
        r.protein_median_logFC,
        None
    )

# Functional evidence: rank support is not DE significance.
# Keep positive and negative RSV selection separate.

d = read(PREV/"FUNCTIONAL_SOURCE_RESOLVED_EVIDENCE.tsv")

assert len(d)==170

screen_specs = [
    (
        "IAV_UNSIGNED",
        "iav_rank",
        "iav_dependency_support"
    ),
    (
        "RSV_VIABILITY_POS",
        "rsv_viability_pos_rank",
        "rsv_viability_dependency_support"
    ),
    (
        "RSV_EARLY_POS",
        "rsv_early_pos_rank",
        "rsv_early_dependency_support"
    ),
    (
        "RSV_VIABILITY_NEG",
        "rsv_viability_neg_rank",
        "rsv_viability_negative_rank_signal"
    ),
    (
        "RSV_EARLY_NEG",
        "rsv_early_neg_rank",
        "rsv_early_negative_rank_signal"
    )
]

for _,r in d.iterrows():

    for context,rank_field,support_field in screen_specs:

        rank = r[rank_field]

        if pd.isna(rank):
            status = "UNAVAILABLE"

        elif boolean(r[support_field]):
            status = "PRESPECIFIED_RANK_SUPPORT"

        else:
            status = "NO_PRESPECIFIED_RANK_SUPPORT"

        add(
            r.gene_symbol,
            "FUNCTIONAL",
            context,
            status
        )

ev = pd.DataFrame(records)

assert len(ev)==3740
assert not ev.duplicated([
    "frozen_gene_symbol","layer","context"
]).any()

ev = ev.merge(
    arch[["gene_symbol","architecture_class"]].rename(
        columns={"gene_symbol":"frozen_gene_symbol"}
    ),
    on="frozen_gene_symbol",
    validate="many_to_one"
)

save(ev,"FROZEN170_CLASSIFIED_EVIDENCE_LONG.tsv")

summary = (
    ev.groupby(
        ["layer","context","evidence_status"],
        dropna=False
    )
    .size()
    .reset_index(name="genes")
)

save(summary,"GENE_EVIDENCE_STATUS_SUMMARY.tsv")

print(summary.to_string(index=False))

print("\n=== 6. CLASSIFY REGULATORY EVIDENCE ===")

reg = []

def reg_add(tf,layer,context,status,effect=None,q=None):

    reg.append({
        "TF":tf,
        "layer":layer,
        "context":context,
        "evidence_status":status,
        "effect_or_enrichment":effect,
        "FDR":q
    })

h = HIST/"historical_evidence"

d = read(
    h/"REGULATORY_RNASEQ/"
    "GSE155925_frozen37_driver_validation_v1.0.tsv"
)

assert len(d)==37
assert d.TF.nunique()==37

frozen_tf = set(d.TF)

for r in d.itertuples():

    reg_add(
        r.TF,"RNASEQ","RSV",
        classify(
            r.rnaseq_delta_activity,
            r.rnaseq_FDR,
            r.direction_concordant
        ),
        r.rnaseq_delta_activity,
        r.rnaseq_FDR
    )

d = read(
    h/"REGULATORY_CELLULAR/"
    "GSE283746_frozen37_celltype_validation_master_v1.0.tsv"
)

assert len(d)==407
assert set(d.TF)==frozen_tf

for r in d.itertuples():

    reg_add(
        r.TF,"CELLULAR",r.cell_type,
        classify(
            r.delta_activity,
            r.FDR,
            r.direction_concordant
        ),
        r.delta_activity,r.FDR
    )

d = read(
    h/"REGULATORY_PROTEOMIC/"
    "Influenza-P01_FROZEN37_regulatory_program_validation_v1.0.tsv"
)

assert len(d)==37
assert set(d.TF)==frozen_tf

for r in d.itertuples():

    reg_add(
        r.TF,"PROTEOMIC","INFLUENZA",
        r.validation_category,
        r.proteomic_program_score,
        r.proteomic_FDR
    )

d = read(
    h/"REGULATORY_FUNCTIONAL/"
    "CRISPR_FROZEN37_DRIVER_TARGET_RANK_ENRICHMENT_v1.0.tsv"
)

assert len(d)==107
assert set(d.TF).issubset(frozen_tf)
assert not d.duplicated(["TF","screen"]).any()

lookup = d.set_index(["TF","screen"])

for tf in sorted(frozen_tf):

    for screen in sorted(d.screen.unique()):

        if (tf,screen) not in lookup.index:

            reg_add(
                tf,"FUNCTIONAL",screen,
                "UNAVAILABLE"
            )
            continue

        r = lookup.loc[(tf,screen)]

        q = r.FDR_within_screen
        ratio = r.rank_enrichment_ratio

        if pd.isna(q) or pd.isna(ratio):
            status = "UNAVAILABLE"

        elif q < 0.05 and ratio > 1:
            status = "HISTORICAL_TARGET_RANK_ENRICHMENT_FDR"

        else:
            status = "NO_SIGNIFICANT_TARGET_RANK_ENRICHMENT"

        reg_add(
            tf,"FUNCTIONAL",screen,
            status,ratio,q
        )

reg = pd.DataFrame(reg)

assert len(reg)==592

save(reg,"FROZEN37_CLASSIFIED_EVIDENCE_LONG.tsv")

reg_summary = (
    reg.groupby(
        ["layer","context","evidence_status"]
    )
    .size()
    .reset_index(name="drivers")
)

save(reg_summary,"REGULATORY_EVIDENCE_STATUS_SUMMARY.tsv")

print(reg_summary.to_string(index=False))

print("\n=== 7. FINAL SOURCE INTEGRITY ===")

assert sha(arch_path)==arch_hash

for r in registry.itertuples():
    assert sha(ROOT/r.source_path)==r.sha256
    assert sha(ROOT/r.consolidated_path)==r.sha256

final = {
    "task":"B2-D-II-D",
    "frozen_genes":170,
    "frozen_regulatory_drivers":37,
    "gene_context_records":len(ev),
    "regulatory_context_records":len(reg),
    "gene_evidence_contexts":22,
    "regulatory_evidence_contexts":16,
    "historical_sources_verified":25,
    "RNAseq_model_candidate_files":len(model_files),
    "RNAseq_producer_evidence_lines":len(producer_hits),
    "RNAseq_frozen_producer_evidence_lines":len(archive_hits),
    "GSE155925_authority_resolved":False,
    "missing_evidence_treated_as_negative":False,
    "composite_evidence_score_generated":False,
    "statistical_models_repeated":0,
    "scientific_sources_modified":False,
    "new_statistical_claims_authorized":False,
    "status":"SOURCE_SPECIFIC_CLASSIFICATION_PASS"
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
print("\nB2_D_II_D=PASS")
