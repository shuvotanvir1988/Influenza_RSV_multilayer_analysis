from pathlib import Path
import pandas as pd
import hashlib
import shutil
import json

ROOT = Path.cwd()
OUT = ROOT/"runtime_test_logs/B2-D-II-B"
DEST = OUT/"historical_evidence"

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda:f.read(1048576),b""):
            h.update(block)
    return h.hexdigest()

sources = {
    "INDEPENDENT_RNASEQ": (
        "results/rnaseq_validation/validation",
        [
            "GSE155925_frozen170_validation_master.tsv",
            "GSE155925_frozen170_validation_summary.tsv",
            "GSE155925_frozen170_raw_vs_adjusted_audit.tsv"
        ]
    ),
    "SEASONAL_INFLUENZA": (
        "results/rnaseq_validation/influenza_SIG/validation",
        [
            "SIG_four_season_frozen170_validation_master.tsv",
            "SIG_four_season_frozen170_seasonal_summary.tsv",
            "SIG_four_season_frozen170_crossseason_summary.tsv",
            "SIG_four_season_frozen170_effect_correlation.tsv"
        ]
    ),
    "CELLULAR": (
        "results/scrnaseq_validation/GSE283746/validation",
        [
            "GSE283746_frozen170_celltype_validation_master.tsv.gz",
            "GSE283746_frozen170_celltype_validation_summary.tsv"
        ]
    ),
    "PROTEOMIC": (
        "results/proteomics_validation/Influenza-P01/validation",
        [
            "Influenza-P01_frozen84_assay_level_validation_v1.0.tsv",
            "Influenza-P01_frozen84_gene_level_validation_v1.0.tsv",
            "Influenza-P01_frozen84_validation_summary_v1.0.tsv"
        ]
    ),
    "FUNCTIONAL": (
        "results/crispr_validation/analysis",
        [
            "CRISPR_FROZEN170_GENE_EVIDENCE_MASTER_v1.0.tsv",
            "CRISPR_PRIMARY_RANK_ENRICHMENT_v1.0.tsv",
            "CRISPR_THRESHOLD_ENRICHMENT_v1.0.tsv",
            "CRISPR_RANK_ENRICHMENT_FAMILY_FDR_v1.0.tsv",
            "CRISPR_FROZEN170_DIRECTION_AWARE_CLASSIFICATION_v1.0.tsv",
            "RSV_GENOMEWIDE_CROSS_SCREEN_CONCORDANCE_v1.0.tsv"
        ]
    ),
    "REGULATORY_RNASEQ": (
        "results/regulatory_driver_analysis/rnaseq_validation",
        [
            "GSE155925_frozen37_driver_validation_v1.0.tsv",
            "GSE155925_frozen37_validation_summary_v1.0.tsv"
        ]
    ),
    "REGULATORY_CELLULAR": (
        "results/regulatory_driver_analysis/scrnaseq_validation/differential_activity",
        [
            "GSE283746_frozen37_celltype_validation_master_v1.0.tsv",
            "GSE283746_frozen37_celltype_validation_summary_v1.0.tsv"
        ]
    ),
    "REGULATORY_PROTEOMIC": (
        "results/proteomics_validation/Influenza-P01/regulatory_validation",
        [
            "Influenza-P01_FROZEN37_regulatory_program_validation_v1.0.tsv",
            "Influenza-P01_FROZEN37_regulatory_program_summary_v1.0.tsv"
        ]
    ),
    "REGULATORY_FUNCTIONAL": (
        "results/crispr_validation/regulatory",
        [
            "CRISPR_FROZEN37_DRIVER_TARGET_RANK_ENRICHMENT_v1.0.tsv"
        ]
    )
}

print("=== 1. EXACT SOURCE PREFLIGHT ===")

for layer,(directory,names) in sources.items():
    for name in names:
        p = ROOT/directory/name
        assert p.is_file(),f"Missing: {p}"

print("All selected source files present: PASS")

records = []
summaries = []

print("\n=== 2. CONSOLIDATE HISTORICAL EVIDENCE ===")

for layer,(directory,names) in sources.items():

    for name in names:

        p = ROOT/directory/name
        q = DEST/layer/name

        d = pd.read_csv(
            p,sep="\t",low_memory=False
        )

        assert len(d)>0,p

        original_hash = sha(p)

        q.parent.mkdir(
            parents=True,exist_ok=True
        )

        shutil.copy2(p,q)

        assert sha(q)==original_hash
        assert sha(p)==original_hash

        records.append({
            "layer":layer,
            "source_path":str(p.relative_to(ROOT)),
            "consolidated_path":str(q.relative_to(ROOT)),
            "sha256":original_hash,
            "rows":len(d),
            "columns":len(d.columns),
            "column_names":"|".join(d.columns),
            "exact_copy_verified":True
        })

        print(
            layer,name,
            f"rows={len(d)}",
            f"columns={len(d.columns)}",
            "PASS"
        )

        if (
            "summary" in name.lower()
            or "correlation" in name.lower()
            or "rank_enrichment" in name.lower()
            or "concordance" in name.lower()
        ):

            summaries.append({
                "layer":layer,
                "file":name,
                "rows":len(d)
            })

            print("\nSUMMARY TABLE:",name)
            print(d.head(40).to_string(index=False))
            print()

registry = pd.DataFrame(records)

registry.to_csv(
    OUT/"HISTORICAL_EVIDENCE_AUTHORITY_REGISTRY.tsv",
    sep="\t",index=False
)

pd.DataFrame(summaries).to_csv(
    OUT/"HISTORICAL_SUMMARY_TABLE_REGISTRY.tsv",
    sep="\t",index=False
)

print("\n=== 3. SOURCE-SPECIFIC INTERPRETATION ===")

limits = [
    ("INDEPENDENT_RNASEQ",
     "Independent expression corroboration; not conditional IFN replication."),
    ("SEASONAL_INFLUENZA",
     "Season-specific influenza evidence; assess season heterogeneity."),
    ("CELLULAR",
     "Cell-type-specific expression evidence; not direct cell abundance measurement."),
    ("PROTEOMIC",
     "Different molecular compartment and incomplete protein coverage."),
    ("FUNCTIONAL",
     "Screen-specific functional evidence; not clinical causal validation."),
    ("REGULATORY_RNASEQ",
     "Computational regulator activity inference."),
    ("REGULATORY_CELLULAR",
     "Cell-type-specific computational regulator activity inference."),
    ("REGULATORY_PROTEOMIC",
     "Regulator target-program corroboration; not direct TF activity measurement."),
    ("REGULATORY_FUNCTIONAL",
     "Functional target-set enrichment; not direct regulator perturbation.")
]

pd.DataFrame(
    limits,
    columns=["layer","interpretation_boundary"]
).to_csv(
    OUT/"HISTORICAL_EVIDENCE_LIMITATIONS.tsv",
    sep="\t",index=False
)

print("\n=== 4. FINAL SOURCE INTEGRITY ===")

for r in registry.itertuples():

    assert sha(ROOT/r.source_path)==r.sha256
    assert sha(ROOT/r.consolidated_path)==r.sha256

print("All selected sources and copies: PASS")

summary = {
    "task":"B2-D-II-B",
    "evidence_layers":len(sources),
    "consolidated_tables":len(registry),
    "total_source_rows":int(registry.rows.sum()),
    "summary_tables":len(summaries),
    "exact_copy_verification":"PASS",
    "statistical_models_repeated":0,
    "scientific_sources_modified":False,
    "new_statistical_claims_authorized":False,
    "status":"HISTORICAL_EVIDENCE_CONSOLIDATION_PASS"
}

(OUT/"FINAL_SUMMARY.json").write_text(
    json.dumps(summary,indent=2)+"\n"
)

files = sorted(
    p for p in OUT.rglob("*")
    if p.is_file()
    and p.name not in {
        "OUTPUT_SHA256.txt",
        "EXECUTION.log"
    }
)

(OUT/"OUTPUT_SHA256.txt").write_text(
    "".join(
        f"{sha(p)}  {p.relative_to(OUT)}\n"
        for p in files
    )
)

print("\n=== FINAL SUMMARY ===")
print(json.dumps(summary,indent=2))
print("\nB2_D_II_B=PASS")
