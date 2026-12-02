from pathlib import Path
from datetime import datetime, timezone
import hashlib
import subprocess
import json
import re
import numpy as np
import pandas as pd

ROOT = Path.cwd()
LOG = ROOT/"runtime_test_logs"
OUT = LOG/"B2-B-III-C"

def read(p):
    return pd.read_csv(p,sep="\t",low_memory=False)

def save(df,name):
    df.to_csv(OUT/name,sep="\t",index=False)

def boolean(s):
    x = s.astype(str).str.lower()
    assert x.isin(["true","false"]).all()
    return x.eq("true")

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""):
            h.update(b)
    return h.hexdigest()

records = read(OUT/"FROZEN170_LOSO_RECORDS.tsv")
genome = read(OUT/"GENOME_WIDE_LOSO_STABILITY.tsv")
models = read(OUT/"LOSO_MODEL_AUDIT.tsv")
refits = read(OUT/"GENOME_WIDE_LOSO_REFIT_SUMMARY.tsv")
replay = read(OUT/"PRIMARY_REPLAY_AUDIT.tsv")

assert len(records)==110670
assert len(genome)==107746
assert len(models)==241
assert len(refits)==651
assert len(replay)==24
assert replay["discrepancies"].sum()==0
assert boolean(models["full_rank"]).all()

for c in [
    "primary_retained",
    "direction_preserved",
    "significance_preserved",
    "original_retained_LOSO"
]:
    records[c] = boolean(records[c])

for c in [
    "primary_retained",
    "all_refits_direction_preserved",
    "all_refits_significance_preserved"
]:
    genome[c] = boolean(genome[c])

records["absolute_logFC_change"] = (
    records["logFC_LOSO"] -
    records["logFC_primary"]
).abs()

summary = []

for (contrast,gene),d in records.groupby(
    ["contrast","frozen_gene_symbol"]
):

    expected = 36 if contrast=="rsv10558" else 205

    assert len(d)==expected
    assert d["excluded_sample"].is_unique
    assert d["primary_retained"].nunique()==1

    worst = d.loc[d["absolute_logFC_change"].idxmax()]
    worst_fdr = d.loc[d["FDR_LOSO"].idxmax()]

    summary.append({
        "contrast":contrast,
        "frozen_gene_symbol":gene,
        "architecture_class":
            d["architecture_class"].iloc[0],
        "refits":len(d),
        "primary_logFC":d["logFC_primary"].iloc[0],
        "primary_FDR":d["FDR_primary"].iloc[0],
        "primary_retained":
            bool(d["primary_retained"].iloc[0]),
        "direction_preserved_refits":
            int(d["direction_preserved"].sum()),
        "significance_preserved_refits":
            int(d["significance_preserved"].sum()),
        "all_refits_direction_preserved":
            bool(d["direction_preserved"].all()),
        "all_refits_significance_preserved":
            bool(d["significance_preserved"].all()),
        "minimum_logFC":d["logFC_LOSO"].min(),
        "maximum_logFC":d["logFC_LOSO"].max(),
        "minimum_FDR":d["FDR_LOSO"].min(),
        "maximum_FDR":d["FDR_LOSO"].max(),
        "maximum_absolute_logFC_change":
            worst["absolute_logFC_change"],
        "most_effect_influential_sample":
            worst["excluded_sample"],
        "most_FDR_influential_sample":
            worst_fdr["excluded_sample"]
    })

summary = pd.DataFrame(summary)

assert len(summary)==680

arch = read(
    LOG/"B2-A-05/FROZEN170_IFN_GENE_LEVEL_REGISTRY.tsv"
)

for c in ["IFN224_member","common_background_eligible"]:
    arch[c] = boolean(arch[c])

summary = summary.merge(
    arch[[
        "frozen_gene_symbol",
        "IFN224_member",
        "common_background_eligible"
    ]],
    on="frozen_gene_symbol",
    validate="many_to_one"
)

save(summary,"FROZEN170_LOSO_STABILITY.tsv")

# --------------------------------------------------
# Genome-wide stability
# --------------------------------------------------

gsummary = []

for contrast,d in genome.groupby("contrast"):

    b = d.loc[d["primary_retained"]]

    gsummary.append({
        "contrast":contrast,
        "tested_genes":len(d),
        "primary_retained":len(b),
        "all_refits_direction_preserved":int(
            b["all_refits_direction_preserved"].sum()
        ),
        "all_refits_significance_preserved":int(
            b["all_refits_significance_preserved"].sum()
        ),
        "minimum_retained_genes_per_refit":
            refits.loc[
                refits["contrast"].eq(contrast),
                "primary_retention_preserved"
            ].min()
    })

gsummary = pd.DataFrame(gsummary)

save(gsummary,"GENOME_WIDE_STABILITY_SUMMARY.tsv")

# --------------------------------------------------
# Frozen architecture stability
# --------------------------------------------------

astrata = []

for contrast,d in summary.groupby("contrast"):

    strata = {
        "ALL_170":d,
        "Shared core":d.loc[
            d["architecture_class"].eq("Shared core")
        ],
        "Influenza-amplified":d.loc[
            d["architecture_class"].eq(
                "Influenza-amplified"
            )
        ],
        "RSV-amplified":d.loc[
            d["architecture_class"].eq("RSV-amplified")
        ],
        "IFN224_members":d.loc[d["IFN224_member"]],
        "Outside_IFN224":d.loc[~d["IFN224_member"]],
        "Strict_common_165":d.loc[
            d["common_background_eligible"]
        ],
        "Outside_IFN224_strict_118":d.loc[
            ~d["IFN224_member"] &
            d["common_background_eligible"]
        ]
    }

    for label,sub in strata.items():

        b = sub.loc[sub["primary_retained"]]

        astrata.append({
            "contrast":contrast,
            "stratum":label,
            "genes":len(sub),
            "primary_retained":len(b),
            "all_refits_direction_preserved":int(
                b["all_refits_direction_preserved"].sum()
            ),
            "all_refits_significance_preserved":int(
                b["all_refits_significance_preserved"].sum()
            )
        })

astrata = pd.DataFrame(astrata)

save(astrata,"ARCHITECTURE_STABILITY_SUMMARY.tsv")

# --------------------------------------------------
# Twelve integrated candidates
# --------------------------------------------------

candidates = read(
    LOG/"B2-B-III-B/ROBUST_DIRECT_PATHOGEN_CANDIDATES.tsv"
)

assert len(candidates)==12

direct = candidates[[
    "frozen_gene_symbol",
    "architecture_class",
    "contrast"
]].merge(
    summary,
    on=[
        "frozen_gene_symbol",
        "architecture_class",
        "contrast"
    ],
    validate="one_to_one"
)

assert len(direct)==12

save(direct,"ROBUST12_SAMPLE_INFLUENCE.tsv")

focus = summary.loc[
    summary["frozen_gene_symbol"].isin([
        "TIMD4","IFI27","IFI44",
        "HERC5","OTOF","PHF11"
    ])
]

save(focus,"FOCUSED_SAMPLE_INFLUENCE.tsv")

# --------------------------------------------------
# Clinical covariate eligibility screening
# --------------------------------------------------

mapping_path = ROOT/(
    "results/DS001_GSE38900/"
    "differential_expression/tables/"
    "DS001_GSE38900_expression_metadata_sample_mapping.tsv"
)

metadata = read(mapping_path)

fields = []

for c in metadata.columns:

    x = metadata[c]

    fields.append({
        "field":c,
        "rows":len(x),
        "nonmissing":int(x.notna().sum()),
        "missing":int(x.isna().sum()),
        "unique_nonmissing":int(x.nunique()),
        "dtype":str(x.dtype),
        "potential_covariate":bool(re.search(
            r"age|sex|gender|severity|batch|"
            r"neutrophil|lymphocyte|monocyte|"
            r"eosinophil|basophil|cell|"
            r"oxygen|clinical|hospital|icu",
            c,re.I
        ))
    })

fields = pd.DataFrame(fields)

save(fields,"CLINICAL_METADATA_FIELD_SCREEN.tsv")

# Locate candidate cell-composition resources.
# Discovery alone does not establish eligibility.

pattern = re.compile(
    r"cibersort|deconvol|cell.?composition|"
    r"cell.?fraction|cell.?proportion|"
    r"xcell|mcp.?counter|estimate.?cell",
    re.I
)

inventory = []

for base in [
    ROOT/"results",
    ROOT/"data/processed"
]:

    if not base.exists():
        continue

    for p in base.rglob("*"):

        if not p.is_file():
            continue

        if not pattern.search(str(p.relative_to(base))):
            continue

        if not p.name.lower().endswith((
            ".tsv",".csv",".tsv.gz",".csv.gz",
            ".rds",".xlsx",".txt"
        )):
            continue

        inventory.append({
            "path":str(p.relative_to(ROOT)),
            "bytes":p.stat().st_size,
            "eligibility":"UNASSESSED",
            "sample_alignment_verified":False,
            "additional_model_authorized":False
        })

inventory = pd.DataFrame(
    inventory,
    columns=[
        "path","bytes","eligibility",
        "sample_alignment_verified",
        "additional_model_authorized"
    ]
)

save(inventory,"CELL_COMPOSITION_SOURCE_INVENTORY.tsv")

# --------------------------------------------------
# Print decision-relevant outputs
# --------------------------------------------------

print("\n=== GENOME-WIDE STABILITY ===")
print(gsummary.to_string(index=False))

print("\n=== ARCHITECTURE STABILITY ===")
print(astrata.to_string(index=False))

print("\n=== TWELVE ROBUST CANDIDATES ===")

print(direct[[
    "frozen_gene_symbol",
    "primary_logFC",
    "minimum_logFC",
    "maximum_logFC",
    "maximum_FDR",
    "direction_preserved_refits",
    "significance_preserved_refits",
    "refits",
    "all_refits_significance_preserved"
]].to_string(index=False))

print("\n=== FOCUSED SAMPLE INFLUENCE ===")

print(focus[[
    "frozen_gene_symbol",
    "contrast",
    "primary_retained",
    "direction_preserved_refits",
    "significance_preserved_refits",
    "refits",
    "maximum_FDR"
]].to_string(index=False))

print("\n=== CLINICAL METADATA FIELDS ===")
print(fields.to_string(index=False))

print("\n=== CELL COMPOSITION SOURCES ===")
print(inventory.head(40).to_string(index=False))

# --------------------------------------------------
# Final integrity verification
# --------------------------------------------------

B1 = ROOT/(
    "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

B2A = ROOT/(
    "logs/session44/B2-A-FREEZE/"
    "BLOCK2A_FINAL_FREEZE_v1.0"
)

for directory,manifest in [
    (B1,"FREEZE_SHA256.txt"),
    (B2A,"FREEZE_SHA256.txt"),
    (LOG/"B2-B-II","PROTOCOL_SHA256.txt"),
    (LOG/"B2-B-II-R03","OUTPUT_SHA256.txt"),
    (LOG/"B2-B-III-A","OUTPUT_SHA256.txt"),
    (LOG/"B2-B-III-B","OUTPUT_SHA256.txt"),
    (OUT,"PROTOCOL_SHA256.txt")
]:
    subprocess.run(
        ["sha256sum","-c",manifest,"--quiet"],
        cwd=directory,check=True
    )

for registry in [
    B1/"PROTECTED_SOURCE_SHA256.tsv",
    LOG/"B2-B-II/VERIFIED_INPUT_SHA256.tsv",
    LOG/"B2-B-II-R03/COMPLETED_DE_SOURCE_SHA256.tsv"
]:
    for row in pd.read_csv(
        registry,sep="\t",dtype=str
    ).itertuples(index=False):
        assert sha(ROOT/row.path)==row.sha256

final = {
    "task":"B2-B-III-C",
    "utc":datetime.now(timezone.utc).isoformat(),
    "sample_influence_protocol_frozen":True,
    "primary_replay_checks":24,
    "primary_replay_discrepancies":0,
    "sample_exclusion_refits":len(models),
    "full_rank_refits":int(
        boolean(models["full_rank"]).sum()
    ),
    "contrast_evaluations":len(refits),
    "architecture_LOSO_records":len(records),
    "architecture_stability_records":len(summary),
    "genome_wide_stability_records":len(genome),
    "robust12_direction_stable":int(
        direct["all_refits_direction_preserved"].sum()
    ),
    "robust12_significance_stable":int(
        direct["all_refits_significance_preserved"].sum()
    ),
    "clinical_metadata_fields":len(fields),
    "candidate_cell_composition_sources":len(inventory),
    "sample_influence_complete":True,
    "additional_covariate_screen_complete":True,
    "additional_covariate_eligibility_resolved":False,
    "additional_covariate_models_complete":False,
    "protected_sources_verified":4,
    "protected_sources_modified":0,
    "frozen_architecture_modified":False,
    "github_sync_verified":False,
    "biological_IFN_independence_claim_authorized":False,
    "status":"SAMPLE_INFLUENCE_COMPLETE_COVARIATE_REVIEW_PENDING"
}

(OUT/"FINAL_SUMMARY.json").write_text(
    json.dumps(final,indent=2)+"\n"
)

with (OUT/"OUTPUT_SHA256.txt").open("w") as f:
    for p in sorted(OUT.iterdir()):
        if p.is_file() and p.name not in {
            "OUTPUT_SHA256.txt","EXECUTION.log"
        }:
            f.write(f"{sha(p)}  {p.name}\n")

subprocess.run(
    ["sha256sum","-c","OUTPUT_SHA256.txt","--quiet"],
    cwd=OUT,check=True
)

print("\n=== FINAL SUMMARY ===")
print(json.dumps(final,indent=2))

print("\nSAMPLE_INFLUENCE=PASS")
print("COVARIATE_SOURCE_SCREEN=PASS")
print("B2_B_III_C=PASS")
