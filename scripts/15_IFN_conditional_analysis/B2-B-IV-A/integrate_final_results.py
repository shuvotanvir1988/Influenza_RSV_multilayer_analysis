from pathlib import Path
from datetime import datetime, timezone
import hashlib
import subprocess
import json
import pandas as pd
import numpy as np

ROOT = Path.cwd()
LOG = ROOT/"runtime_test_logs"
OUT = LOG/"B2-B-IV-A"

B1 = ROOT/(
    "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

def read(p):
    return pd.read_csv(p,sep="\t",low_memory=False)

def save(d,name):
    d.to_csv(OUT/name,sep="\t",index=False)

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""):
            h.update(b)
    return h.hexdigest()

def boolean(x):
    s = x.astype(str).str.lower()
    assert s.isin(["true","false"]).all()
    return s.eq("true")

arch = read(
    LOG/"B2-A-05/FROZEN170_IFN_GENE_LEVEL_REGISTRY.tsv"
)

assert len(arch)==170

for c in ["IFN224_member","common_background_eligible"]:
    arch[c] = boolean(arch[c])

base = ROOT/"results/DS001_GSE38900/cell_composition"

markers = read(
    base/"reference/MCPcounter_genes_frozen_session19.tsv"
)

features = read(
    B1/"FROZEN_IFN220_PLATFORM_FEATURES.tsv"
)

def ids(x):
    return set(
        pd.to_numeric(x,errors="coerce")
        .dropna().astype(int)
    )

marker_ids = ids(markers["ENTREZID"])
marker_symbols = set(markers["HUGO symbols"].dropna())

arch["MCP_marker_overlap"] = (
    arch["frozen_gene_symbol"].isin(marker_symbols) |
    arch["current_gene_symbol"].isin(marker_symbols) |
    pd.to_numeric(
        arch["current_entrez_id"],errors="coerce"
    ).isin(marker_ids)
)

save(
    arch.loc[arch["MCP_marker_overlap"]],
    "FROZEN170_MCP_MARKER_OVERLAP.tsv"
)

overlap = []

for platform,d in features.groupby("platform"):

    hit = (
        d["gene_symbol"].isin(marker_symbols) |
        pd.to_numeric(
            d["entrez_id"],errors="coerce"
        ).isin(marker_ids)
    )

    overlap.append({
        "platform":platform,
        "IFN220_features":len(d),
        "MCP_reference_overlap":int(hit.sum())
    })

save(
    pd.DataFrame(overlap),
    "IFN220_MCP_MARKER_OVERLAP.tsv"
)

registry = read(OUT/"FINAL_CONTRAST_REGISTRY.tsv")

keys = ["gene_symbol","entrez_gene_id","probe_id"]

genome = []
frozen = []
summaries = []

for r in registry.itertuples(index=False):

    primary = read(
        LOG/"B2-B-II"/
        f"{r.contrast}_IFN220_CONDITIONAL.tsv"
    )

    original = read(
        LOG/"B2-B-II"/
        f"{r.contrast}_ORIGINAL_REPLAY.tsv"
    )

    adjusted = read(OUT/r.file)

    for d in [primary,original,adjusted]:
        assert not d.duplicated(keys).any()

    def select(d,label):
        return d[keys+["logFC","adj.P.Val"]].rename(
            columns={
                "logFC":f"logFC_{label}",
                "adj.P.Val":f"FDR_{label}"
            }
        )

    d = select(original,"original").merge(
        select(primary,"primary"),
        on=keys,validate="one_to_one"
    ).merge(
        select(adjusted,"adjusted"),
        on=keys,validate="one_to_one"
    )

    assert len(d)==r.tested_genes

    d["platform"] = r.platform
    d["contrast"] = r.contrast
    d["model"] = r.model

    d["primary_retained"] = (
        d["FDR_original"].lt(.05) &
        d["FDR_primary"].lt(.05) &
        np.sign(d["logFC_original"]).eq(
            np.sign(d["logFC_primary"])
        ) &
        d["logFC_primary"].ne(0)
    )

    d["adjusted_retained"] = (
        d["primary_retained"] &
        d["FDR_adjusted"].lt(.05) &
        np.sign(d["logFC_adjusted"]).eq(
            np.sign(d["logFC_primary"])
        )
    )

    genome.append(d)

    a = arch[[
        "frozen_gene_symbol",
        "architecture_class",
        "IFN224_member",
        "common_background_eligible",
        "MCP_marker_overlap"
    ]].merge(
        d,left_on="frozen_gene_symbol",
        right_on="gene_symbol",
        validate="one_to_one"
    )

    assert len(a)==170
    frozen.append(a)

    strata = {
        "GENOME_WIDE":d,
        "ALL_170":a,
        "Shared core":a.loc[
            a["architecture_class"].eq("Shared core")
        ],
        "Influenza-amplified":a.loc[
            a["architecture_class"].eq(
                "Influenza-amplified"
            )
        ],
        "RSV-amplified":a.loc[
            a["architecture_class"].eq("RSV-amplified")
        ],
        "Outside_IFN224":a.loc[~a["IFN224_member"]],
        "Outside_IFN224_strict":a.loc[
            ~a["IFN224_member"] &
            a["common_background_eligible"]
        ]
    }

    for label,s in strata.items():

        summaries.append({
            "contrast":r.contrast,
            "model":r.model,
            "stratum":label,
            "genes":len(s),
            "primary_retained":int(
                s["primary_retained"].sum()
            ),
            "adjusted_retained":int(
                s["adjusted_retained"].sum()
            )
        })

genome = pd.concat(genome,ignore_index=True)
frozen = pd.concat(frozen,ignore_index=True)
summary = pd.DataFrame(summaries)

assert len(frozen)==1020
assert len(summary)==42

save(genome,"GENOME_WIDE_COVARIATE_COMPARISON.tsv")
save(frozen,"FROZEN170_COVARIATE_COMPARISON.tsv")
save(summary,"COVARIATE_RETENTION_SUMMARY.tsv")

# Integrate the twelve previously robust candidates.

loso = read(
    LOG/"B2-B-III-C/ROBUST12_SAMPLE_INFLUENCE.tsv"
)

assert len(loso)==12

direct = frozen.loc[
    frozen["contrast"].eq("flu_vs_rsv") &
    frozen["model"].eq("IFN220_PC3")
]

integrated = loso.merge(
    direct[[
        "frozen_gene_symbol",
        "logFC_adjusted",
        "FDR_adjusted",
        "adjusted_retained",
        "MCP_marker_overlap"
    ]],
    on="frozen_gene_symbol",
    validate="one_to_one"
)

assert len(integrated)==12

integrated["all_evaluated_sensitivities_pass"] = (
    boolean(integrated["all_refits_significance_preserved"]) &
    integrated["adjusted_retained"]
)

integrated["strict_priority_candidate"] = (
    integrated["all_evaluated_sensitivities_pass"] &
    boolean(integrated["common_background_eligible"]) &
    ~integrated["MCP_marker_overlap"]
)

save(integrated,"FINAL_INTEGRATED_CANDIDATES.tsv")

focus = frozen.loc[
    frozen["frozen_gene_symbol"].isin(
        ["TIMD4","IFI27","IFI44"]
    )
]

save(focus,"FINAL_FOCUSED_GENE_EVIDENCE.tsv")

# Verify that protected scientific sources are unchanged.

protected = read(B1/"PROTECTED_SOURCE_SHA256.tsv")

for r in protected.itertuples(index=False):
    assert sha(ROOT/r.path)==r.sha256

print("\n=== MODEL FEASIBILITY ===")
print(read(OUT/"FINAL_MODEL_AUDIT.tsv").to_string(index=False))

print("\n=== COVARIATE RETENTION ===")
print(summary.to_string(index=False))

print("\n=== INTEGRATED CANDIDATES ===")

print(integrated[[
    "frozen_gene_symbol",
    "logFC_adjusted",
    "FDR_adjusted",
    "MCP_marker_overlap",
    "all_evaluated_sensitivities_pass",
    "strict_priority_candidate"
]].to_string(index=False))

print("\n=== TIMD4 / IFI27 / IFI44 ===")

print(focus[[
    "frozen_gene_symbol",
    "contrast",
    "model",
    "logFC_adjusted",
    "FDR_adjusted",
    "MCP_marker_overlap"
]].to_string(index=False))

final = {
    "task":"B2-B-IV-A",
    "utc":datetime.now(timezone.utc).isoformat(),
    "additional_model_fits":4,
    "additional_contrasts":6,
    "genome_wide_records":len(genome),
    "architecture_records":len(frozen),
    "integrated_candidates":12,
    "all_evaluated_sensitivities_pass":int(
        integrated["all_evaluated_sensitivities_pass"].sum()
    ),
    "strict_priority_candidates":int(
        integrated["strict_priority_candidate"].sum()
    ),
    "architecture_MCP_reference_overlap":int(
        arch["MCP_marker_overlap"].sum()
    ),
    "protected_sources_verified":len(protected),
    "protected_sources_modified":0,
    "additional_covariate_models_complete":True,
    "biological_IFN_independence_authorized":False,
    "causal_interpretation_authorized":False,
    "github_sync_verified":False,
    "status":"FINAL_ANALYTICAL_BATCH_COMPLETE"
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

print("\nB2_B_IV_A=PASS")
