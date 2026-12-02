from pathlib import Path
import pandas as pd
import numpy as np
import hashlib
import json
from scipy.stats import spearmanr

ROOT = Path.cwd()
LOG = ROOT/"runtime_test_logs"
OUT = LOG/"B2-C-III"
REC = LOG/"B2-C-III-R02"

def read(p):
    return pd.read_csv(p,sep="\t",low_memory=False)

def save(d,name):
    d.to_csv(OUT/name,sep="\t",index=False)

def boolean(s):
    return s.astype(str).str.lower().isin(["true","1"])

def normalize_id(s):
    return s.astype(str).str.replace(
        r"\.0$","",regex=True
    )

frozen = read(
    LOG/"B2-A-05/FROZEN170_IFN_GENE_LEVEL_REGISTRY.tsv"
)

assert len(frozen)==170
assert frozen["frozen_gene_symbol"].is_unique

frozen["entrez_id"] = normalize_id(
    frozen["current_entrez_id"]
)

candidates = read(
    LOG/"B2-B-IV-A/FINAL_INTEGRATED_CANDIDATES.tsv"
)

strict = candidates.loc[
    boolean(candidates["strict_priority_candidate"])
]

assert len(strict)==10

frozen["strict_priority_candidate"] = (
    frozen["frozen_gene_symbol"].isin(
        strict["frozen_gene_symbol"]
    )
)

frozen["strict_discovery_mapping"] = boolean(
    frozen["common_background_eligible"]
)

registry = read(
    OUT/"VALIDATION_CONTRAST_REGISTRY.tsv"
)

assert len(registry)==16

records = []
summaries = []

for r in registry.itertuples():

    d = read(OUT/r.file)

    a = read(
        OUT/f"{r.dataset}_FEATURE_MAPPING.tsv"
    )

    a = a.loc[
        boolean(a["strict_mapping"])
    ].copy()

    a["entrez_id"] = normalize_id(a["entrez_id"])

    a["feature_id"] = a["feature_id"].astype(str)
    d["feature_id"] = d["feature_id"].astype(str)

    assert a["entrez_id"].is_unique

    d = d.merge(
        a[["feature_id","entrez_id"]],
        on="feature_id",
        validate="one_to_one"
    )

    z = frozen.merge(
        d,on="entrez_id",how="left",
        validate="one_to_one"
    )

    z["dataset"] = r.dataset
    z["study"] = r.study
    z["model"] = r.model

    z["measurable"] = z["effect"].notna()

    if "RSV" in r.study.upper():
        reference = "rsv6884_logFC"

    elif (
        "H1N1" in r.study.upper()
        or "H3N2" in r.study.upper()
        or r.dataset=="GSE157240"
    ):
        reference = "flu_logFC"

    else:
        reference = None

    z["discovery_effect"] = (
        z[reference] if reference else np.nan
    )

    z["direction_evaluable"] = (
        z["measurable"]
        & z["discovery_effect"].notna()
        & z["discovery_effect"].ne(0)
    )

    z["direction_concordant"] = (
        z["direction_evaluable"]
        & (
            np.sign(z["effect"])==
            np.sign(z["discovery_effect"])
        )
        & z["effect"].ne(0)
    )

    z["external_FDR05"] = z["adj.P.Val"].lt(.05)

    z["significant_concordant"] = (
        z["direction_concordant"]
        & z["external_FDR05"]
    )

    records.append(z)

    subsets = {
        "ALL170":pd.Series(True,index=z.index),
        "STRICT_DISCOVERY":z["strict_discovery_mapping"],
        "OUTSIDE_IFN224":~boolean(z["IFN224_member"]),
        "STRICT_PRIORITY10":z["strict_priority_candidate"]
    }

    for cls in z["architecture_class"].unique():
        subsets[cls] = z["architecture_class"].eq(cls)

    for name,mask in subsets.items():

        q = z.loc[mask]
        measured = q.loc[q["measurable"]]

        matched = measured.loc[
            measured["direction_evaluable"]
        ]

        rho = np.nan

        if (
            len(matched)>=3
            and matched["effect"].nunique()>1
            and matched["discovery_effect"].nunique()>1
        ):
            rho = spearmanr(
                matched["effect"],
                matched["discovery_effect"]
            ).statistic

        summaries.append({
            "dataset":r.dataset,
            "study":r.study,
            "model":r.model,
            "subset":name,
            "reference_genes":len(q),
            "measurable":len(measured),
            "strict_external_background":len(d),
            "direction_evaluable":len(matched),
            "direction_concordant":int(
                matched["direction_concordant"].sum()
            ),
            "external_FDR05":int(
                measured["external_FDR05"].sum()
            ),
            "significant_concordant":int(
                matched["significant_concordant"].sum()
            ),
            "spearman_rho_descriptive":rho
        })

z = pd.concat(records,ignore_index=True)
s = pd.DataFrame(summaries)

assert len(z)==2720
assert len(s)==112

outside = z.loc[~boolean(z["IFN224_member"])]
priority = z.loc[z["strict_priority_candidate"]]

assert len(outside)==1968
assert len(priority)==160

save(z,"FROZEN170_EXTERNAL_VALIDATION.tsv")
save(s,"EXTERNAL_VALIDATION_SUMMARY.tsv")
save(outside,"FROZEN123_EXTERNAL_VALIDATION.tsv")
save(priority,"STRICT10_EXTERNAL_VALIDATION.tsv")

focused = z.loc[z["frozen_gene_symbol"].isin([
    "TIMD4","IFI27","IFI44",
    "HERC5","OTOF","PHF11"
])]

save(focused,"FOCUSED_EXTERNAL_GENE_EVIDENCE.tsv")

print("=== MODEL RESULTS ===")

audit = read(OUT/"VALIDATION_MODEL_AUDIT.tsv")

assert len(audit)==16
assert audit["status"].eq("PASS").all()

print(audit.to_string(index=False))

print("\n=== FROZEN170 CONCORDANCE ===")

print(
    s.loc[s["subset"].eq("ALL170")]
    .to_string(index=False)
)

print("\n=== OUTSIDE IFN224 ===")

print(
    s.loc[s["subset"].eq("OUTSIDE_IFN224")]
    .to_string(index=False)
)

print("\n=== STRICT PRIORITY CANDIDATES ===")

print(
    s.loc[s["subset"].eq("STRICT_PRIORITY10")]
    .to_string(index=False)
)

print("\n=== TIMD4 ===")

print(
    focused.loc[
        focused["frozen_gene_symbol"].eq("TIMD4"),[
            "dataset","study","model",
            "measurable","effect","adj.P.Val",
            "direction_evaluable",
            "direction_concordant"
        ]
    ].to_string(index=False)
)

# Reverify protected scientific sources.

B1 = ROOT/(
    "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

protected = read(B1/"PROTECTED_SOURCE_SHA256.tsv")

for r in protected.itertuples():

    h = hashlib.sha256()

    with (ROOT/r.path).open("rb") as f:
        for block in iter(lambda:f.read(1048576),b""):
            h.update(block)

    assert h.hexdigest()==r.sha256, r.path

summary = {
    "GSE73072_primary_models":7,
    "GSE73072_sensitivity_models":7,
    "GSE157240_exploratory_models":2,
    "total_models":len(registry),
    "genome_wide_tested_records":int(
        audit["features_tested"].sum()
    ),
    "frozen170_records":len(z),
    "outside_IFN224_records":len(outside),
    "strict_priority_records":len(priority),
    "strict_priority_candidates":10,
    "protected_sources_verified":len(protected),
    "cross_study_pathogen_causal_claim":False,
    "independent_IFN_conditional_replication_claim":False,
    "GSE157240_confirmatory_claim":False,
    "frozen170_modified":False,
    "status":"VALIDATION_ANALYSIS_PASS"
}

(OUT/"FINAL_SUMMARY.json").write_text(
    json.dumps(summary,indent=2)+"\n"
)

p = REC/"CORRECTION_REGISTER.json"
correction = json.loads(p.read_text())
correction["status"] = "RESOLVED"
p.write_text(json.dumps(correction,indent=2)+"\n")

print("\n=== FINAL SUMMARY ===")
print(json.dumps(summary,indent=2))
