from pathlib import Path
from datetime import datetime, timezone
import hashlib
import subprocess
import json
import numpy as np
import pandas as pd

ROOT = Path.cwd()
LOG = ROOT/"runtime_test_logs"
OUT = LOG/"B2-B-III-B"
PRIMARY = LOG/"B2-B-II"
ACCEPTED = LOG/"B2-B-II-R03"
ALT = LOG/"B2-B-III-A"

def read(p):
    return pd.read_csv(
        p,sep="\t",
        dtype={
            "gene_symbol":str,
            "entrez_gene_id":str,
            "probe_id":str
        }
    )

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""):
            h.update(b)
    return h.hexdigest()

def save(df,name):
    df.to_csv(OUT/name,sep="\t",index=False)

def boolean(s):
    x = s.astype(str).str.lower()
    assert x.isin(["true","false"]).all()
    return x.eq("true")

audit = read(OUT/"SELF_EXCLUSION_MODEL_AUDIT.tsv")
replay = read(OUT/"PRIMARY_REPLAY_AUDIT.tsv")
feature = read(OUT/"GENE_SPECIFIC_EXCLUSION_AUDIT.tsv")

assert len(audit)==4
assert len(replay)==24
assert replay["discrepancies"].sum()==0
assert len(feature)==440
assert feature["rank"].eq(feature["coefficients"]).all()

arch = read(
    LOG/"B2-A-05/FROZEN170_IFN_GENE_LEVEL_REGISTRY.tsv"
)

assert len(arch)==170

for c in ["IFN224_member","common_background_eligible"]:
    arch[c] = boolean(arch[c])

assert arch["IFN224_member"].sum()==47

keys = ["gene_symbol","entrez_gene_id","probe_id"]
metrics = ["logFC","t","P.Value","adj.P.Val","B"]

genome = []
frozen = []
summaries = []

def summarize(df,contrast,stratum):

    baseline = df.loc[df["original_significant"]]
    primary = df.loc[df["primary_retained"]]

    return {
        "contrast":contrast,
        "stratum":stratum,
        "genes":len(df),
        "reference_features_excluded":int(
            df["reference_feature_excluded"].sum()
        ),
        "original_FDR05":len(baseline),
        "primary_FDR05":int(
            df["primary_significant"].sum()
        ),
        "self_exclusion_FDR05":int(
            df["exclusion_significant"].sum()
        ),
        "original_direction_and_FDR_retained":int(
            df["exclusion_retained"].sum()
        ),
        "primary_retained_genes":len(primary),
        "primary_retention_preserved":int(
            primary["exclusion_retained"].sum()
        ),
        "primary_retention_lost":int(
            (~primary["exclusion_retained"]).sum()
        ),
        "retention_gained_vs_primary":int(
            (
                ~df["primary_retained"] &
                df["exclusion_retained"]
            ).sum()
        ),
        "median_absolute_logFC_change":(
            df["logFC_exclusion"]-
            df["logFC_primary"]
        ).abs().median()
    }

for row in audit.itertuples(index=False):

    c = row.contrast

    original = read(
        PRIMARY/f"{c}_ORIGINAL_REPLAY.tsv"
    )

    primary = read(
        PRIMARY/f"{c}_IFN220_CONDITIONAL.tsv"
    )

    exclusion = read(OUT/row.file)

    def renamed(df,label):
        return df[keys+metrics].rename(columns={
            m:f"{m}_{label}" for m in metrics
        })

    for df in [original,primary,exclusion]:
        assert len(df)==row.genes
        assert not df.duplicated(keys).any()

    d = renamed(original,"original").merge(
        renamed(primary,"primary"),
        on=keys,validate="one_to_one"
    ).merge(
        renamed(exclusion,"exclusion"),
        on=keys,validate="one_to_one"
    ).merge(
        exclusion[keys+["reference_feature_excluded"]],
        on=keys,validate="one_to_one"
    )

    assert len(d)==row.genes

    d["reference_feature_excluded"] = boolean(
        d["reference_feature_excluded"]
    )

    assert d["reference_feature_excluded"].sum()==220

    d.insert(0,"platform",row.platform)
    d.insert(1,"contrast",c)

    for label in ["original","primary","exclusion"]:
        assert np.isfinite(d[f"logFC_{label}"]).all()
        assert np.isfinite(d[f"adj.P.Val_{label}"]).all()

        d[f"{label}_significant"] = (
            d[f"adj.P.Val_{label}"].lt(0.05)
        )

    for label in ["primary","exclusion"]:

        d[f"{label}_retained"] = (
            d["original_significant"] &
            d[f"{label}_significant"] &
            np.sign(d["logFC_original"]).eq(
                np.sign(d[f"logFC_{label}"])
            ) &
            d["logFC_original"].ne(0) &
            d[f"logFC_{label}"].ne(0)
        )

    d["self_exclusion_logFC_change"] = (
        d["logFC_exclusion"]-d["logFC_primary"]
    )

    nonreference = ~d["reference_feature_excluded"]

    assert np.allclose(
        d.loc[nonreference,"logFC_primary"],
        d.loc[nonreference,"logFC_exclusion"],
        atol=1e-8,rtol=1e-7
    )

    genome.append(d)

    for label,subset in [
        ("GENOME_WIDE",d),
        ("REFERENCE220_FEATURES",d.loc[~nonreference]),
        ("NONREFERENCE_FEATURES",d.loc[nonreference])
    ]:
        summaries.append(summarize(subset,c,label))

    f = arch[[
        "frozen_gene_symbol",
        "architecture_class",
        "IFN224_member",
        "common_background_eligible"
    ]].merge(
        d,
        left_on="frozen_gene_symbol",
        right_on="gene_symbol",
        validate="one_to_one"
    )

    assert len(f)==170

    frozen.append(f)

    strata = {
        "ALL_170":f,
        "Shared core":f.loc[
            f["architecture_class"].eq("Shared core")
        ],
        "Influenza-amplified":f.loc[
            f["architecture_class"].eq("Influenza-amplified")
        ],
        "RSV-amplified":f.loc[
            f["architecture_class"].eq("RSV-amplified")
        ],
        "IFN224_members":f.loc[f["IFN224_member"]],
        "Outside_IFN224":f.loc[~f["IFN224_member"]],
        "Strict_common_165":f.loc[
            f["common_background_eligible"]
        ],
        "Outside_IFN224_strict_118":f.loc[
            ~f["IFN224_member"] &
            f["common_background_eligible"]
        ]
    }

    for label,subset in strata.items():
        summaries.append(summarize(subset,c,label))

genome = pd.concat(genome,ignore_index=True)
frozen = pd.concat(frozen,ignore_index=True)
summary = pd.DataFrame(summaries)

assert len(genome)==107746
assert len(frozen)==680
assert len(summary)==44

reference = genome.loc[
    genome["reference_feature_excluded"]
]

assert len(reference)==880

save(genome,"GENOME_WIDE_SELF_EXCLUSION.tsv")
save(reference,"REFERENCE220_SELF_EXCLUSION.tsv")
save(frozen,"FROZEN170_SELF_EXCLUSION.tsv")
save(summary,"SELF_EXCLUSION_SUMMARY.tsv")

# ==================================================
# 4. Integrate previous four-model robustness
# ==================================================

robust = read(ALT/"CROSS_IFN_MODEL_ROBUSTNESS.tsv")

robust["retained_all_four_IFN_models"] = boolean(
    robust["retained_all_four_IFN_models"]
)

integrated = robust.merge(
    frozen[[
        "frozen_gene_symbol",
        "contrast",
        "reference_feature_excluded",
        "logFC_primary",
        "logFC_exclusion",
        "adj.P.Val_primary",
        "adj.P.Val_exclusion",
        "exclusion_retained"
    ]],
    on=["frozen_gene_symbol","contrast"],
    validate="one_to_one"
)

assert len(integrated)==680

integrated["retained_all_four_plus_self_exclusion"] = (
    integrated["retained_all_four_IFN_models"] &
    integrated["exclusion_retained"]
)

save(
    integrated,
    "INTEGRATED_IFN_ROBUSTNESS.tsv"
)

direct = integrated.loc[
    integrated["contrast"].eq("flu_vs_rsv") &
    integrated["retained_all_four_plus_self_exclusion"]
]

save(direct,"ROBUST_DIRECT_PATHOGEN_CANDIDATES.tsv")

focus = frozen.loc[
    frozen["frozen_gene_symbol"].isin([
        "IFI27","IFI44","TIMD4",
        "HERC5","OTOF","PHF11"
    ])
]

save(focus,"FOCUSED_CANDIDATE_SENSITIVITY.tsv")

print("\n=== GENOME-WIDE SELF-EXCLUSION ===")

print(summary.loc[
    summary["stratum"].eq("GENOME_WIDE")
].to_string(index=False))

print("\n=== REFERENCE FEATURE SENSITIVITY ===")

print(summary.loc[
    summary["stratum"].eq("REFERENCE220_FEATURES")
].to_string(index=False))

print("\n=== FROZEN ARCHITECTURE SENSITIVITY ===")

print(summary.loc[
    summary["stratum"].isin([
        "ALL_170",
        "IFN224_members",
        "Outside_IFN224"
    ])
].to_string(index=False))

print("\n=== INTEGRATED DIRECT PATHOGEN CANDIDATES ===")

print(direct[[
    "frozen_gene_symbol",
    "architecture_class",
    "IFN224_member",
    "common_background_eligible",
    "reference_feature_excluded",
    "logFC_primary",
    "logFC_exclusion",
    "adj.P.Val_exclusion"
]].to_string(index=False))

print("\n=== FOCUSED CANDIDATE RESULTS ===")

print(focus[[
    "frozen_gene_symbol",
    "contrast",
    "reference_feature_excluded",
    "logFC_primary",
    "logFC_exclusion",
    "adj.P.Val_primary",
    "adj.P.Val_exclusion",
    "exclusion_retained"
]].to_string(index=False))

# ==================================================
# 5. Final integrity verification
# ==================================================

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
    (PRIMARY,"PROTOCOL_SHA256.txt"),
    (ACCEPTED,"OUTPUT_SHA256.txt"),
    (ALT,"OUTPUT_SHA256.txt"),
    (OUT,"PROTOCOL_SHA256.txt")
]:
    subprocess.run(
        ["sha256sum","-c",manifest,"--quiet"],
        cwd=directory,check=True
    )

for registry in [
    PRIMARY/"VERIFIED_INPUT_SHA256.tsv",
    ACCEPTED/"COMPLETED_DE_SOURCE_SHA256.tsv",
    B1/"PROTECTED_SOURCE_SHA256.tsv"
]:
    for row in read(registry).itertuples(index=False):
        assert sha(ROOT/row.path)==row.sha256

aliases = read(
    OUT/"ADDITIONAL_SAME_ENTREZ_FEATURES.tsv"
)

final = {
    "task":"B2-B-III-B",
    "utc":datetime.now(timezone.utc).isoformat(),
    "self_exclusion_protocol_frozen":True,
    "primary_replay_numeric_comparisons":24,
    "primary_replay_discrepancies":0,
    "reference_feature_fits":len(feature),
    "reference_contrast_records":len(reference),
    "genome_wide_records":len(genome),
    "frozen_architecture_records":len(frozen),
    "summary_records":len(summary),
    "integrated_robustness_records":len(integrated),
    "robust_direct_pathogen_candidates":len(direct),
    "additional_same_entrez_features":len(aliases),
    "protected_sources_verified":4,
    "protected_sources_modified":0,
    "frozen_architecture_modified":False,
    "self_inclusion_sensitivity_complete":True,
    "sample_influence_complete":False,
    "github_sync_verified":False,
    "biological_IFN_independence_claim_authorized":False,
    "status":"SELF_INCLUSION_SENSITIVITY_COMPLETE"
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

print("\nB2_B_08=PASS")
print("B2_B_III_B=PASS")
