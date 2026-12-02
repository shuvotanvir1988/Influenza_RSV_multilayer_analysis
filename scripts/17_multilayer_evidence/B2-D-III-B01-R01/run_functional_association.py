from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import spearmanr, rankdata, mannwhitneyu
from scipy.stats import false_discovery_control

def multipletests(pvals, method="fdr_bh"):
    if method != "fdr_bh":
        raise ValueError("Only BH correction is supported")
    adjusted = false_discovery_control(pvals, method="bh")
    return None, adjusted, None, None

import hashlib
import json

ROOT = Path.cwd()
OUT = ROOT / "runtime_test_logs/B2-D-III-B01-R01"
B1 = ROOT / (
    "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

def read(p):
    return pd.read_csv(p, sep="\t", low_memory=False)

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda: f.read(1048576), b""):
            h.update(b)
    return h.hexdigest()

def ids(x):
    return pd.to_numeric(x, errors="coerce").astype("Int64")

print("=== 1. TARGETED REGULATORY DIAGNOSIS ===")

F5 = ROOT / "results/figure5_influenza_centered/tables"

a = read(F5 / "Figure5_frozen37_regulatory_drivers.tsv")
b = read(F5 / "Figure5_frozen13_pathogen_biased_drivers.tsv")

tf37 = set(a.TF.dropna().astype(str))
tf13 = set(b.TF.dropna().astype(str))

print("Frozen37 unique:", len(tf37))
print("Pathogen13 unique:", len(tf13))
print("Frozen37 duplicates:",
      a.loc[a.TF.duplicated(False), "TF"].tolist())
print("Pathogen13 duplicates:",
      b.loc[b.TF.duplicated(False), "TF"].tolist())
print("Pathogen13 outside Frozen37:", sorted(tf13-tf37))

net = read(ROOT / (
    "results/regulatory_driver_analysis/design/"
    "COLLECTRI_HUMAN_FROZEN_v1.0.tsv.gz"
))

print("Network columns:", list(net.columns))
print("Frozen37 absent from network:",
      sorted(tf37-set(net.source)))
print("Pathogen13 absent from network:",
      sorted(tf13-set(net.source)))

pd.DataFrame([
    {
        "TF": tf,
        "frozen37": tf in tf37,
        "pathogen13": tf in tf13,
        "network_targets":
            net.loc[net.source.eq(tf), "target"].nunique()
    }
    for tf in sorted(tf37 | tf13)
]).to_csv(
    OUT / "REGULATORY_MEMBERSHIP_DIAGNOSIS.tsv",
    sep="\t", index=False
)

print("\n=== 2. FUNCTIONAL SCREEN ENDPOINTS ===")

f = read(B1 / "evidence/B1-G/FUNCTIONAL_SCREEN_MEMBERSHIP.tsv")
f["entrez_id"] = ids(f.entrez_id)
f["score_value"] = pd.to_numeric(
    f.score_value, errors="coerce"
)

endpoint = (
    f.groupby(["source", "sheet", "score"], dropna=False)
    .agg(
        records=("entrez_id", "size"),
        unique_genes=("entrez_id", "nunique"),
        finite_scores=("score_value", "count"),
        minimum=("score_value", "min"),
        maximum=("score_value", "max")
    )
    .reset_index()
)

print(endpoint.to_string(index=False))

endpoint.to_csv(
    OUT / "FUNCTIONAL_ENDPOINT_REGISTRY.tsv",
    sep="\t", index=False
)

print("\n=== 3. STRICT CLINICAL BACKGROUNDS ===")

bg = read(B1 / "evidence/B1-G/CLINICAL_BACKGROUND_MEMBERSHIP.tsv")
bg["entrez_id"] = ids(bg.entrez_id)

ifn = read(B1 / "FROZEN_ORIGINAL_IFN224_REFERENCE.tsv")
ifn_ids = set(ids(ifn.current_entrez_id).dropna())

A = ROOT / (
    "runtime_test_logs/B2-D-I/"
    "STRICT118_OUTSIDE_IFN224_MEMBERSHIP.tsv"
)

strict118 = read(A)
print("Strict118 columns:", list(strict118.columns))

DE = ROOT / (
    "results/DS001_GSE38900/"
    "differential_expression/tables"
)

contrasts = {
    "flu": "GPL6884_InfluenzaA_vs_control",
    "rsv6884": "GPL6884_RSV_acute_vs_control",
    "rsv10558": "GPL10558_RSV_acute_vs_control",
    "flu_vs_rsv": "GPL6884_InfluenzaA_vs_RSVacute"
}

clinical = {}

for contrast, stem in contrasts.items():

    d = read(DE / f"{stem}_full_DE.tsv")
    d["entrez_id"] = ids(d.entrez_gene_id)

    eligible = set(
        bg.loc[bg.contrast.eq(contrast), "entrez_id"].dropna()
    )

    d = d[d.entrez_id.isin(eligible)].copy()
    d = d[~d.entrez_id.duplicated(False)]

    clinical[contrast] = d[
        ["entrez_id", "gene_symbol", "logFC", "t", "adj.P.Val"]
    ].copy()

    print(contrast, len(d), "strict clinical genes")

print("\n=== 4. FREEZE ENDPOINT SELECTION RULES ===")

protocol = {
    "primary_IAV_endpoint": "Secondary screen / screen p",
    "IAV_strength": "negative_log10_p",
    "clinical_strength": "absolute_moderated_t",
    "RSV_endpoint_policy":
        "Separate positive and negative selection p or rank endpoints",
    "duplicate_policy":
        "Exclude ambiguous duplicate Entrez records",
    "minimum_intersection": 1000,
    "primary_association": "Spearman",
    "IFN_sensitivity": "exclude_original_IFN224",
    "FDR_family":
        "All executed screen-contrast tests within each analysis scope",
    "interpretation":
        "Association, not causal or directional validation"
}

(OUT / "M3_EXECUTION_PROTOCOL.json").write_text(
    json.dumps(protocol, indent=2) + "\n"
)

print("\n=== 5. EXECUTE GENOME-WIDE ASSOCIATIONS ===")

results = []
skipped = []
gene_tables = []

for (source, sheet, score), g in f.groupby(
    ["source", "sheet", "score"]
):

    source_text = str(source).lower()
    score_text = str(score).lower().strip()
    sheet_text = str(sheet).lower()

    is_iav = "iav" in source_text
    is_rsv = "rsv" in source_text

    if is_iav:
        if not (
            sheet_text == "secondary screen"
            and score_text == "screen p"
        ):
            continue
        metric = "p"

    elif is_rsv:

        # Keep selection endpoints separate.
        label = sheet_text + " " + score_text

        directional = any(
            x in label for x in [
                "positive", "negative", "pos", "neg"
            ]
        )

        if not directional:
            skipped.append({
                "source": source,
                "sheet": sheet,
                "score": score,
                "reason": "Direction not explicit"
            })
            continue

        if "rank" in score_text:
            metric = "rank"
        elif (
            "p-value" in score_text
            or "pvalue" in score_text
            or score_text.endswith("|p")
            or score_text.endswith(" p")
            or score_text == "p"
        ):
            metric = "p"
        else:
            continue
    else:
        continue

    g = g.dropna(subset=["entrez_id", "score_value"])
    g = g[np.isfinite(g.score_value)]
    g = g[~g.entrez_id.duplicated(False)].copy()

    if metric == "p":

        if not g.score_value.between(0, 1).all():
            continue

        g["functional_strength"] = -np.log10(
            g.score_value.clip(lower=np.finfo(float).tiny)
        )

    else:

        if not (g.score_value >= 1).all():
            continue

        g["functional_strength"] = -g.score_value

    eligible_contrasts = (
        ["flu"] if is_iav
        else ["rsv6884", "rsv10558"]
    )

    for contrast in eligible_contrasts:

        merged = clinical[contrast].merge(
            g[["entrez_id", "functional_strength"]],
            on="entrez_id",
            validate="one_to_one"
        )

        merged = merged.dropna(
            subset=["t", "logFC", "functional_strength"]
        )

        merged["clinical_strength"] = merged.t.abs()

        for scope in ["ALL", "EXCLUDE_IFN224"]:

            d = merged.copy()

            if scope == "EXCLUDE_IFN224":
                d = d[~d.entrez_id.isin(ifn_ids)]

            if len(d) < 1000:

                skipped.append({
                    "source": source,
                    "sheet": sheet,
                    "score": score,
                    "reason":
                        f"{contrast}/{scope}: insufficient coverage"
                })
                continue

            rho, p = spearmanr(
                d.clinical_strength,
                d.functional_strength
            )

            results.append({
                "source": source,
                "sheet": sheet,
                "score": score,
                "contrast": contrast,
                "scope": scope,
                "genes": len(d),
                "spearman_rho": rho,
                "P": p
            })

        merged["source"] = source
        merged["sheet"] = sheet
        merged["score"] = score
        merged["contrast"] = contrast

        gene_tables.append(merged)

r = pd.DataFrame(results)

assert not r.empty, "No eligible association tests"

r["FDR"] = np.nan

for scope, ix in r.groupby("scope").groups.items():

    valid = r.loc[ix, "P"].notna()
    use = r.loc[ix].index[valid]

    if len(use):
        r.loc[use, "FDR"] = multipletests(
            r.loc[use, "P"],
            method="fdr_bh"
        )[1]

r.to_csv(
    OUT / "GENOMEWIDE_FUNCTIONAL_ASSOCIATIONS.tsv",
    sep="\t", index=False
)

pd.concat(gene_tables, ignore_index=True).to_csv(
    OUT / "GENOMEWIDE_FUNCTIONAL_GENE_EVIDENCE.tsv.gz",
    sep="\t", index=False,
    compression={"method": "gzip", "mtime": 0}
)

pd.DataFrame(skipped).to_csv(
    OUT / "ENDPOINT_LIMITATIONS.tsv",
    sep="\t", index=False
)

print(r.to_string(index=False))

print("\n=== 6. PROTECTED SOURCE VERIFICATION ===")

protected = read(B1 / "PROTECTED_SOURCE_SHA256.tsv")

for row in protected.itertuples(index=False):
    assert sha(ROOT / row.path) == row.sha256

summary = {
    "status": "FUNCTIONAL_ASSOCIATION_EXECUTION_COMPLETE",
    "genomewide_association_tests": len(r),
    "significant_associations": int((r.FDR < 0.05).sum()),
    "screen_endpoints_tested": int(
        r[["source", "sheet", "score"]]
        .drop_duplicates().shape[0]
    ),
    "regulatory_membership_discrepancy":
        sorted(tf13-tf37),
    "protected_sources_verified": len(protected),
    "frozen_sources_modified": 0,
    "M3_complete": False,
    "M6_complete": False
}

(OUT / "FINAL_SUMMARY.json").write_text(
    json.dumps(summary, indent=2) + "\n"
)

with (OUT / "OUTPUT_SHA256.txt").open("w") as h:

    for p in sorted(OUT.iterdir()):
        if p.is_file() and p.name not in {
            "OUTPUT_SHA256.txt", "EXECUTION.log"
        }:
            h.write(f"{sha(p)}  {p.name}\n")

print("\n=== FINAL SUMMARY ===")
print(json.dumps(summary, indent=2))
print("\n=== B2-D-III-B01-R01 COMPLETE ===")
