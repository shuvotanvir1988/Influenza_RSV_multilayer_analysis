from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import spearmanr, pearsonr
import hashlib
import json

ROOT = Path.cwd()
OUT = ROOT / "runtime_test_logs/B2-D-III-C"

BASE = ROOT / "results/rnaseq_validation"
VAL = BASE / "validation"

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

def save(d, name):
    d.to_csv(OUT / name, sep="\t", index=False)

print("=== 1. PROTECTED SOURCE VERIFICATION ===")

protected = read(B1 / "PROTECTED_SOURCE_SHA256.tsv")

for r in protected.itertuples(index=False):
    assert sha(ROOT / r.path) == r.sha256
    print("VERIFIED", r.path)

print("\n=== 2. RECOVER HISTORICAL RNA-SEQ EVIDENCE ===")

paths = {
    "master":
        VAL / "GSE155925_frozen170_validation_master.tsv",
    "summary":
        VAL / "GSE155925_frozen170_validation_summary.tsv",
    "raw_adjusted":
        VAL / "GSE155925_frozen170_raw_vs_adjusted_audit.tsv",
    "M0_reconciliation":
        VAL / "GSE155925_M0_direction_reconciliation.tsv",
    "model_sensitivity":
        VAL / "GSE155925_frozen170_model_sensitivity.tsv"
}

tables = {}
registry = []

for name, p in paths.items():

    assert p.is_file(), p

    d = read(p)
    tables[name] = d

    registry.append({
        "role": name,
        "path": str(p.relative_to(ROOT)),
        "rows": len(d),
        "sha256": sha(p)
    })

    print("\nSOURCE:", name)
    print("DIMENSIONS:", d.shape)
    print("COLUMNS:", list(d.columns))

print("\n=== 3. HISTORICAL MODEL SENSITIVITY ===")

s = tables["model_sensitivity"]

print(s.to_string(index=False))

save(s, "HISTORICAL_MODEL_SENSITIVITY.tsv")

print("\n=== 4. RECOMPUTE DIRECTION AND CORRELATION ===")

results = []

def compare(d, model, reference, effect):

    x = pd.to_numeric(d[reference], errors="coerce")
    y = pd.to_numeric(d[effect], errors="coerce")

    ok = np.isfinite(x) & np.isfinite(y)

    x = x[ok]
    y = y[ok]

    if len(x) < 3:
        return

    rho, sp = spearmanr(x, y)
    pr, pp = pearsonr(x, y)

    n = len(x)

    concordant = int(
        ((np.sign(x) == np.sign(y)) & (x != 0)).sum()
    )

    results.append({
        "model": model,
        "reference_field": reference,
        "RNAseq_effect_field": effect,
        "evaluable": n,
        "direction_concordant": concordant,
        "direction_fraction": concordant/n,
        "spearman_rho": rho,
        "spearman_p": sp,
        "pearson_r": pr,
        "pearson_p": pp
    })

d = tables["M0_reconciliation"]

assert not d.gene_symbol.duplicated().any()

for field in [
    "M0_DESeq2_log2FC",
    "normalized_mean_log2ratio"
]:
    compare(
        d,
        field,
        "microarray_RSV_logFC",
        field
    )

a = tables["raw_adjusted"]

for reference in [
    "microarray_RSV_GPL6884_logFC",
    "microarray_RSV_GPL10558_logFC"
]:
    for field in [
        "RNAseq_adjusted_log2FC",
        "RNAseq_unadjusted_VST_mean_difference",
        "RNAseq_unadjusted_VST_median_difference"
    ]:
        compare(a, field, reference, field)

print("\n=== 5. RECONSTRUCT M0-M3 MODEL COMPARISONS ===")

model_names = [
    "M0_unadjusted",
    "M1_age",
    "M2_batch",
    "M3_full"
]

mapping = d[
    ["gene_symbol", "gene_id", "microarray_RSV_logFC"]
].copy()

mapping["gene_id"] = mapping.gene_id.astype(str)

for model in model_names:

    filename = f"GSE155925_{model}_RSV_vs_negative.tsv"

    candidates = sorted(BASE.rglob(filename))

    if not candidates:
        print("MODEL_NOT_RECOVERED:", model)
        continue

    hashes = {sha(p) for p in candidates}

    assert len(hashes) == 1, (
        "Conflicting model copies", model, candidates
    )

    p = candidates[0]
    q = read(p)

    q["gene_id"] = q.gene_id.astype(str)

    assert not q.gene_id.duplicated().any()

    merged = mapping.merge(
        q[["gene_id", "log2FoldChange", "padj"]],
        on="gene_id",
        how="left",
        validate="many_to_one"
    )

    compare(
        merged,
        model,
        "microarray_RSV_logFC",
        "log2FoldChange"
    )

    save(
        merged,
        f"{model}_GENE_LEVEL_RECONCILIATION.tsv"
    )

    registry.append({
        "role": model,
        "path": str(p.relative_to(ROOT)),
        "rows": len(q),
        "sha256": sha(p)
    })

r = pd.DataFrame(results)

print("\n=== 6. HISTORICAL MANUSCRIPT MATCH ===")

r["matches_59_of_159"] = (
    r.evaluable.eq(159)
    & r.direction_concordant.eq(59)
)

r["matches_reported_rho"] = np.isclose(
    r.spearman_rho, 0.281,
    atol=0.001, rtol=0
)

r["matches_reported_p"] = np.isclose(
    r.spearman_p, 0.000329,
    atol=0.00001, rtol=0
)

r["complete_historical_match"] = (
    r.matches_59_of_159
    & r.matches_reported_rho
    & r.matches_reported_p
)

print(r.to_string(index=False))

save(r, "RNA_SEQ_NUMERICAL_RECONCILIATION.tsv")

save(
    pd.DataFrame(registry),
    "RNA_SEQ_SOURCE_AUTHORITY_REGISTRY.tsv"
)

print("\n=== 7. CONSOLIDATE M3 AND M6 RESULTS ===")

P = ROOT / "runtime_test_logs"

assoc = read(
    P / "B2-D-III-B01-R01/"
    "GENOMEWIDE_FUNCTIONAL_ASSOCIATIONS.tsv"
)

m3 = read(
    P / "B2-D-III-B02/"
    "M3_ARCHITECTURE_FUNCTIONAL_ENRICHMENT.tsv"
)

m6 = read(
    P / "B2-D-III-B02/"
    "M6_DEGREE_MATCHED_REGULATORY_ENRICHMENT.tsv"
)

ov = read(
    P / "B2-D-III-B02/"
    "M6_REGULON_PAIRWISE_OVERLAP.tsv"
)

assert len(assoc) == 18
assert len(m3) == 81
assert len(m6) == 756
assert len(ov) == 861

assert int(assoc.FDR.lt(0.05).sum()) == 6
assert int(m3.FDR.lt(0.05).sum()) == 0
assert int(m6.FDR.lt(0.05).sum()) == 0

consolidated = pd.DataFrame([
    {
        "analysis": "M3_genomewide_association",
        "tests": len(assoc),
        "FDR05": int(assoc.FDR.lt(0.05).sum())
    },
    {
        "analysis": "M3_architecture_enrichment",
        "tests": int(m3.status.eq("TESTED").sum()),
        "FDR05": int(m3.FDR.lt(0.05).sum())
    },
    {
        "analysis": "M6_degree_matched_enrichment",
        "tests": int(m6.status.eq("TESTED").sum()),
        "FDR05": int(m6.FDR.lt(0.05).sum())
    }
])

save(
    consolidated,
    "FINAL_FUNCTIONAL_REGULATORY_TEST_SUMMARY.tsv"
)

print(consolidated.to_string(index=False))

print("\n=== 8. FINAL INTEGRITY VERIFICATION ===")

for row in protected.itertuples(index=False):
    assert sha(ROOT / row.path) == row.sha256

for row in registry:
    assert sha(ROOT / row["path"]) == row["sha256"]

summary = {
    "status": "RNA_SEQ_RECONCILIATION_COMPLETE",
    "RNAseq_comparisons": len(r),
    "matches_historical_direction_count":
        int(r.matches_59_of_159.sum()),
    "matches_historical_correlation":
        int(r.matches_reported_rho.sum()),
    "complete_historical_matches":
        int(r.complete_historical_match.sum()),
    "functional_regulatory_tests":
        int(consolidated.tests.sum()),
    "functional_regulatory_FDR05":
        int(consolidated.FDR05.sum()),
    "regulon_overlap_comparisons": len(ov),
    "protected_sources_verified": len(protected),
    "DE_models_repeated": 0,
    "frozen_sources_modified": 0,
    "automatic_manuscript_value_replacement": False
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

print(json.dumps(summary, indent=2))

print("\n=== B2-D-III-C COMPLETE ===")
