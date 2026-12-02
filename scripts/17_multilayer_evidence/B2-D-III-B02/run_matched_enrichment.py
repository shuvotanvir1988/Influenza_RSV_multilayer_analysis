from pathlib import Path
from itertools import combinations
from collections import Counter
import hashlib
import json

import numpy as np
import pandas as pd
from scipy.stats import rankdata, false_discovery_control

ROOT = Path.cwd()
OUT = ROOT / "runtime_test_logs/B2-D-III-B02"

B1 = ROOT / (
    "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

PREV = ROOT / "runtime_test_logs/B2-D-III-B01-R01"

N_PERM = 10000
SEED = 20261201
rng = np.random.default_rng(SEED)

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

def ids(x):
    return pd.to_numeric(x, errors="coerce").astype("Int64")

print("=== 1. VERIFY PROTECTED SOURCES ===", flush=True)

protected = read(B1 / "PROTECTED_SOURCE_SHA256.tsv")

for r in protected.itertuples(index=False):
    assert sha(ROOT / r.path) == r.sha256
    print("VERIFIED", r.path)

print("\n=== 2. LOAD FROZEN MEMBERSHIPS ===", flush=True)

F5 = ROOT / "results/figure5_influenza_centered/tables"

d37 = read(F5 / "Figure5_frozen37_regulatory_drivers.tsv")
d13 = read(F5 / "Figure5_frozen13_pathogen_biased_drivers.tsv")

tf37 = set(d37.TF)
tf13 = set(d13.TF)
tf_all = sorted(tf37 | tf13)

assert len(tf37) == 37
assert len(tf13) == 13
assert len(tf_all) == 42
assert len(tf37 & tf13) == 8

net = read(ROOT / (
    "results/regulatory_driver_analysis/design/"
    "COLLECTRI_HUMAN_FROZEN_v1.0.tsv.gz"
))

edges = net[["source", "target"]].drop_duplicates()

degree = edges.groupby("target").source.nunique()

regulons = {
    tf: set(edges.loc[edges.source.eq(tf), "target"])
    for tf in tf_all
}

assert all(len(v) > 0 for v in regulons.values())

ifn = read(B1 / "FROZEN_ORIGINAL_IFN224_REFERENCE.tsv")
ifn_ids = set(ids(ifn.current_entrez_id).dropna())

A = ROOT / (
    "results/figure2_influenza_centered/"
    "frozen_submission_v5/tables/"
    "Figure2C_v8_replicated_170_gene_architecture.tsv"
)

arch = read(A)

assert len(arch) == 170
assert arch.gene_symbol.nunique() == 170

print("Architecture classes:")
print(arch.architecture_class.value_counts().to_string())

groups = {"ALL170": set(arch.gene_symbol)}

for label, g in arch.groupby("architecture_class"):
    groups[str(label)] = set(g.gene_symbol)

strict118 = read(ROOT / (
    "runtime_test_logs/B2-D-I/"
    "STRICT118_OUTSIDE_IFN224_MEMBERSHIP.tsv"
))

assert len(strict118) == 118

strict_ids = set(
    ids(strict118.current_entrez_id).dropna()
)

print("Unique regulators:", len(tf_all))
print("Architecture groups:", list(groups))
print("Strict outside-reference genes:", len(strict_ids))

membership = pd.DataFrame([
    {
        "TF": tf,
        "frozen37": tf in tf37,
        "pathogen_biased13": tf in tf13,
        "network_targets": len(regulons[tf])
    }
    for tf in tf_all
])

save(membership, "REGULATORY42_MEMBERSHIP.tsv")

print("\n=== 3. FREEZE EXECUTION SPECIFICATION ===", flush=True)

protocol = {
    "seed": SEED,
    "permutations": N_PERM,
    "architecture_test": "mean_functional_percentile",
    "architecture_null": "size_matched_measured_background",
    "regulatory_test": "mean_functional_percentile",
    "regulatory_null": "size_and_target_degree_stratum_matched",
    "minimum_regulon_targets": 10,
    "minimum_architecture_genes": 2,
    "degree_bins": [0, 1, 2, 4, 8, 16, 32, "inf"],
    "sampling": "without_replacement",
    "empirical_P": "(1+number_null_ge_observed)/(N+1)",
    "alternative": "greater_functional_rank_strength",
    "FDR": "BH_separately_by_module_and_scope",
    "regulatory_membership": {
        "frozen37": 37,
        "pathogen13": 13,
        "intersection": 8,
        "union": 42
    },
    "IFN_sensitivity": "exclude_original_IFN224_by_Entrez",
    "regulatory_sign_inference": False,
    "independent_validation_claim": False,
    "causal_claim": False
}

(OUT / "MATCHED_ENRICHMENT_PROTOCOL.json").write_text(
    json.dumps(protocol, indent=2) + "\n"
)

print("\n=== 4. LOAD QUALIFIED FUNCTIONAL MEASUREMENTS ===",
      flush=True)

data = read(
    PREV / "GENOMEWIDE_FUNCTIONAL_GENE_EVIDENCE.tsv.gz"
)

data["entrez_id"] = ids(data.entrez_id)

required = {
    "entrez_id", "gene_symbol", "functional_strength",
    "source", "sheet", "score", "contrast"
}

assert required <= set(data.columns)

contexts = ["source", "sheet", "score", "contrast"]

assert data.groupby(contexts).ngroups == 9

print("Gene-context records:", len(data))
print("Screen-contrast contexts:", data.groupby(contexts).ngroups)

print("\n=== 5. PERMUTATION FUNCTIONS ===", flush=True)

def random_sums(pool, k):
    pool = np.asarray(pool, dtype=float)
    n = len(pool)

    assert 0 <= k <= n

    if k == 0:
        return np.zeros(N_PERM)

    if k == n:
        return np.full(N_PERM, pool.sum())

    # Sampling the complement reduces runtime.
    if k > n // 2:
        return pool.sum() - random_sums(pool, n-k)

    result = np.empty(N_PERM)

    # Each replicate is sampled without replacement.
    for i in range(N_PERM):
        ix = rng.choice(n, size=k, replace=False)
        result[i] = pool[ix].sum()

    return result

def summarize(observed, null):

    expected = float(np.mean(null))

    p = (
        1 + np.count_nonzero(null >= observed)
    ) / (N_PERM + 1)

    return {
        "observed_mean_percentile": float(observed),
        "null_mean_percentile": expected,
        "percentile_difference": float(observed-expected),
        "enrichment_ratio":
            float(observed/expected) if expected else np.nan,
        "empirical_P": float(p),
        "null_SD": float(np.std(null, ddof=1)),
        "permutations": N_PERM
    }

architecture_results = []
regulatory_results = []
coverage = []

print("\n=== 6. EXECUTE M3 AND M6 ===", flush=True)

for number, (key, g) in enumerate(
    data.groupby(contexts, sort=True), start=1
):

    context = dict(zip(contexts, key))

    print(
        f"\nCONTEXT {number}/9:",
        " | ".join(map(str, key)),
        flush=True
    )

    for scope in ["ALL", "EXCLUDE_IFN224"]:

        d = g.copy()

        d = d.dropna(subset=[
            "entrez_id", "gene_symbol",
            "functional_strength"
        ])

        d = d[np.isfinite(d.functional_strength)]

        if scope == "EXCLUDE_IFN224":
            d = d[~d.entrez_id.isin(ifn_ids)]

        assert not d.entrez_id.duplicated().any()

        # Avoid ambiguous symbol-level network matching.
        d = d[~d.gene_symbol.duplicated(False)].copy()

        d["functional_percentile"] = (
            rankdata(
                d.functional_strength,
                method="average"
            ) / len(d)
        )

        values = d.functional_percentile.to_numpy()

        null_cache = {}

        test_groups = {
            name: d.gene_symbol.isin(genes)
            for name, genes in groups.items()
        }

        if scope == "EXCLUDE_IFN224":
            test_groups["STRICT118_OUTSIDE_IFN224"] = (
                d.entrez_id.isin(strict_ids)
            )

        # M3: frozen architecture functional enrichment.
        for name, mask in test_groups.items():

            k = int(mask.sum())

            row = {
                **context,
                "scope": scope,
                "gene_set": name,
                "background_n": len(d),
                "measured_genes": k
            }

            if k < 2:

                architecture_results.append({
                    **row,
                    "status": "INSUFFICIENT_COVERAGE"
                })

                continue

            if k not in null_cache:
                null_cache[k] = random_sums(values, k)/k

            obs = d.loc[mask, "functional_percentile"].mean()

            architecture_results.append({
                **row,
                "status": "TESTED",
                **summarize(obs, null_cache[k])
            })

        # M6: restrict to measured network targets.
        z = d.copy()

        z["degree"] = (
            z.gene_symbol.map(degree)
            .fillna(0).astype(int)
        )

        z = z[z.degree > 0].copy()

        z["degree_stratum"] = pd.cut(
            z.degree,
            bins=[0, 1, 2, 4, 8, 16, 32, np.inf],
            labels=False,
            include_lowest=True
        ).astype(int)

        pools = {
            int(s): q.functional_percentile.to_numpy()
            for s, q in z.groupby("degree_stratum")
        }

        degree_cache = {}

        for tf in tf_all:

            targets = z[
                z.gene_symbol.isin(regulons[tf])
            ]

            k = len(targets)

            row = {
                **context,
                "scope": scope,
                "TF": tf,
                "frozen37": tf in tf37,
                "pathogen_biased13": tf in tf13,
                "network_targets": len(regulons[tf]),
                "measured_targets": k,
                "background_n": len(z)
            }

            if k < 10:

                regulatory_results.append({
                    **row,
                    "status": "INSUFFICIENT_COVERAGE"
                })

                continue

            counts = Counter(targets.degree_stratum)

            null_sum = np.zeros(N_PERM)

            for stratum, n in sorted(counts.items()):

                cache_key = (int(stratum), int(n))

                if cache_key not in degree_cache:

                    degree_cache[cache_key] = random_sums(
                        pools[int(stratum)],
                        int(n)
                    )

                null_sum += degree_cache[cache_key]

            null = null_sum/k
            obs = targets.functional_percentile.mean()

            regulatory_results.append({
                **row,
                "status": "TESTED",
                **summarize(obs, null)
            })

        coverage.append({
            **context,
            "scope": scope,
            "measured_background": len(d),
            "network_background": len(z),
            "IFN224_members": int(
                d.entrez_id.isin(ifn_ids).sum()
            )
        })

        print(
            " ", scope,
            "background:", len(d),
            "network:", len(z),
            "completed",
            flush=True
        )

    # Save intermediate results after each context.
    save(
        pd.DataFrame(architecture_results),
        "M3_ARCHITECTURE_ENRICHMENT_INTERMEDIATE.tsv"
    )

    save(
        pd.DataFrame(regulatory_results),
        "M6_REGULATORY_ENRICHMENT_INTERMEDIATE.tsv"
    )

print("\n=== 7. MULTIPLE TESTING CORRECTION ===", flush=True)

def adjust(records):

    d = pd.DataFrame(records)

    d["FDR"] = np.nan

    for scope, g in d.groupby("scope"):

        ix = g.index[
            g.status.eq("TESTED")
            & g.empirical_P.notna()
        ]

        if len(ix):

            d.loc[ix, "FDR"] = false_discovery_control(
                d.loc[ix, "empirical_P"].to_numpy(),
                method="bh"
            )

    d["FDR05"] = d.FDR.lt(0.05)

    return d

m3 = adjust(architecture_results)
m6 = adjust(regulatory_results)

save(m3, "M3_ARCHITECTURE_FUNCTIONAL_ENRICHMENT.tsv")
save(m6, "M6_DEGREE_MATCHED_REGULATORY_ENRICHMENT.tsv")
save(pd.DataFrame(coverage), "MEASURED_BACKGROUND_AUDIT.tsv")

print("\nM3 significant results:")

cols3 = [
    "sheet", "score", "contrast", "scope",
    "gene_set", "measured_genes",
    "enrichment_ratio", "empirical_P", "FDR"
]

print(
    m3.loc[m3.FDR05, cols3]
    .sort_values("FDR")
    .to_string(index=False)
)

print("\nM6 significant results:")

cols6 = [
    "sheet", "score", "contrast", "scope",
    "TF", "measured_targets",
    "enrichment_ratio", "empirical_P", "FDR"
]

print(
    m6.loc[m6.FDR05, cols6]
    .sort_values("FDR")
    .to_string(index=False)
)

print("\n=== 8. REGULON OVERLAP ===", flush=True)

overlap = []

for a, b in combinations(tf_all, 2):

    x, y = regulons[a], regulons[b]

    overlap.append({
        "TF1": a,
        "TF2": b,
        "TF1_targets": len(x),
        "TF2_targets": len(y),
        "shared_targets": len(x & y),
        "union_targets": len(x | y),
        "Jaccard": len(x & y)/len(x | y),
        "overlap_coefficient":
            len(x & y)/min(len(x), len(y))
    })

ov = pd.DataFrame(overlap)

assert len(ov) == 861

save(ov, "M6_REGULON_PAIRWISE_OVERLAP.tsv")

print("\nHighest regulon overlaps:")

print(
    ov.sort_values("Jaccard", ascending=False)
    .head(15).to_string(index=False)
)

print("\n=== 9. IFN-EXCLUSION SENSITIVITY ===", flush=True)

for label, d, key in [
    ("M3", m3, "gene_set"),
    ("M6", m6, "TF")
]:

    a = d[d.scope.eq("ALL")].copy()
    b = d[d.scope.eq("EXCLUDE_IFN224")].copy()

    fields = contexts + [key]

    keep = fields + [
        "status", "enrichment_ratio",
        "empirical_P", "FDR", "FDR05"
    ]

    sensitivity = a[keep].merge(
        b[keep],
        on=fields,
        how="outer",
        suffixes=("_ALL", "_EXCLUDE_IFN224"),
        validate="one_to_one"
    )

    sensitivity["significant_both"] = (
        sensitivity.FDR05_ALL.eq(True)
        & sensitivity.FDR05_EXCLUDE_IFN224.eq(True)
    )

    save(
        sensitivity,
        f"{label}_IFN_EXCLUSION_SENSITIVITY.tsv"
    )

    print(
        label,
        "significant in both scopes:",
        int(sensitivity.significant_both.sum())
    )

print("\n=== 10. FINAL INTEGRITY AND SUMMARY ===", flush=True)

for r in protected.itertuples(index=False):
    assert sha(ROOT / r.path) == r.sha256

summary = {
    "status": "MATCHED_ENRICHMENT_EXECUTION_COMPLETE",
    "M3_records": len(m3),
    "M3_tests": int(m3.status.eq("TESTED").sum()),
    "M3_FDR05": int(m3.FDR05.sum()),
    "M6_records": len(m6),
    "M6_tests": int(m6.status.eq("TESTED").sum()),
    "M6_FDR05": int(m6.FDR05.sum()),
    "regulators_evaluated": len(tf_all),
    "regulon_pairs": len(ov),
    "screen_contrast_contexts": 9,
    "permutations_per_test": N_PERM,
    "protected_sources_verified": len(protected),
    "frozen_sources_modified": 0,
    "signed_regulatory_validation_claim": False,
    "causal_claim_authorized": False,
    "independent_validation_claim_authorized": False
}

(OUT / "FINAL_SUMMARY.json").write_text(
    json.dumps(summary, indent=2) + "\n"
)

for p in OUT.glob("*_INTERMEDIATE.tsv"):
    p.unlink()

with (OUT / "OUTPUT_SHA256.txt").open("w") as h:

    for p in sorted(OUT.iterdir()):

        if p.is_file() and p.name not in {
            "OUTPUT_SHA256.txt", "EXECUTION.log"
        }:

            h.write(f"{sha(p)}  {p.name}\n")

print(json.dumps(summary, indent=2))

print("\n=== B2-D-III-B02 COMPLETE ===", flush=True)

