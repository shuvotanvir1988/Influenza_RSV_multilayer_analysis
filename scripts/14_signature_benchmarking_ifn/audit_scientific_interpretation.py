from pathlib import Path
from datetime import datetime, timezone
import hashlib
import subprocess
import json
import numpy as np
import pandas as pd

ROOT = Path.cwd()
OUT = ROOT / "runtime_test_logs/B2-A-07"
LOG = ROOT / "runtime_test_logs"

BENCH = LOG / "B2-A-04B"
GENE = LOG / "B2-A-05"
SCORE = LOG / "B2-A-06B-R02"

FREEZE = (
    ROOT / "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

HIST = ROOT / "logs/session43/43.02B-02-03"

TOL = 1e-8

print("=== B2-A-07: SCIENTIFIC INTERPRETATION AUDIT ===")
print("UTC:", datetime.now(timezone.utc).isoformat())

def read(path):
    assert path.is_file(), f"Missing: {path}"
    return pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        keep_default_na=False
    )

def save(df, name):
    df.to_csv(
        OUT / name,
        sep="\t",
        index=False,
        float_format="%.17g"
    )

def sha(path):
    h = hashlib.sha256()

    with path.open("rb") as f:
        for block in iter(
            lambda: f.read(1048576), b""
        ):
            h.update(block)

    return h.hexdigest()

def load_json(path):
    assert path.is_file(), f"Missing: {path}"
    return json.loads(path.read_text())

def write_json(obj, name):
    (OUT / name).write_text(
        json.dumps(obj, indent=2) + "\n"
    )

def boolean(series):
    s = series.astype(str).str.strip().str.lower()

    assert set(s.unique()) <= {
        "true", "false", "1", "0"
    }, f"Unexpected boolean values: {s.unique()}"

    return s.isin(["true", "1"])

def verify_manifest(directory, manifest, label):
    result = subprocess.run(
        ["sha256sum", "-c", manifest],
        cwd=directory,
        text=True,
        capture_output=True
    )

    (OUT / f"{label}_VERIFICATION.txt").write_text(
        result.stdout + result.stderr
    )

    assert result.returncode == 0, (
        f"Manifest failure: {directory}"
    )

    print("PASS", label)

    return {
        "source": label,
        "directory": str(directory.relative_to(ROOT)),
        "manifest": manifest,
        "manifest_sha256": sha(directory / manifest),
        "status": "PASS"
    }

# ==================================================
# 1. Verify preceding analytical evidence
# ==================================================

print("\n=== 1. PRECEDING EVIDENCE INTEGRITY ===")

manifest_sources = [
    (
        FREEZE,
        "FREEZE_SHA256.txt",
        "BLOCK1"
    ),
    (
        BENCH,
        "OUTPUT_SHA256.txt",
        "B2_A_04B"
    ),
    (
        GENE,
        "OUTPUT_SHA256.txt",
        "B2_A_05"
    ),
    (
        LOG / "B2-A-06A",
        "OUTPUT_SHA256.txt",
        "B2_A_06A"
    ),
    (
        SCORE,
        "OUTPUT_SHA256.txt",
        "B2_A_06B_R02"
    ),
    (
        HIST,
        "OUTPUT_SHA256.txt",
        "HISTORICAL_DIRECTIONAL_EVIDENCE"
    )
]

manifest_records = []

for directory, manifest, label in manifest_sources:

    manifest_records.append(
        verify_manifest(directory, manifest, label)
    )

save(
    pd.DataFrame(manifest_records),
    "PRECEDING_MANIFEST_VERIFICATION.tsv"
)

protected = read(
    FREEZE / "PROTECTED_SOURCE_SHA256.tsv"
)

assert len(protected) == 4

for row in protected.itertuples(index=False):

    assert sha(ROOT / row.path) == row.sha256

    print("PASS", row.path)

benchmark_summary = load_json(
    BENCH / "FINAL_SUMMARY.json"
)

gene_summary = load_json(
    GENE / "FINAL_SUMMARY.json"
)

score_summary = load_json(
    SCORE / "FINAL_SUMMARY.json"
)

assert benchmark_summary["status"] == (
    "DESCRIPTIVE_BENCHMARKING_COMPLETE"
)

assert gene_summary["status"] == (
    "IFN_GENE_LEVEL_QUANTIFICATION_COMPLETE"
)

assert score_summary["status"] == (
    "IFN_SAMPLE_SCORING_COMPLETE"
)

assert score_summary["samples_verified"] == 241

assert score_summary[
    "maximum_absolute_reconstruction_error"
] <= TOL

assert score_summary["missing_scores"] == 0
assert score_summary["new_inferential_tests"] == 0
assert not score_summary["conditional_DE_performed"]

# ==================================================
# 2. Finalize correction provenance
# ==================================================

print("\n=== 2. CORRECTION PROVENANCE ===")

correction = load_json(
    SCORE / "CORRECTION_REGISTER.json"
)

assert correction["correction_id"] == (
    "B2-A-CORR-001"
)

original_producer = (
    LOG / "B2-A-06B/"
    "reconstruct_ifn_sample_scores.py"
)

corrected_producer = (
    SCORE / "reconstruct_ifn_sample_scores.py"
)

assert sha(original_producer) == (
    correction["original_producer_sha256"]
)

assert sha(corrected_producer) == (
    correction["corrected_producer_sha256"]
)

assert sha(corrected_producer) == (
    "7ea2d38fbcfb56b77a16efd434aedb19be"
    "8372cad3c1a10d25563d5f85039afb"
)

correction.update({
    "execution_verified": True,
    "execution_exit_status": 0,
    "samples_reconstructed": 241,
    "maximum_absolute_reconstruction_error":
        score_summary[
            "maximum_absolute_reconstruction_error"
        ],
    "platform_specific_correlations_reproduced":
        True,
    "protected_sources_verified": 4,
    "confirmed_frozen_scientific_result_changes": 0,
    "github_sync_verified": False,
    "status": "CORRECTED_EXECUTION_VERIFIED",
    "verification_utc":
        datetime.now(timezone.utc).isoformat()
})

write_json(
    correction,
    "FINALIZED_CORRECTION_REGISTER.json"
)

protocol = load_json(
    SCORE / "SCORING_PROTOCOL.json"
)

protocol.update({
    "platform_specific_reference":
        "Exact frozen historical gene-symbol, "
        "Entrez-ID and probe-ID membership",
    "platform_specific_ambiguous_mapping":
        "Enforce frozen platform eligibility; "
        "no retrospective probe substitution",
    "GPL6884_platform_specific_reference_genes":
        223,
    "GPL10558_platform_specific_reference_genes":
        221,
    "historical_membership_source":
        str((
            FREEZE / "evidence/B1-J-FINAL/"
            "PROVISIONAL_IFN_SCORE_MEMBERSHIP.tsv"
        ).relative_to(ROOT)),
    "correction_id": "B2-A-CORR-001",
    "execution_verified": True
})

write_json(
    protocol,
    "FINALIZED_IFN_SCORING_PROTOCOL.json"
)

print("Correction provenance: PASS")
print("Scoring protocol metadata: PASS")
print("Original source files modified: 0")

# ==================================================
# 3. Published signature benchmarking
# ==================================================

print("\n=== 3. PUBLISHED SIGNATURE BENCHMARKING ===")

prior = read(
    BENCH / "FROZEN170_PRIOR_REPORTING_REGISTRY.tsv"
)

assert len(prior) == 170
assert prior["frozen_gene_symbol"].is_unique

mejias = pd.to_numeric(
    prior["mejias_strict_signature_count"],
    errors="raise"
).gt(0)

rsv17 = boolean(
    prior["RSV_META2020_17_match"]
)

ifn224 = boolean(
    prior["IFN_ORIGINAL_224_match"]
)

published_strict = boolean(
    prior["any_published_strict_match"]
)

published_mapped = boolean(
    prior["any_published_mapped_match"]
)

assert mejias.sum() == 47
assert rsv17.sum() == 2
assert (mejias & rsv17).sum() == 1

assert np.array_equal(
    published_strict.to_numpy(),
    (mejias | rsv17).to_numpy()
)

assert published_strict.sum() == 48
assert published_mapped.sum() == 52

assert (
    published_mapped & ~published_strict
).sum() == 4

assert (~published_mapped).sum() == 118

assert ifn224.sum() == 47

prior["Mejias_strict_match"] = mejias
prior["RSV17_match"] = rsv17
prior["IFN224_match"] = ifn224
prior["published_strict_match"] = published_strict
prior["published_mapped_match"] = published_mapped

architecture_groups = {
    "ALL_170": prior,
    "Shared core": prior.loc[
        prior.architecture_class.eq("Shared core")
    ],
    "Influenza-amplified": prior.loc[
        prior.architecture_class.eq(
            "Influenza-amplified"
        )
    ],
    "RSV-amplified": prior.loc[
        prior.architecture_class.eq(
            "RSV-amplified"
        )
    ]
}

expected_counts = {
    "ALL_170": (170, 48, 47),
    "Shared core": (130, 18, 19),
    "Influenza-amplified": (37, 30, 28),
    "RSV-amplified": (3, 0, 0)
}

records = []

for architecture, g in architecture_groups.items():

    n = len(g)
    published_n = int(
        g["published_strict_match"].sum()
    )
    ifn_n = int(g["IFN224_match"].sum())

    assert (
        n, published_n, ifn_n
    ) == expected_counts[architecture]

    records.append({
        "architecture": architecture,
        "frozen_genes": n,
        "Mejias_strict_overlap":
            int(g["Mejias_strict_match"].sum()),
        "RSV17_overlap":
            int(g["RSV17_match"].sum()),
        "published_strict_overlap": published_n,
        "published_strict_overlap_pct":
            100 * published_n / n,
        "without_strict_published_match":
            n - published_n,
        "mapped_nonstrict_only": int((
            g["published_mapped_match"]
            & ~g["published_strict_match"]
        ).sum()),
        "without_any_mapped_match": int((
            ~g["published_mapped_match"]
        ).sum()),
        "IFN224_members": ifn_n,
        "IFN224_members_pct": 100 * ifn_n / n,
        "outside_IFN224": n - ifn_n,
        "novel_gene_claim_authorized": False,
        "enrichment_test_performed": False
    })

architecture = pd.DataFrame(records)

save(
    architecture,
    "CONSOLIDATED_ARCHITECTURE_EVIDENCE.tsv"
)

print(
    architecture.round(4).to_string(index=False)
)

# ==================================================
# 4. IFN membership robustness
# ==================================================

print("\n=== 4. IFN MEMBERSHIP ROBUSTNESS ===")

gene_registry = read(
    GENE / "FROZEN170_IFN_GENE_LEVEL_REGISTRY.tsv"
)

assert len(gene_registry) == 170

assert gene_registry[
    "frozen_gene_symbol"
].is_unique

merged = prior[[
    "frozen_gene_symbol",
    "architecture_class",
    "current_entrez_id",
    "IFN224_match"
]].merge(
    gene_registry[[
        "frozen_gene_symbol",
        "architecture_class",
        "current_entrez_id",
        "IFN224_member",
        "IFN220_member",
        "IFN_alpha_member",
        "IFN_gamma_member",
        "IFN_partition"
    ]],
    on=[
        "frozen_gene_symbol",
        "architecture_class",
        "current_entrez_id"
    ],
    validate="one_to_one"
)

assert len(merged) == 170

for column in [
    "IFN224_member",
    "IFN220_member",
    "IFN_alpha_member",
    "IFN_gamma_member"
]:
    merged[column] = boolean(merged[column])

assert (
    merged["IFN224_match"]
    == merged["IFN224_member"]
).all()

assert (
    merged["IFN224_member"]
    == merged["IFN220_member"]
).all()

assert merged["IFN224_member"].sum() == 47

assert (
    ~merged["IFN224_member"]
).sum() == 123

alpha = merged["IFN_alpha_member"]
gamma = merged["IFN_gamma_member"]

assert (alpha & ~gamma).sum() == 3
assert (gamma & ~alpha).sum() == 14
assert (alpha & gamma).sum() == 30

assert (
    alpha | gamma
).sum() == 47

common = boolean(
    prior["common_background_eligible"]
)

probe_flag = boolean(
    prior["probe_specificity_flag"]
)

assert common.sum() == 165
assert probe_flag.sum() == 2

modes = {
    "FULL_FROZEN170":
        pd.Series(True, index=prior.index),
    "STRICT_COMMON_BACKGROUND":
        common,
    "PROBE_SENSITIVITY":
        ~probe_flag,
    "COMMON_AND_PROBE_SENSITIVITY":
        common & ~probe_flag
}

robustness_records = []

for mode, mask in modes.items():

    g = prior.loc[mask]

    matched = int(g["IFN224_match"].sum())

    assert matched == 47

    robustness_records.append({
        "evaluation_mode": mode,
        "eligible_architecture_genes": len(g),
        "IFN224_members": matched,
        "outside_IFN224": len(g) - matched,
        "IFN224_membership_pct":
            100 * matched / len(g),
        "reference_member_count_preserved": True
    })

robustness = pd.DataFrame(
    robustness_records
)

save(
    robustness,
    "IFN_MEMBERSHIP_ROBUSTNESS_AUDIT.tsv"
)

print(
    robustness.round(4).to_string(index=False)
)

save(
    merged,
    "VERIFIED_FROZEN170_IFN_PARTITION.tsv"
)

# ==================================================
# 5. Sample-level IFN score robustness
# ==================================================

print("\n=== 5. SAMPLE-LEVEL SCORE ROBUSTNESS ===")

samples = read(
    SCORE / "VERIFIED_241_SAMPLE_IFN_SCORES.tsv"
)

assert len(samples) == 241

assert not samples.duplicated([
    "platform",
    "expression_sample_id"
]).any()

score_columns = [
    "IFN220_frozen",
    "IFN220_reconstructed",
    "IFN_alpha96_score",
    "IFN_gamma196_score",
    "IFN_platform_specific_score"
]

for column in score_columns:

    samples[column] = pd.to_numeric(
        samples[column],
        errors="raise"
    )

assert np.isfinite(
    samples[score_columns].to_numpy()
).all()

score_audit = []

expected_groups = {
    "GPL6884": [
        "Influenza A acute",
        "RSV acute",
        "RSV recovery",
        "Healthy control",
        "HRV acute"
    ],
    "GPL10558": [
        "RSV acute",
        "Healthy control"
    ]
}

expected_n = {
    "GPL6884": 205,
    "GPL10558": 36
}

for platform, g in samples.groupby("platform"):

    assert len(g) == expected_n[platform]

    assert np.max(np.abs(
        g["IFN220_frozen"]
        - g["IFN220_reconstructed"]
    )) <= TOL

    for column in score_columns:

        assert abs(g[column].mean()) <= TOL

        assert abs(
            g[column].std(ddof=1) - 1
        ) <= TOL

        means = (
            g.groupby("clinical_group")[column]
            .mean()
            .sort_values(ascending=False)
        )

        assert list(means.index) == (
            expected_groups[platform]
        )

        score_audit.append({
            "platform": platform,
            "score": column,
            "samples": len(g),
            "mean": g[column].mean(),
            "sample_sd": g[column].std(ddof=1),
            "clinical_group_order":
                " > ".join(means.index),
            "group_order_preserved": True,
            "inferential_test_performed": False
        })

score_audit = pd.DataFrame(score_audit)

assert len(score_audit) == 10

save(
    score_audit,
    "SAMPLE_SCORE_ROBUSTNESS_AUDIT.tsv"
)

print(
    score_audit.to_string(index=False)
)

# ==================================================
# 6. Verify all augmented designs
# ==================================================

print("\n=== 6. AUGMENTED DESIGN READINESS ===")

models = read(
    SCORE / "IFN_AUGMENTED_MODEL_FEASIBILITY.tsv"
)

platform_models = read(
    SCORE / "PLATFORM_REFERENCE_SENSITIVITY.tsv"
)

assert len(models) == 6
assert len(platform_models) == 2

assert boolean(models["full_rank"]).all()

assert platform_models["status"].eq("PASS").all()

assert pd.to_numeric(
    platform_models[
        "absolute_correlation_difference"
    ],
    errors="raise"
).abs().max() <= TOL

design_specs = [
    (
        "IFN220",
        "IFN220_frozen",
        "PRIMARY"
    ),
    (
        "IFN_alpha96",
        "IFN_alpha96_score",
        "SENSITIVITY"
    ),
    (
        "IFN_gamma196",
        "IFN_gamma196_score",
        "SENSITIVITY"
    ),
    (
        "IFN_PLATFORM_SPECIFIC",
        "IFN_platform_specific_score",
        "SENSITIVITY"
    )
]

design_records = []

for platform, n in expected_n.items():

    g = samples.loc[
        samples.platform.eq(platform)
    ].copy()

    for label, score_column, role in design_specs:

        path = (
            SCORE /
            f"{platform}_{label}_AUGMENTED_DESIGN.tsv"
        )

        d = read(path)

        assert len(d) == n

        assert d["expression_sample_id"].is_unique
        assert d["design_row"].is_unique

        assert set(
            d["expression_sample_id"]
        ) == set(g["expression_sample_id"])

        aligned = g.set_index(
            "expression_sample_id"
        ).loc[d["expression_sample_id"]]

        covariate = (
            "IFN_platform_specific"
            if label == "IFN_PLATFORM_SPECIFIC"
            else label
        )

        actual_score = pd.to_numeric(
            d[covariate],
            errors="raise"
        ).to_numpy()

        expected_score = aligned[
            score_column
        ].to_numpy()

        assert np.max(np.abs(
            actual_score - expected_score
        )) <= TOL

        X = d.drop(columns=[
            "design_row",
            "expression_sample_id"
        ]).apply(
            pd.to_numeric,
            errors="raise"
        ).to_numpy()

        assert np.isfinite(X).all()

        rank = int(np.linalg.matrix_rank(X))

        assert rank == X.shape[1]

        expected_rank = (
            8 if platform == "GPL6884" else 3
        )

        assert rank == expected_rank

        design_records.append({
            "platform": platform,
            "model": label,
            "role": role,
            "samples": n,
            "coefficients": X.shape[1],
            "rank": rank,
            "residual_df": n - rank,
            "score_alignment_verified": True,
            "full_rank": True,
            "path": str(path.relative_to(ROOT)),
            "sha256": sha(path),
            "status": "PASS"
        })

designs = pd.DataFrame(design_records)

assert len(designs) == 8

save(
    designs,
    "BLOCK2B_AUGMENTED_DESIGN_REGISTRY.tsv"
)

print(
    designs[[
        "platform",
        "model",
        "role",
        "samples",
        "rank",
        "residual_df",
        "status"
    ]].to_string(index=False)
)

# ==================================================
# 7. Historical directional evidence qualification
# ==================================================

print("\n=== 7. HISTORICAL DIRECTIONAL EVIDENCE ===")

historical_sources = [
    (
        "FROZEN170_FINAL_MEJIAS_COMPARISON.tsv",
        "Published overlap and original effect evidence"
    ),
    (
        "IFN_GENE_LEVEL_EXPRESSION_SUMMARIES.tsv",
        "Historical gene-level IFN expression summaries"
    ),
    (
        "IFN_MATCHED_ENTRY_EVIDENCE.tsv",
        "Matched published IFN entry evidence"
    ),
    (
        "IFN_PATHOGEN_NUMERIC_ORDERING.tsv",
        "Historical pathogen expression ordering"
    ),
    (
        "IFN_PATHOGEN_ORDERING_SUMMARY.tsv",
        "Historical pathogen ordering summary"
    ),
    (
        "PUBLISHED_EXPRESSION_RANK_CONCORDANCE.tsv",
        "Historical expression rank concordance"
    ),
    (
        "RSV_TOP_GENE_DIRECTIONAL_CONCORDANCE.tsv",
        "Historical RSV top-gene directional comparison"
    ),
    (
        "PUBLICATION_OVERLAP_PROBE_SENSITIVITY.tsv",
        "Historical probe-mapping sensitivity"
    )
]

historical_records = []

for filename, description in historical_sources:

    path = HIST / filename
    df = read(path)

    assert len(df) > 0

    print("\nSource:", filename)
    print("Shape:", df.shape)
    print("Columns:", list(df.columns))

    if filename in {
        "IFN_PATHOGEN_ORDERING_SUMMARY.tsv",
        "PUBLISHED_EXPRESSION_RANK_CONCORDANCE.tsv",
        "RSV_TOP_GENE_DIRECTIONAL_CONCORDANCE.tsv"
    }:

        print(df.to_string(index=False))

    historical_records.append({
        "source": filename,
        "description": description,
        "rows": len(df),
        "columns": len(df.columns),
        "sha256": sha(path),
        "source_integrity": "PASS",
        "historical_evidence_only": True,
        "new_directional_test_performed": False,
        "independent_validation_authorized": False,
        "interpretation":
            "Use within verified original "
            "publication and cohort boundaries"
    })

save(
    pd.DataFrame(historical_records),
    "HISTORICAL_DIRECTIONAL_EVIDENCE_REGISTRY.tsv"
)

historical_comparison = read(
    HIST / "FROZEN170_FINAL_MEJIAS_COMPARISON.tsv"
)

assert len(historical_comparison) == 170

historical_check = prior[[
    "frozen_gene_symbol",
    "Mejias_strict_match"
]].merge(
    historical_comparison[[
        "frozen_gene_symbol",
        "strict_publication_match"
    ]],
    on="frozen_gene_symbol",
    validate="one_to_one"
)

assert len(historical_check) == 170

historical_check["strict_publication_match"] = (
    boolean(
        historical_check["strict_publication_match"]
    )
)

assert (
    historical_check["Mejias_strict_match"]
    == historical_check["strict_publication_match"]
).all()

print("\nHistorical Mejias strict overlap: 47")
print("Historical membership discrepancies: 0")

# ==================================================
# 8. Scientific claim boundaries
# ==================================================

print("\n=== 8. SCIENTIFIC CLAIM BOUNDARIES ===")

claims = [
    (
        "C01",
        "The original replicated architecture "
        "contains 170 genes.",
        "SUPPORTED",
        "Frozen architecture: 130 shared core, "
        "37 influenza-amplified, 3 RSV-amplified."
    ),
    (
        "C02",
        "Forty-eight architecture genes have strict "
        "matches to the evaluated published signatures.",
        "SUPPORTED_DESCRIPTIVE",
        "Mejias and RSV17 references; one shared match."
    ),
    (
        "C03",
        "The remaining 122 genes are novel.",
        "NOT_AUTHORIZED",
        "Absence from selected published signatures "
        "does not establish novelty."
    ),
    (
        "C04",
        "The influenza-amplified component has "
        "substantial IFN224 reference overlap.",
        "SUPPORTED_DESCRIPTIVE",
        "28/37 influenza-amplified genes versus "
        "19/130 shared-core genes."
    ),
    (
        "C05",
        "The influenza-amplified component is "
        "statistically enriched for IFN genes.",
        "NOT_AUTHORIZED",
        "No defensible selection-background "
        "enrichment test has been released."
    ),
    (
        "C06",
        "A total of 123 architecture genes fall "
        "outside the original IFN224 reference.",
        "SUPPORTED_DESCRIPTIVE",
        "Reference exclusion is not biological "
        "interferon independence."
    ),
    (
        "C07",
        "The 123 genes are IFN-independent.",
        "NOT_AUTHORIZED",
        "Reference nonmembership cannot establish "
        "biological independence."
    ),
    (
        "C08",
        "Influenza has a higher descriptive mean "
        "IFN score than RSV within GPL6884.",
        "SUPPORTED_DESCRIPTIVE",
        "Preserved across all four scoring approaches."
    ),
    (
        "C09",
        "Influenza has significantly higher IFN "
        "activity than RSV.",
        "NOT_AUTHORIZED",
        "No new inferential clinical score comparison."
    ),
    (
        "C10",
        "Influenza preferentially activates "
        "type I rather than type II IFN signaling.",
        "NOT_AUTHORIZED",
        "Overlapping references and separately "
        "standardized composite scores."
    ),
    (
        "C11",
        "The IFN220 scoring procedure is "
        "numerically reproducible.",
        "SUPPORTED",
        "241/241 scores reproduced with maximum "
        "absolute error 4.44e-16."
    ),
    (
        "C12",
        "All eight augmented designs are full rank.",
        "SUPPORTED",
        "Two primary and six sensitivity designs."
    ),
    (
        "C13",
        "Mejias and RSV17 benchmarking provides "
        "independent external validation.",
        "NOT_AUTHORIZED",
        "Source cohort overlap with GSE38900."
    ),
    (
        "C14",
        "RSV17 classifier coefficient signs "
        "represent differential-expression direction.",
        "NOT_AUTHORIZED",
        "Logistic regression coefficients are "
        "not differential-expression effect estimates."
    ),
    (
        "C15",
        "Conditional IFN-adjusted associations "
        "have already been established.",
        "NOT_AUTHORIZED",
        "Conditional differential expression "
        "has not yet been performed."
    ),
    (
        "C16",
        "IFN conditioning identifies causal "
        "interferon-independent regulation.",
        "NOT_AUTHORIZED",
        "Expression-derived covariate, possible "
        "mediation, confounding and part-whole association."
    ),
    (
        "C17",
        "The clinical IFN score ordering is robust "
        "to the evaluated reference definitions.",
        "SUPPORTED_DESCRIPTIVE",
        "Same ordering across common, alpha, gamma "
        "and platform-specific references."
    )
]

claim_table = pd.DataFrame(
    claims,
    columns=[
        "claim_id",
        "scientific_claim",
        "disposition",
        "evidence_or_limitation"
    ]
)

assert claim_table["claim_id"].is_unique

save(
    claim_table,
    "MANUSCRIPT_CLAIM_AUTHORIZATION_REGISTRY.tsv"
)

print(
    claim_table[[
        "claim_id",
        "disposition",
        "scientific_claim"
    ]].to_string(index=False)
)

# ==================================================
# 9. Block 2B analytical requirements
# ==================================================

print("\n=== 9. BLOCK 2B REQUIREMENTS ===")

requirements = [
    (
        "B2B-R01",
        "Reproduce original differential-expression "
        "models and contrasts before conditioning.",
        "MANDATORY"
    ),
    (
        "B2B-R02",
        "Use frozen IFN220 covariate as the primary "
        "conditioning variable.",
        "MANDATORY"
    ),
    (
        "B2B-R03",
        "Retain original platform-specific designs "
        "and original contrast definitions.",
        "MANDATORY"
    ),
    (
        "B2B-R04",
        "Perform BH correction over the complete "
        "eligible testing family for each contrast.",
        "MANDATORY"
    ),
    (
        "B2B-R05",
        "Compare original and conditional effect "
        "sizes, directions, significance and coverage.",
        "MANDATORY"
    ),
    (
        "B2B-R06",
        "Evaluate all 170 frozen architecture genes "
        "without redefining the original architecture.",
        "MANDATORY"
    ),
    (
        "B2B-R07",
        "Report the 123 genes outside IFN224 as "
        "a separate reference-exclusion analysis.",
        "MANDATORY"
    ),
    (
        "B2B-R08",
        "Address self-inclusion using a prespecified "
        "leave-one-gene-out scoring sensitivity "
        "for reference-member outcomes.",
        "MANDATORY"
    ),
    (
        "B2B-R09",
        "Evaluate IFN-alpha96 and IFN-gamma196 "
        "in separate sensitivity models.",
        "MANDATORY"
    ),
    (
        "B2B-R10",
        "Evaluate platform-specific 223/221-gene "
        "reference sensitivity.",
        "MANDATORY"
    ),
    (
        "B2B-R11",
        "Assess donor/sample influence using "
        "verified subject eligibility and alignment.",
        "MANDATORY_FEASIBILITY_CHECK"
    ),
    (
        "B2B-R12",
        "Assess additional clinical and cell-composition "
        "covariates only where verified and estimable.",
        "CONDITIONAL_ON_ELIGIBILITY"
    ),
    (
        "B2B-R13",
        "Do not pool separately standardized "
        "platform IFN scores.",
        "MANDATORY"
    ),
    (
        "B2B-R14",
        "Do not interpret conditional associations "
        "as causal IFN independence.",
        "MANDATORY"
    ),
    (
        "B2B-R15",
        "Freeze analysis-specific thresholds, "
        "multiplicity rules and sensitivity criteria "
        "before inspecting conditional results.",
        "MANDATORY"
    ),
    (
        "B2B-R16",
        "Verify original and conditional model "
        "testing universes and identifier mappings.",
        "MANDATORY"
    ),
    (
        "B2B-R17",
        "Retain complete genome-wide outputs, "
        "including nonsignificant results.",
        "MANDATORY"
    ),
    (
        "B2B-R18",
        "Maintain cumulative correction and "
        "downstream manuscript-impact registers.",
        "MANDATORY"
    )
]

requirement_table = pd.DataFrame(
    requirements,
    columns=[
        "requirement_id",
        "requirement",
        "priority"
    ]
)

requirement_table["execution_status"] = "PENDING"

save(
    requirement_table,
    "BLOCK2B_ANALYTICAL_REQUIREMENTS.tsv"
)

print(
    requirement_table.to_string(index=False)
)

# ==================================================
# 10. Manuscript evidence statements
# ==================================================

print("\n=== 10. MANUSCRIPT EVIDENCE STATEMENTS ===")

statements = [
    (
        "Published signature benchmarking",
        "Among the 170 replicated architecture genes, "
        "48 had strict identifier matches to the "
        "evaluated previously published signatures. "
        "These comparisons were descriptive because "
        "of cohort overlap and unresolved original "
        "signature-selection backgrounds."
    ),
    (
        "IFN reference membership",
        "Forty-seven of the 170 genes belonged to "
        "the original 224-gene interferon reference, "
        "including 19 of 130 shared-core genes and "
        "28 of 37 influenza-amplified genes. "
        "The remaining 123 genes fell outside this "
        "reference, which does not establish "
        "biological interferon independence."
    ),
    (
        "Sample-level IFN scoring",
        "A common 220-gene interferon score was "
        "reconstructed independently in both "
        "microarray platforms. All 241 sample scores "
        "were reproduced to floating-point precision."
    ),
    (
        "Clinical score distributions",
        "Within GPL6884, influenza A samples showed "
        "higher descriptive mean interferon scores "
        "than acute RSV samples. Acute RSV samples "
        "showed higher mean scores than healthy "
        "controls in both platforms."
    ),
    (
        "Reference sensitivity",
        "The clinical group ordering was preserved "
        "across common, IFN-alpha, IFN-gamma and "
        "platform-specific reference definitions."
    ),
    (
        "Model feasibility",
        "The original platform-specific designs "
        "remained full rank after addition of each "
        "individual interferon covariate."
    ),
    (
        "Interpretation limitation",
        "Interferon scores were derived from the "
        "same expression matrices as the outcome "
        "genes. Conditional associations must "
        "therefore be interpreted in the context "
        "of potential endogeneity, self-inclusion "
        "and noncausal statistical conditioning."
    )
]

save(
    pd.DataFrame(
        statements,
        columns=["topic", "evidence_statement"]
    ),
    "QUALIFIED_MANUSCRIPT_EVIDENCE_STATEMENTS.tsv"
)

# ==================================================
# 11. Final integrity
# ==================================================

print("\n=== 11. FINAL INTEGRITY ===")

for row in protected.itertuples(index=False):

    assert sha(ROOT / row.path) == row.sha256

    print("PASS", row.path)

for record in manifest_records:

    directory = ROOT / record["directory"]

    assert sha(
        directory / record["manifest"]
    ) == record["manifest_sha256"]

    result = subprocess.run(
        ["sha256sum", "-c", record["manifest"]],
        cwd=directory,
        text=True,
        capture_output=True
    )

    assert result.returncode == 0

assert sha(original_producer) == (
    correction["original_producer_sha256"]
)

assert sha(corrected_producer) == (
    correction["corrected_producer_sha256"]
)

summary = {
    "task": "B2-A-07",
    "preceding_manifests_verified":
        len(manifest_records),
    "protected_sources_verified": 4,
    "correction_register_finalized": True,
    "scoring_protocol_metadata_finalized": True,
    "frozen_architecture_genes": 170,
    "published_strict_overlap": 48,
    "published_mapped_nonstrict_only": 4,
    "without_strict_published_match": 122,
    "without_any_mapped_published_match": 118,
    "Mejias_strict_overlap": 47,
    "RSV17_overlap": 2,
    "IFN224_members": 47,
    "outside_IFN224": 123,
    "IFN_membership_robustness_modes":
        len(robustness),
    "sample_scores_verified": 241,
    "score_robustness_records": len(score_audit),
    "augmented_designs_verified": len(designs),
    "primary_designs_verified": 2,
    "sensitivity_designs_verified": 6,
    "historical_directional_sources_verified":
        len(historical_records),
    "historical_Mejias_discrepancies": 0,
    "scientific_claims_audited": len(claim_table),
    "supported_claims": int(
        claim_table["disposition"]
        .eq("SUPPORTED").sum()
    ),
    "supported_descriptive_claims": int(
        claim_table["disposition"]
        .eq("SUPPORTED_DESCRIPTIVE").sum()
    ),
    "unauthorized_claims": int(
        claim_table["disposition"]
        .eq("NOT_AUTHORIZED").sum()
    ),
    "Block2B_requirements": len(requirement_table),
    "qualified_manuscript_statements":
        len(statements),
    "new_inferential_tests": 0,
    "conditional_DE_performed": False,
    "independent_validation_claim_authorized": False,
    "biological_IFN_independence_claim_authorized":
        False,
    "novel_gene_claim_authorized": False,
    "frozen_membership_modified": False,
    "protected_sources_modified": 0,
    "preceding_evidence_modified": False,
    "github_sync_verified": False,
    "block2b_execution_authorized": False,
    "status":
        "SCIENTIFIC_INTERPRETATION_AUDIT_COMPLETE"
}

write_json(summary, "FINAL_SUMMARY.json")

manifest_files = sorted(
    list(OUT.glob("*.tsv"))
    + list(OUT.glob("*.json"))
    + [
        p for p in OUT.glob("*_VERIFICATION.txt")
        if p.name != "FINAL_OUTPUT_VERIFICATION.txt"
    ]
    + [OUT / "audit_scientific_interpretation.py"]
)

with (OUT / "OUTPUT_SHA256.txt").open("w") as f:

    for path in manifest_files:

        f.write(
            f"{sha(path)}  {path.name}\n"
        )

result = subprocess.run(
    ["sha256sum", "-c", "OUTPUT_SHA256.txt"],
    cwd=OUT,
    text=True,
    capture_output=True
)

(OUT / "FINAL_OUTPUT_VERIFICATION.txt").write_text(
    result.stdout + result.stderr
)

assert result.returncode == 0

print("\nFinal output manifest: PASS")

print("\n=== FINAL SUMMARY ===")
print(json.dumps(summary, indent=2))

print("\nB2_A_07=" + summary["status"])

