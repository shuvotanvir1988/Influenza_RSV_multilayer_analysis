from pathlib import Path
from datetime import datetime, timezone
import hashlib
import subprocess
import json
import numpy as np
import pandas as pd

ROOT = Path.cwd()
OUT = ROOT / "runtime_test_logs/B2-A-06B-R02"
PREV = ROOT / "runtime_test_logs/B2-A-06A"

FREEZE = (
    ROOT / "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

TOL = 1e-8

print("=== B2-A-06B: IFN SCORE RECONSTRUCTION ===")
print("UTC:", datetime.now(timezone.utc).isoformat())

def read(path):
    assert path.is_file(), f"Missing: {path}"
    return pd.read_csv(
        path, sep="\t", dtype=str,
        keep_default_na=False
    )

def save(df, name):
    df.to_csv(
        OUT / name,
        sep="\t",
        index=False,
        float_format="%.17g"
    )

def sha256(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(
            lambda: f.read(1048576), b""
        ):
            h.update(block)
    return h.hexdigest()

def boolean(series):
    s = series.astype(str).str.strip().str.lower()
    assert set(s.unique()) <= {
        "true", "false", "1", "0"
    }
    return s.isin(["true", "1"])

def verify_manifest(directory, manifest, output):
    result = subprocess.run(
        ["sha256sum", "-c", manifest],
        cwd=directory,
        text=True,
        capture_output=True
    )

    (OUT / output).write_text(
        result.stdout + result.stderr
    )

    assert result.returncode == 0, (
        f"Manifest verification failed: {directory}"
    )

    print("PASS", directory, manifest)

def standardize(x):
    x = np.asarray(x, dtype=float)

    assert np.isfinite(x).all()

    sd = x.std(ddof=1)
    assert sd > 0

    return (x - x.mean()) / sd

def correlation(x, y):
    return float(
        np.corrcoef(x, y)[0, 1]
    )

def calculate_vif(design, score):
    x = np.asarray(design, dtype=float)
    y = np.asarray(score, dtype=float)

    # Include an intercept in the auxiliary
    # regression if not already spanned by design.

    augmented = np.column_stack([
        x, np.ones(len(y))
    ])

    if (
        np.linalg.matrix_rank(augmented)
        > np.linalg.matrix_rank(x)
    ):
        x = augmented

    coefficients = np.linalg.lstsq(
        x, y, rcond=None
    )[0]

    residuals = y - x @ coefficients

    rss = np.sum(residuals ** 2)
    tss = np.sum((y - y.mean()) ** 2)

    assert tss > 0
    assert rss > 0

    r_squared = 1 - rss / tss
    vif = tss / rss

    return float(vif), float(r_squared)

# ==================================================
# 1. Verify preceding checkpoint
# ==================================================

print("\n=== 1. PRECEDING CHECKPOINT ===")

previous = json.loads(
    (PREV / "FINAL_SUMMARY.json").read_text()
)

assert previous["status"] == (
    "IFN_SCORING_INPUTS_QUALIFIED"
)

assert previous["exact_source_roles_recovered"] == 4
assert previous["sample_alignment_verified"] == 241

verify_manifest(
    PREV,
    "OUTPUT_SHA256.txt",
    "B2_A_06A_MANIFEST_VERIFICATION.txt"
)

verify_manifest(
    FREEZE,
    "FREEZE_SHA256.txt",
    "BLOCK1_MANIFEST_VERIFICATION.txt"
)

protected = read(
    FREEZE / "PROTECTED_SOURCE_SHA256.tsv"
)

assert len(protected) == 4

for row in protected.itertuples(index=False):
    assert sha256(ROOT / row.path) == row.sha256
    print("PASS", row.path)

# ==================================================
# 2. Load frozen inputs
# ==================================================

print("\n=== 2. FROZEN INPUTS ===")

inputs = {
    "reference224":
        FREEZE / "FROZEN_ORIGINAL_IFN224_REFERENCE.tsv",

    "reference220":
        FREEZE / "FROZEN_COMMON_IFN220_MEMBERSHIP.tsv",

    "features":
        FREEZE / "FROZEN_IFN220_PLATFORM_FEATURES.tsv",

    "frozen_scores":
        FREEZE / "FROZEN_IFN220_SAMPLE_SCORES.tsv",

    "feasibility":
        FREEZE / "FROZEN_IFN220_MODEL_FEASIBILITY.tsv",

    "alignment":
        FREEZE / "evidence/B1-J-FINAL/"
        "VERIFIED_PRIMARY_SAMPLE_ALIGNMENT.tsv",

    "source_registry":
        PREV / "EXACT_SCORING_SOURCE_REGISTRY.tsv"
}

ref224 = read(inputs["reference224"])
ref220 = read(inputs["reference220"])
features = read(inputs["features"])
frozen = read(inputs["frozen_scores"])
feasibility = read(inputs["feasibility"])
alignment = read(inputs["alignment"])
sources = read(inputs["source_registry"])

assert len(ref224) == 224
assert len(ref220) == 220
assert len(features) == 440
assert len(frozen) == 241
assert len(alignment) == 241

assert ref224["current_entrez_id"].is_unique
assert ref220["current_entrez_id"].is_unique

assert set(ref220["current_entrez_id"]) <= set(
    ref224["current_entrez_id"]
)

ref220["IFN_ALPHA"] = boolean(
    ref220["IFN_ALPHA"]
)

ref220["IFN_GAMMA"] = boolean(
    ref220["IFN_GAMMA"]
)

assert ref220["IFN_ALPHA"].sum() == 96
assert ref220["IFN_GAMMA"].sum() == 196

assert (
    ref220["IFN_ALPHA"]
    & ref220["IFN_GAMMA"]
).sum() == 72

platforms = {
    "GPL6884": 205,
    "GPL10558": 36
}

for platform in platforms:

    inputs[f"{platform}_expression"] = (
        ROOT / "data/processed/DS001_GSE38900/"
        f"analysis_ready/{platform}_gene_expression.tsv.gz"
    )

    inputs[f"{platform}_design"] = (
        ROOT / "results/DS001_GSE38900/"
        f"differential_expression/design/"
        f"{platform}_primary_design_matrix.tsv"
    )

    expected = feasibility.loc[
        feasibility["platform"].eq(platform)
    ]

    assert len(expected) == 1

    expected = expected.iloc[0]

    assert sha256(
        inputs[f"{platform}_expression"]
    ) == expected["expression_sha256"]

    assert sha256(
        inputs[f"{platform}_design"]
    ) == expected["original_design_sha256"]

    for role, suffix in [
        ("expression", "expression"),
        ("original_design", "design")
    ]:

        selected_path = str(
            inputs[f"{platform}_{suffix}"]
            .relative_to(ROOT)
        )

        matches = sources.loc[
            sources["platform"].eq(platform)
            & sources["source_role"].eq(role)
            & sources["path"].eq(selected_path)
        ]

        assert len(matches) == 1
        assert boolean(matches["exact_match"]).all()

input_hashes = {
    key: sha256(path)
    for key, path in inputs.items()
}

# Record implementation before calculation.

protocol = {
    "primary_reference": "IFN220",
    "alpha_reference_genes": 96,
    "gamma_reference_genes": 196,
    "gene_standardization_ddof": 1,
    "composite_standardization_ddof": 1,
    "score_method": "equal_weight_mean",
    "standardization_scope": "within_platform",
    "frozen_score_absolute_tolerance": TOL,
    "vif_absolute_tolerance": TOL,
    "platform_specific_correlation_tolerance": TOL,
    "platform_specific_reference":
        "IFN224 members with unique finite "
        "nonconstant expression rows within platform",
    "platform_specific_ambiguous_mapping":
        "stop_for_review",
    "cross_platform_pooling": False,
    "conditional_DE": False,
    "new_inferential_tests": False
}

(OUT / "SCORING_PROTOCOL.json").write_text(
    json.dumps(protocol, indent=2) + "\n"
)

# ==================================================
# 3. Reconstruct platform-specific scores
# ==================================================

all_scores = []
reconstruction_records = []
feature_records = []
model_records = []
correlation_records = []
sensitivity_records = []
sensitivity_membership = []
source_alignment_records = []

for platform, expected_n in platforms.items():

    print(f"\n=== 3. PROCESSING {platform} ===")

    expression = read(
        inputs[f"{platform}_expression"]
    )

    design = read(
        inputs[f"{platform}_design"]
    )

    print("Expression shape:", expression.shape)
    print("Design shape:", design.shape)

    annotation_columns = [
        "gene_symbol",
        "entrez_gene_id",
        "probe_id"
    ]

    assert list(expression.columns[:3]) == (
        annotation_columns
    )

    sample_columns = list(
        expression.columns[3:]
    )

    assert len(sample_columns) == expected_n
    assert len(set(sample_columns)) == expected_n

    f = features.loc[
        features["platform"].eq(platform)
    ].copy()

    assert len(f) == 220
    assert f["probe_id"].is_unique
    assert f["entrez_id"].is_unique

    f = f.merge(
        ref220[[
            "current_entrez_id",
            "IFN_ALPHA",
            "IFN_GAMMA"
        ]],
        left_on="entrez_id",
        right_on="current_entrez_id",
        validate="one_to_one"
    )

    assert len(f) == 220

    # Match the frozen feature identities exactly.
    # No probe substitution is permitted.

    selected = expression.loc[
        expression["probe_id"].isin(f["probe_id"])
    ].copy()

    assert len(selected) == 220
    assert selected["probe_id"].is_unique

    selected = f.merge(
        selected,
        on="probe_id",
        suffixes=("_frozen", "_expression"),
        validate="one_to_one"
    )

    assert len(selected) == 220

    assert (
        selected["entrez_id"]
        == selected["entrez_gene_id"]
    ).all()

    matrix = selected[sample_columns].apply(
        pd.to_numeric, errors="raise"
    ).to_numpy(dtype=float)

    assert matrix.shape == (220, expected_n)
    assert np.isfinite(matrix).all()

    gene_means = matrix.mean(
        axis=1, keepdims=True
    )

    gene_sds = matrix.std(
        axis=1, ddof=1, keepdims=True
    )

    assert (gene_sds > 0).all()

    z = (matrix - gene_means) / gene_sds

    assert np.max(
        np.abs(z.mean(axis=1))
    ) < TOL

    assert np.max(
        np.abs(z.std(axis=1, ddof=1) - 1)
    ) < TOL

    alpha = selected["IFN_ALPHA"].to_numpy(
        dtype=bool
    )

    gamma = selected["IFN_GAMMA"].to_numpy(
        dtype=bool
    )

    assert alpha.sum() == 96
    assert gamma.sum() == 196

    raw_union = z.mean(axis=0)
    raw_alpha = z[alpha].mean(axis=0)
    raw_gamma = z[gamma].mean(axis=0)

    union_score = standardize(raw_union)
    alpha_score = standardize(raw_alpha)
    gamma_score = standardize(raw_gamma)

    for i, row in selected.iterrows():

        feature_records.append({
            "platform": platform,
            "gene_symbol": row["gene_symbol_frozen"],
            "expression_gene_symbol":
                row["gene_symbol_expression"],
            "entrez_id": row["entrez_id"],
            "probe_id": row["probe_id"],
            "IFN_ALPHA": row["IFN_ALPHA"],
            "IFN_GAMMA": row["IFN_GAMMA"],
            "expression_mean":
                float(gene_means[i, 0]),
            "expression_sd":
                float(gene_sds[i, 0])
        })

    reconstructed = pd.DataFrame({
        "platform": platform,
        "expression_sample_id": sample_columns,
        "IFN220_raw_composite": raw_union,
        "IFN220_reconstructed": union_score,
        "IFN_alpha96_raw_composite": raw_alpha,
        "IFN_alpha96_score": alpha_score,
        "IFN_gamma196_raw_composite": raw_gamma,
        "IFN_gamma196_score": gamma_score
    })

    original = frozen.loc[
        frozen["platform"].eq(platform)
    ].copy()

    original = original.rename(
        columns={
            "IFN220_score": "IFN220_frozen"
        }
    )

    original["IFN220_frozen"] = pd.to_numeric(
        original["IFN220_frozen"],
        errors="raise"
    )

    reconstructed = reconstructed.merge(
        original,
        on=["platform", "expression_sample_id"],
        validate="one_to_one"
    )

    assert len(reconstructed) == expected_n

    assert list(
        reconstructed["expression_sample_id"]
    ) == sample_columns

    reconstructed["IFN220_difference"] = (
        reconstructed["IFN220_reconstructed"]
        - reconstructed["IFN220_frozen"]
    )

    max_difference = float(
        reconstructed["IFN220_difference"]
        .abs().max()
    )

    frozen_correlation = correlation(
        reconstructed["IFN220_reconstructed"],
        reconstructed["IFN220_frozen"]
    )

    reconstruction_records.append({
        "platform": platform,
        "samples": expected_n,
        "reference_genes": 220,
        "max_absolute_difference": max_difference,
        "mean_absolute_difference": float(
            reconstructed["IFN220_difference"]
            .abs().mean()
        ),
        "frozen_score_correlation":
            frozen_correlation,
        "tolerance": TOL,
        "status": (
            "PASS"
            if max_difference <= TOL
            else "REVIEW_REQUIRED"
        )
    })

    print(
        "Frozen score maximum absolute difference:",
        max_difference
    )

    print(
        "Frozen score correlation:",
        frozen_correlation
    )

    assert max_difference <= TOL, (
        f"{platform}: frozen score mismatch"
    )

    # ==================================================
    # 4. Verify sample and design alignment
    # ==================================================

    print(f"\n=== 4. {platform} SAMPLE ALIGNMENT ===")

    a = alignment.loc[
        alignment["platform_id"].eq(platform)
    ].copy()

    assert len(a) == expected_n
    assert a["expression_sample_id"].is_unique

    a = a.set_index(
        "expression_sample_id"
    ).loc[sample_columns].reset_index()

    assert list(
        a["canonical_sample_id"]
    ) == list(
        reconstructed["canonical_sample_id"]
    )

    assert list(
        a["harmonized_group"]
    ) == list(
        reconstructed["clinical_group"]
    )

    positions = pd.to_numeric(
        a["expression_column_position"],
        errors="raise"
    ).to_numpy(dtype=int)

    valid_position_bases = [
        np.arange(expected_n),
        np.arange(1, expected_n + 1),
        np.arange(3, expected_n + 3),
        np.arange(4, expected_n + 4)
    ]

    assert any(
        np.array_equal(positions, candidate)
        for candidate in valid_position_bases
    ), "Expression position mismatch"

    assert len(design) == expected_n

    # The first column contains original design
    # row identifiers, not model coefficients.

    design_row_ids = design.iloc[:, 0].astype(str)

    assert design_row_ids.is_unique

    expected_design_ids = (
        a["design_row"].astype(str)
    )

    assert set(expected_design_ids) == set(
        design_row_ids
    ), "Original design row identifiers mismatch"

    design = design.set_index(
        design.columns[0]
    )

    design = design.loc[
        expected_design_ids.tolist()
    ]

    design_numeric = design.apply(
        pd.to_numeric, errors="raise"
    )

    X = design_numeric.to_numpy(dtype=float)

    assert np.isfinite(X).all()

    group_columns = {
        "Healthy control": "Healthy_control",
        "RSV acute": "RSV_acute",
        "Influenza A acute": "Influenza_A_acute",
        "HRV acute": "HRV_acute",
        "RSV recovery": "RSV_recovery"
    }

    observed_groups = set(
        reconstructed["clinical_group"]
    )

    required_columns = [
        group_columns[g]
        for g in sorted(observed_groups)
    ]

    assert set(required_columns) <= set(
        design_numeric.columns
    )

    for group in observed_groups:

        indicator = (
            reconstructed["clinical_group"]
            .eq(group).to_numpy(dtype=int)
        )

        assert np.array_equal(
            design_numeric[
                group_columns[group]
            ].to_numpy(),
            indicator
        ), f"Clinical design mismatch: {group}"

    assert np.array_equal(
        design_numeric[required_columns]
        .sum(axis=1).to_numpy(),
        np.ones(expected_n)
    )

    source_alignment_records.append({
        "platform": platform,
        "samples": expected_n,
        "expression_sample_alignment": "PASS",
        "canonical_sample_alignment": "PASS",
        "clinical_group_alignment": "PASS",
        "original_design_alignment": "PASS",
        "original_design_columns":
            ";".join(design_numeric.columns)
    })

    print("Sample and design alignment: PASS")

    # ==================================================
    # 5. Reconstruct augmented model
    # ==================================================

    print(f"\n=== 5. {platform} MODEL FEASIBILITY ===")

    expected = feasibility.loc[
        feasibility["platform"].eq(platform)
    ].iloc[0]

    original_rank = int(
        np.linalg.matrix_rank(X)
    )

    assert original_rank == X.shape[1]

    # Use the verified frozen covariate as the
    # canonical primary model input.

    primary_score = reconstructed[
        "IFN220_frozen"
    ].to_numpy(dtype=float)

    X_augmented = np.column_stack([
        X, primary_score
    ])

    augmented_rank = int(
        np.linalg.matrix_rank(X_augmented)
    )

    assert augmented_rank == (
        X_augmented.shape[1]
    )

    assert augmented_rank == int(
        expected["augmented_rank"]
    )

    vif, r_squared = calculate_vif(
        X, primary_score
    )

    expected_vif = float(
        expected["ifn_vif"]
    )

    vif_difference = abs(vif - expected_vif)

    assert vif_difference <= TOL, (
        f"VIF mismatch: {vif} vs {expected_vif}"
    )

    for score_name, score in [
        ("IFN220", primary_score),
        ("IFN_alpha96", alpha_score),
        ("IFN_gamma196", gamma_score)
    ]:

        aug = np.column_stack([X, score])

        score_vif, score_r2 = calculate_vif(
            X, score
        )

        rank = int(
            np.linalg.matrix_rank(aug)
        )

        model_records.append({
            "platform": platform,
            "score": score_name,
            "samples": expected_n,
            "original_coefficients": X.shape[1],
            "original_rank": original_rank,
            "augmented_coefficients": aug.shape[1],
            "augmented_rank": rank,
            "residual_df": expected_n - rank,
            "IFN_VIF": score_vif,
            "auxiliary_R_squared": score_r2,
            "condition_number": float(
                np.linalg.cond(aug)
            ),
            "full_rank": rank == aug.shape[1],
            "model_role": (
                "PRIMARY"
                if score_name == "IFN220"
                else "SENSITIVITY"
            )
        })

        # Only release full-rank designs.

        if rank == aug.shape[1]:

            output_design = design_numeric.copy()

            output_design[score_name] = score

            output_design.insert(
                0,
                "expression_sample_id",
                sample_columns
            )

            output_design.insert(
                0,
                "design_row",
                expected_design_ids.tolist()
            )

            save(
                output_design,
                f"{platform}_{score_name}_AUGMENTED_DESIGN.tsv"
            )

    print("Original design rank:", original_rank)
    print("Augmented design rank:", augmented_rank)
    print("Reconstructed IFN220 VIF:", vif)
    print("Frozen IFN220 VIF:", expected_vif)

    # ==================================================
    # 6. Platform-specific reference sensitivity
    # ==================================================

    print(
        f"\n=== 6. {platform} REFERENCE SENSITIVITY ==="
    )

    # B2-A-CORR-001:
    # Enforce exact frozen historical feature membership.
    # Do not resolve ambiguous identifiers retrospectively.

    historical_membership = pd.read_csv(
        FREEZE / "evidence/B1-J-FINAL/"
        "PROVISIONAL_IFN_SCORE_MEMBERSHIP.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False
    )

    frozen_eligibility = pd.read_csv(
        FREEZE / "evidence/B1-L/"
        "IFN_REFERENCE_ELIGIBILITY_REGISTRY.tsv",
        sep="\t",
        dtype=str,
        keep_default_na=False
    )

    historical_features = historical_membership.loc[
        historical_membership["platform"].eq(platform)
    ].copy()

    expected_reference_n = {
        "GPL6884": 223,
        "GPL10558": 221
    }[platform]

    assert len(historical_features) == expected_reference_n
    assert historical_features["entrez_id"].is_unique

    eligibility_flag = frozen_eligibility[
        f"eligible_{platform}"
    ]

    assert set(eligibility_flag.unique()) <= {
        "True", "False"
    }

    frozen_eligible_ids = set(
        frozen_eligibility.loc[
            eligibility_flag.eq("True"),
            "current_entrez_id"
        ]
    )

    assert set(
        historical_features["entrez_id"]
    ) == frozen_eligible_ids

    reference_ids = set(
        ref224["current_entrez_id"]
    )

    assert frozen_eligible_ids <= reference_ids

    raw_reference = expression.loc[
        expression["entrez_gene_id"].isin(
            reference_ids
        )
    ].copy()

    raw_duplicates = raw_reference.loc[
        raw_reference["entrez_gene_id"]
        .duplicated(keep=False)
    ].copy()

    save(
        raw_duplicates[annotation_columns],
        f"{platform}_RAW_AMBIGUOUS_REFERENCE_FEATURES.tsv"
    )

    feature_keys = [
        "gene_symbol",
        "entrez_gene_id",
        "probe_id"
    ]

    historical_features = historical_features.rename(
        columns={"entrez_id": "entrez_gene_id"}
    )

    requested_features = historical_features[
        feature_keys
    ].copy()

    assert not requested_features.duplicated().any()

    platform_reference = requested_features.merge(
        raw_reference,
        on=feature_keys,
        how="left",
        validate="one_to_one",
        indicator=True,
        sort=False
    )

    assert platform_reference["_merge"].eq("both").all()

    platform_reference = platform_reference.drop(
        columns="_merge"
    )

    assert len(platform_reference) == expected_reference_n

    assert set(
        platform_reference["entrez_gene_id"]
    ) == frozen_eligible_ids

    duplicate_ids = platform_reference.loc[
        platform_reference["entrez_gene_id"]
        .duplicated(keep=False)
    ]

    save(
        duplicate_ids[annotation_columns],
        f"{platform}_AMBIGUOUS_REFERENCE_FEATURES.tsv"
    )

    assert duplicate_ids.empty

    excluded_features = raw_reference.merge(
        requested_features,
        on=feature_keys,
        how="left",
        indicator=True,
        validate="many_to_one"
    )

    excluded_features = excluded_features.loc[
        excluded_features["_merge"].eq("left_only"),
        annotation_columns
    ]

    save(
        excluded_features,
        f"{platform}_EXCLUDED_REFERENCE_FEATURES.tsv"
    )

    save(
        platform_reference[annotation_columns],
        f"{platform}_VERIFIED_HISTORICAL_REFERENCE_FEATURES.tsv"
    )

    print(
        "Historical feature membership verified:",
        len(platform_reference)
    )

    platform_matrix = (
        platform_reference[sample_columns]
        .apply(pd.to_numeric, errors="raise")
        .to_numpy(dtype=float)
    )

    finite_rows = np.isfinite(
        platform_matrix
    ).all(axis=1)

    eligible_rows = np.zeros(
        len(platform_reference),
        dtype=bool
    )

    eligible_rows[finite_rows] = (
        platform_matrix[finite_rows]
        .std(axis=1, ddof=1) > 0
    )

    eligible_reference = (
        platform_reference.loc[eligible_rows]
        .copy()
    )

    eligible_ids = set(
        eligible_reference["entrez_gene_id"]
    )

    assert set(
        ref220["current_entrez_id"]
    ) <= eligible_ids

    assert eligible_ids == frozen_eligible_ids
    assert len(eligible_ids) == expected_reference_n
    assert len(eligible_reference) == expected_reference_n

    for row in ref224.itertuples(index=False):

        sensitivity_membership.append({
            "platform": platform,
            "entrez_id": row.current_entrez_id,
            "gene_symbol": row.current_gene_symbol,
            "platform_specific_eligible":
                row.current_entrez_id in eligible_ids
        })

    pm = platform_matrix[eligible_rows]

    pz = (
        pm - pm.mean(axis=1, keepdims=True)
    ) / pm.std(
        axis=1, ddof=1, keepdims=True
    )

    platform_score = standardize(
        pz.mean(axis=0)
    )

    reconstructed[
        "IFN_platform_specific_score"
    ] = platform_score

    platform_correlation = correlation(
        primary_score,
        platform_score
    )

    expected_correlation = float(
        expected[
            "correlation_with_platform_specific_score"
        ]
    )

    correlation_difference = abs(
        platform_correlation
        - expected_correlation
    )

    platform_vif, platform_r2 = calculate_vif(
        X, platform_score
    )

    platform_augmented = np.column_stack([
        X, platform_score
    ])

    platform_rank = int(
        np.linalg.matrix_rank(platform_augmented)
    )

    sensitivity_records.append({
        "platform": platform,
        "common_reference_genes": 220,
        "platform_specific_reference_genes":
            len(eligible_ids),
        "additional_reference_genes":
            len(eligible_ids) - 220,
        "common_platform_score_correlation":
            platform_correlation,
        "frozen_expected_correlation":
            expected_correlation,
        "absolute_correlation_difference":
            correlation_difference,
        "maximum_absolute_score_difference":
            float(np.max(np.abs(
                primary_score - platform_score
            ))),
        "platform_specific_VIF": platform_vif,
        "platform_specific_augmented_rank":
            platform_rank,
        "platform_specific_coefficients":
            platform_augmented.shape[1],
        "status": (
            "PASS"
            if correlation_difference <= TOL
            else "REVIEW_REQUIRED"
        )
    })

    print(
        "Platform-specific reference genes:",
        len(eligible_ids)
    )

    print(
        "Common vs platform-specific correlation:",
        platform_correlation
    )

    print(
        "Frozen expected correlation:",
        expected_correlation
    )

    assert correlation_difference <= TOL, (
        "Platform-specific reference sensitivity "
        "does not reproduce frozen correlation"
    )

    assert platform_rank == (
        platform_augmented.shape[1]
    )

    platform_design = design_numeric.copy()

    platform_design[
        "IFN_platform_specific"
    ] = platform_score

    platform_design.insert(
        0, "expression_sample_id", sample_columns
    )

    platform_design.insert(
        0, "design_row",
        expected_design_ids.tolist()
    )

    save(
        platform_design,
        f"{platform}_IFN_PLATFORM_SPECIFIC_AUGMENTED_DESIGN.tsv"
    )

    # ==================================================
    # 7. Score correlation structure
    # ==================================================

    score_vectors = {
        "IFN220": primary_score,
        "IFN_alpha96": alpha_score,
        "IFN_gamma196": gamma_score,
        "IFN_platform_specific": platform_score
    }

    names = list(score_vectors)

    for i, name1 in enumerate(names):

        for name2 in names[i + 1:]:

            correlation_records.append({
                "platform": platform,
                "score_1": name1,
                "score_2": name2,
                "pearson_r": correlation(
                    score_vectors[name1],
                    score_vectors[name2]
                ),
                "samples": expected_n,
                "inferential_test": False
            })

    all_scores.append(reconstructed)

# ==================================================
# 8. Consolidate sample-level evidence
# ==================================================

print("\n=== 8. CONSOLIDATED SAMPLE SCORES ===")

scores = pd.concat(
    all_scores, ignore_index=True
)

assert len(scores) == 241

assert not scores.duplicated([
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

assert np.isfinite(
    scores[score_columns].to_numpy(dtype=float)
).all()

for platform, g in scores.groupby("platform"):

    for column in score_columns:

        assert abs(g[column].mean()) <= TOL

        assert abs(
            g[column].std(ddof=1) - 1
        ) <= TOL

save(
    scores,
    "VERIFIED_241_SAMPLE_IFN_SCORES.tsv"
)

reconstruction = pd.DataFrame(
    reconstruction_records
)

models = pd.DataFrame(model_records)

sensitivity = pd.DataFrame(
    sensitivity_records
)

correlations = pd.DataFrame(
    correlation_records
)

feature_audit = pd.DataFrame(
    feature_records
)

alignment_audit = pd.DataFrame(
    source_alignment_records
)

assert len(reconstruction) == 2
assert len(models) == 6
assert len(sensitivity) == 2
assert len(correlations) == 12
assert len(feature_audit) == 440

assert reconstruction["status"].eq("PASS").all()
assert sensitivity["status"].eq("PASS").all()

assert models.loc[
    models["model_role"].eq("PRIMARY"),
    "full_rank"
].all()

save(
    reconstruction,
    "IFN220_RECONSTRUCTION_CONCORDANCE.tsv"
)

save(
    models,
    "IFN_AUGMENTED_MODEL_FEASIBILITY.tsv"
)

save(
    sensitivity,
    "PLATFORM_REFERENCE_SENSITIVITY.tsv"
)

save(
    pd.DataFrame(sensitivity_membership),
    "PLATFORM_REFERENCE_MEMBERSHIP.tsv"
)

save(
    correlations,
    "IFN_SCORE_CORRELATION_REGISTRY.tsv"
)

save(
    feature_audit,
    "IFN220_FEATURE_STANDARDIZATION_AUDIT.tsv"
)

save(
    alignment_audit,
    "FINAL_SAMPLE_DESIGN_ALIGNMENT.tsv"
)

print("\nReconstruction concordance:")
print(reconstruction.to_string(index=False))

print("\nModel feasibility:")
print(models.round(8).to_string(index=False))

print("\nReference sensitivity:")
print(sensitivity.round(10).to_string(index=False))

print("\nScore correlations:")
print(correlations.round(6).to_string(index=False))

# ==================================================
# 9. Clinical group distributions
# ==================================================

print("\n=== 9. CLINICAL GROUP DISTRIBUTIONS ===")

group_records = []

summary_columns = [
    "IFN220_frozen",
    "IFN_alpha96_score",
    "IFN_gamma196_score",
    "IFN_platform_specific_score"
]

for (platform, group), g in scores.groupby([
    "platform", "clinical_group"
]):

    for column in summary_columns:

        x = g[column]

        group_records.append({
            "platform": platform,
            "clinical_group": group,
            "score": column,
            "samples": len(x),
            "mean": x.mean(),
            "sd": x.std(ddof=1),
            "median": x.median(),
            "Q1": x.quantile(0.25),
            "Q3": x.quantile(0.75),
            "minimum": x.min(),
            "maximum": x.max(),
            "inferential_test": False
        })

group_summary = pd.DataFrame(group_records)

assert len(group_summary) == 28

for column in summary_columns:

    assert group_summary.loc[
        group_summary["score"].eq(column),
        "samples"
    ].sum() == 241

save(
    group_summary,
    "CLINICAL_GROUP_IFN_SCORE_DISTRIBUTIONS.tsv"
)

print(
    group_summary[[
        "platform",
        "clinical_group",
        "score",
        "samples",
        "mean",
        "median",
        "sd"
    ]].round(6).to_string(index=False)
)

# ==================================================
# 10. Descriptive clinical contrasts
# ==================================================

print("\n=== 10. DESCRIPTIVE CLINICAL CONTRASTS ===")

comparisons = [
    (
        "GPL6884",
        "Influenza A acute",
        "Healthy control"
    ),
    (
        "GPL6884",
        "RSV acute",
        "Healthy control"
    ),
    (
        "GPL6884",
        "Influenza A acute",
        "RSV acute"
    ),
    (
        "GPL6884",
        "RSV acute",
        "RSV recovery"
    ),
    (
        "GPL10558",
        "RSV acute",
        "Healthy control"
    )
]

contrast_records = []

for platform, group1, group2 in comparisons:

    for column in summary_columns:

        x = scores.loc[
            scores["platform"].eq(platform)
            & scores["clinical_group"].eq(group1),
            column
        ]

        y = scores.loc[
            scores["platform"].eq(platform)
            & scores["clinical_group"].eq(group2),
            column
        ]

        assert len(x) > 0
        assert len(y) > 0

        contrast_records.append({
            "platform": platform,
            "group_1": group1,
            "group_2": group2,
            "score": column,
            "group_1_samples": len(x),
            "group_2_samples": len(y),
            "mean_difference":
                x.mean() - y.mean(),
            "median_difference":
                x.median() - y.median(),
            "adjusted_effect": False,
            "p_value": "NOT_TESTED",
            "FDR": "NOT_TESTED"
        })

contrast_summary = pd.DataFrame(
    contrast_records
)

assert len(contrast_summary) == 20

save(
    contrast_summary,
    "DESCRIPTIVE_IFN_CLINICAL_CONTRASTS.tsv"
)

print(
    contrast_summary.round(6)
    .to_string(index=False)
)

# ==================================================
# 11. Interpretation restrictions
# ==================================================

restrictions = [
    (
        "PRIMARY_SCORE",
        "Use verified frozen IFN220 scores for "
        "primary conditional models."
    ),
    (
        "REFERENCE_EXCLUSION",
        "Use original IFN224 membership for "
        "reference-exclusion analyses."
    ),
    (
        "ALPHA_GAMMA",
        "Alpha and gamma references overlap by "
        "72 genes; scores are not independent."
    ),
    (
        "STANDARDIZATION",
        "All scores standardized within platform."
    ),
    (
        "CLINICAL_DISTRIBUTIONS",
        "Unadjusted descriptive group differences."
    ),
    (
        "MODEL_FEASIBILITY",
        "Full rank and VIF do not establish "
        "biological independence or causality."
    ),
    (
        "ENDOGENOUS_COVARIATE",
        "IFN scores are derived from the same "
        "expression matrix as outcome genes."
    ),
    (
        "SELF_INCLUSION",
        "Reference-member outcome genes require "
        "explicit self-inclusion sensitivity "
        "in Block 2B."
    ),
    (
        "CONDITIONAL_DE",
        "No differential expression models "
        "were fitted in this step."
    ),
    (
        "CROSS_PLATFORM",
        "No pooled cross-platform score comparisons."
    )
]

save(
    pd.DataFrame(
        restrictions,
        columns=["scope", "restriction"]
    ),
    "INTERPRETATION_RESTRICTIONS.tsv"
)

# ==================================================
# 12. Final integrity and output freeze
# ==================================================

print("\n=== 12. FINAL INTEGRITY ===")

for row in protected.itertuples(index=False):

    assert sha256(ROOT / row.path) == row.sha256
    print("PASS", row.path)

for key, path in inputs.items():

    assert sha256(path) == input_hashes[key]

save(
    pd.DataFrame([
        {
            "input": key,
            "path": str(inputs[key].relative_to(ROOT)),
            "sha256": digest
        }
        for key, digest in input_hashes.items()
    ]),
    "INPUT_SHA256.tsv"
)

report = {
    "task": "B2-A-06B",
    "preceding_manifest_verified": True,
    "block1_manifest_verified": True,
    "protected_sources_verified": 4,
    "platforms": 2,
    "samples_verified": len(scores),
    "GPL6884_samples": 205,
    "GPL10558_samples": 36,
    "IFN220_reference_genes": 220,
    "IFN_alpha_reference_genes": 96,
    "IFN_gamma_reference_genes": 196,
    "IFN_alpha_gamma_shared": 72,
    "primary_scores_reconstructed": 241,
    "alpha_scores_calculated": 241,
    "gamma_scores_calculated": 241,
    "platform_specific_scores_calculated": 241,
    "primary_and_subtype_score_values": 723,
    "frozen_score_reconstruction_pass": True,
    "maximum_absolute_reconstruction_error":
        float(
            reconstruction[
                "max_absolute_difference"
            ].max()
        ),
    "feature_standardization_records":
        len(feature_audit),
    "clinical_distribution_records":
        len(group_summary),
    "descriptive_clinical_contrasts":
        len(contrast_summary),
    "model_feasibility_records": len(models),
    "primary_augmented_models_full_rank": 2,
    "sensitivity_models_full_rank": int(
        models.loc[
            models["model_role"].eq("SENSITIVITY"),
            "full_rank"
        ].sum()
    ),
    "platform_reference_sensitivity_pass": True,
    "score_correlation_records": len(correlations),
    "missing_scores": 0,
    "new_inferential_tests": 0,
    "conditional_DE_performed": False,
    "cross_platform_pooling_performed": False,
    "biological_IFN_independence_claim_authorized":
        False,
    "frozen_membership_modified": False,
    "protected_sources_modified": 0,
    "status": "IFN_SAMPLE_SCORING_COMPLETE"
}

(OUT / "FINAL_SUMMARY.json").write_text(
    json.dumps(report, indent=2) + "\n"
)

manifest_files = sorted(
    list(OUT.glob("*.tsv"))
    + [
        OUT / "SCORING_PROTOCOL.json",
        OUT / "FINAL_SUMMARY.json",
        OUT / "reconstruct_ifn_sample_scores.py",
        OUT / "B2_A_06A_MANIFEST_VERIFICATION.txt",
        OUT / "BLOCK1_MANIFEST_VERIFICATION.txt"
    ]
)

with (OUT / "OUTPUT_SHA256.txt").open("w") as f:

    for path in manifest_files:

        f.write(
            f"{sha256(path)}  {path.name}\n"
        )

verify_manifest(
    OUT,
    "OUTPUT_SHA256.txt",
    "FINAL_OUTPUT_VERIFICATION.txt"
)

print(json.dumps(report, indent=2))

print("\nB2_A_06B=" + report["status"])

