from pathlib import Path
import pandas as pd
import hashlib
import json
import shutil

ROOT = Path.cwd()
P = ROOT / "runtime_test_logs"
OUT = P / "B2-D-IV-A"

B1 = ROOT / (
    "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

FREEZE = ROOT / "logs/session44"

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

print("=== 1. VERIFY PROTECTED DISCOVERY SOURCES ===")

protected = read(B1 / "PROTECTED_SOURCE_SHA256.tsv")

for r in protected.itertuples(index=False):
    assert sha(ROOT / r.path) == r.sha256
    print("VERIFIED", r.path)

print("\n=== 2. CONSOLIDATE ANALYTICAL AUTHORITIES ===")

B2A = (
    FREEZE / "B2-A-FREEZE/"
    "BLOCK2A_FINAL_FREEZE_v1.0"
)

B2B = (
    FREEZE / "B2-B-FREEZE/"
    "BLOCK2B_FINAL_FREEZE_v1.0"
)

B2C = (
    FREEZE / "B2-C-FREEZE/"
    "BLOCK2C_FINAL_FREEZE_v1.0"
)

sources = {
    "IFN_architecture":
        P / "B2-A-05/"
        "FROZEN170_IFN_GENE_LEVEL_REGISTRY.tsv",

    "conditional_candidates":
        B2B / "evidence/B2-B-IV-A/"
        "FINAL_INTEGRATED_CANDIDATES.tsv",

    "conditional_focused":
        B2B / "evidence/B2-B-IV-A/"
        "FINAL_FOCUSED_GENE_EVIDENCE.tsv",

    "external_validation":
        P / "B2-C-III/"
        "FROZEN170_EXTERNAL_VALIDATION.tsv",

    "strict118_validation":
        P / "B2-D-I/"
        "STRICT118_EXTERNAL_VALIDATION.tsv",

    "historical_gene_evidence":
        P / "B2-D-II-D/"
        "FROZEN170_CLASSIFIED_EVIDENCE_LONG.tsv",

    "historical_regulatory_evidence":
        P / "B2-D-II-D/"
        "FROZEN37_CLASSIFIED_EVIDENCE_LONG.tsv",

    "functional_associations":
        P / "B2-D-III-B01-R01/"
        "GENOMEWIDE_FUNCTIONAL_ASSOCIATIONS.tsv",

    "architecture_enrichment":
        P / "B2-D-III-B02/"
        "M3_ARCHITECTURE_FUNCTIONAL_ENRICHMENT.tsv",

    "regulatory_enrichment":
        P / "B2-D-III-B02/"
        "M6_DEGREE_MATCHED_REGULATORY_ENRICHMENT.tsv",

    "regulatory_overlap":
        P / "B2-D-III-B02/"
        "M6_REGULON_PAIRWISE_OVERLAP.tsv",

    "regulatory_membership":
        P / "B2-D-III-B02/"
        "REGULATORY42_MEMBERSHIP.tsv",

    "RNAseq_reconciliation":
        P / "B2-D-III-C/"
        "RNA_SEQ_NUMERICAL_RECONCILIATION.tsv",

    "RNAseq_model_sensitivity":
        P / "B2-D-III-C/"
        "HISTORICAL_MODEL_SENSITIVITY.tsv"
}

tables = {}
registry = []

EVIDENCE = OUT / "integrated_evidence"
EVIDENCE.mkdir(exist_ok=True)

for role, path in sources.items():

    assert path.is_file(), path

    d = read(path)
    tables[role] = d

    dest = EVIDENCE / f"{role}.tsv"

    shutil.copy2(path, dest)

    assert sha(path) == sha(dest)

    registry.append({
        "role": role,
        "source_path": str(path.relative_to(ROOT)),
        "integrated_path": str(dest.relative_to(OUT)),
        "rows": len(d),
        "columns": len(d.columns),
        "sha256": sha(path)
    })

    print(role, d.shape, "VERIFIED")

save(
    pd.DataFrame(registry),
    "FINAL_EVIDENCE_AUTHORITY_REGISTRY.tsv"
)

print("\n=== 3. VERIFY CENTRAL SCIENTIFIC RESULTS ===")

arch = tables["IFN_architecture"]
candidates = tables["conditional_candidates"]
rna = tables["RNAseq_reconciliation"]
assoc = tables["functional_associations"]
m3 = tables["architecture_enrichment"]
m6 = tables["regulatory_enrichment"]
ov = tables["regulatory_overlap"]
tf = tables["regulatory_membership"]

assert len(arch) == 170
assert arch.frozen_gene_symbol.nunique() == 170

assert len(candidates) == 12
assert candidates.strict_priority_candidate.eq(True).sum() == 10

assert len(rna) == 12

matched = rna[rna.complete_historical_match.eq(True)]

assert len(matched) == 1
assert matched.iloc[0].model == "M1_age"
assert matched.iloc[0].direction_concordant == 59
assert matched.iloc[0].evaluable == 159

assert len(assoc) == 18
assert assoc.FDR.lt(0.05).sum() == 6

assert m3.status.eq("TESTED").sum() == 63
assert m3.FDR.lt(0.05).sum() == 0

assert len(m6) == 756
assert m6.FDR.lt(0.05).sum() == 0

assert len(tf) == 42
assert len(ov) == 861

print("Central scientific results: PASS")

print("\n=== 4. BUILD FINAL GENE-LEVEL REGISTRY ===")

gene = arch.copy()

gene["strict_priority_candidate"] = False
gene["conditional_candidate"] = False

candidate_key = "frozen_gene_symbol"

if candidate_key not in candidates.columns:
    candidate_key = "gene_symbol"

assert candidate_key in candidates.columns
assert candidates[candidate_key].nunique() == 12

candidate_names = set(candidates[candidate_key])

strict_names = set(
    candidates.loc[
        candidates.strict_priority_candidate.eq(True),
        candidate_key
    ]
)

assert candidate_names <= set(gene.frozen_gene_symbol)

gene["conditional_candidate"] = (
    gene.frozen_gene_symbol.isin(candidate_names)
)

gene["strict_priority_candidate"] = (
    gene.frozen_gene_symbol.isin(strict_names)
)

gene["independent_IFN_conditional_replication"] = False
gene["causal_functional_validation"] = False
gene["novel_gene_claim_authorized"] = False

assert gene.conditional_candidate.sum() == 12
assert gene.strict_priority_candidate.sum() == 10

save(gene, "FINAL_FROZEN170_INTEGRATED_REGISTRY.tsv")

print(
    gene.loc[
        gene.strict_priority_candidate,
        [
            "frozen_gene_symbol",
            "architecture_class",
            "IFN224_member"
        ]
    ].to_string(index=False)
)

print("\n=== 5. BUILD RNA-SEQ MODEL AUTHORITY ===")

rna_authority = tables["RNAseq_model_sensitivity"].copy()

rna_authority["interpretation"] = (
    "Sensitivity model; retain complete results"
)

rna_authority.loc[
    rna_authority.model.eq("M1_age"),
    "interpretation"
] = "Reproduces historical manuscript statistics"

rna_authority.loc[
    rna_authority.model.eq("M3_full"),
    "interpretation"
] = "Fully adjusted sensitivity; positive correlation not retained"

save(
    rna_authority,
    "FINAL_RNASEQ_MODEL_AUTHORITY.tsv"
)

print("\n=== 6. MANUSCRIPT CLAIM AUTHORIZATION ===")

claims = [
    (
        "C01", "Replicated 170-gene architecture",
        "SUPPORTED",
        "130 shared core; 37 influenza-amplified; 3 RSV-amplified"
    ),
    (
        "C02", "Genes outside predefined IFN reference",
        "SUPPORTED_WITH_QUALIFICATION",
        "123 outside IFN224; 118 under strict common-background mapping"
    ),
    (
        "C03", "Biological IFN independence",
        "NOT_AUTHORIZED",
        "Reference exclusion and conditional modeling do not establish independence"
    ),
    (
        "C04", "Conditional direct pathogen candidates",
        "SUPPORTED_WITH_QUALIFICATION",
        "12 candidates; 10 strict mapping candidates across evaluated sensitivities"
    ),
    (
        "C05", "TIMD4 external validation",
        "NOT_ESTABLISHED",
        "Conditional priority candidate; independent significant replication absent"
    ),
    (
        "C06", "GSE155925 historical statistics",
        "REPRODUCED_MODEL_DEPENDENT",
        "M1_age: 59/159; rho 0.281246; P 0.000329"
    ),
    (
        "C07", "GSE155925 fully adjusted correlation",
        "NOT_SUPPORTED",
        "M3_full: 39/159; rho -0.082332; P 0.302198"
    ),
    (
        "C08", "Genome-wide functional associations",
        "LIMITED_SUPPORT",
        "6/18 significant tests; weak effect sizes; no cross-platform replication"
    ),
    (
        "C09", "Architecture-wide functional enrichment",
        "NOT_SUPPORTED_IN_NEW_ANALYSIS",
        "0/63 FDR-significant measured-background tests"
    ),
    (
        "C10", "Degree-matched regulatory enrichment",
        "NOT_SUPPORTED",
        "0/756 FDR-significant tests"
    ),
    (
        "C11", "Regulatory driver membership",
        "SUPPORTED",
        "37 and 13 distinct sets; 8 shared; 42 unique regulators"
    ),
    (
        "C12", "Regulatory independence",
        "NOT_AUTHORIZED",
        "861 pairwise comparisons reveal overlapping regulons"
    ),
    (
        "C13", "Independent IFN-conditional replication",
        "NOT_ESTABLISHED",
        "External comparisons use original infection-associated effects"
    ),
    (
        "C14", "GSE157240 confirmatory validation",
        "NOT_AUTHORIZED",
        "Exploratory evidence; expression-scale gate unresolved"
    ),
    (
        "C15", "Causal regulatory or functional mechanism",
        "NOT_AUTHORIZED",
        "Observational and cross-model computational evidence"
    ),
    (
        "C16", "Novel individual gene discovery",
        "NOT_AUTHORIZED",
        "Absence from recovered reference lists does not establish novelty"
    )
]

claim_table = pd.DataFrame(
    claims,
    columns=[
        "claim_id", "claim", "status",
        "authorized_interpretation"
    ]
)

save(
    claim_table,
    "FINAL_MANUSCRIPT_CLAIM_REGISTRY.tsv"
)

print(claim_table.to_string(index=False))

print("\n=== 7. DOWNSTREAM MANUSCRIPT REQUIREMENTS ===")

requirements = [
    (
        "R01", "Abstract",
        "Qualify independent RNA-seq validation and functional evidence"
    ),
    (
        "R02", "Introduction",
        "Define novelty at the integrated architecture level"
    ),
    (
        "R03", "Methods",
        "Add literature benchmarking and IFN224/IFN220 definitions"
    ),
    (
        "R04", "Methods",
        "Describe conditional limma models and sensitivity analyses"
    ),
    (
        "R05", "Methods",
        "Describe external validation and participant-level longitudinal models"
    ),
    (
        "R06", "Methods",
        "Describe genome-wide functional associations and measured backgrounds"
    ),
    (
        "R07", "Methods",
        "Describe 10000 matched permutations and BH hypothesis families"
    ),
    (
        "R08", "Results",
        "Preserve frozen170 architecture and report reference membership"
    ),
    (
        "R09", "Results",
        "Report conditional retention and strict priority candidates"
    ),
    (
        "R10", "Results",
        "Report all four GSE155925 models with model-dependent interpretation"
    ),
    (
        "R11", "Results",
        "Report external validation coverage and limitations"
    ),
    (
        "R12", "Results",
        "Report weak functional associations and negative enrichment results"
    ),
    (
        "R13", "Results",
        "Distinguish 37 and 13 regulatory memberships and regulon overlap"
    ),
    (
        "R14", "Discussion",
        "Remove causal and biological IFN-independence overinterpretation"
    ),
    (
        "R15", "Discussion",
        "Discuss cross-platform and cross-model validation limitations"
    ),
    (
        "R16", "Figures and tables",
        "Audit RNA-seq model labels and functional enrichment claims"
    ),
    (
        "R17", "Supplementary data",
        "Include complete sensitivity and negative-result tables"
    ),
    (
        "R18", "Code availability",
        "Synchronize finalized analytical producers and protocols"
    )
]

req = pd.DataFrame(
    requirements,
    columns=["requirement_id", "section", "required_revision"]
)

req["status"] = "PENDING_IMPLEMENTATION"

save(req, "MANUSCRIPT_REVISION_REQUIREMENTS.tsv")

print(req.to_string(index=False))

print("\n=== 8. FINAL INTEGRITY VERIFICATION ===")

for r in protected.itertuples(index=False):
    assert sha(ROOT / r.path) == r.sha256

for r in registry:
    assert sha(ROOT / r["source_path"]) == r["sha256"]
    assert sha(OUT / r["integrated_path"]) == r["sha256"]

summary = {
    "status": "FINAL_EVIDENCE_INTEGRATION_COMPLETE",
    "evidence_sources": len(registry),
    "integrated_source_rows": sum(
        r["rows"] for r in registry
    ),
    "frozen_architecture_genes": len(gene),
    "conditional_candidates": 12,
    "strict_priority_candidates": 10,
    "regulatory_union": 42,
    "functional_regulatory_tests": 837,
    "functional_regulatory_FDR05": 6,
    "regulon_overlap_comparisons": 861,
    "RNAseq_historical_model": "M1_age",
    "RNAseq_discrepancy_resolved": True,
    "claim_registry_records": len(claim_table),
    "manuscript_revision_requirements": len(req),
    "protected_sources_verified": len(protected),
    "frozen_sources_modified": 0,
    "github_sync_complete": False,
    "manuscript_revision_complete": False
}

(OUT / "FINAL_SUMMARY.json").write_text(
    json.dumps(summary, indent=2) + "\n"
)

with (OUT / "OUTPUT_SHA256.txt").open("w") as h:

    for p in sorted(OUT.rglob("*")):

        if p.is_file() and p.name not in {
            "OUTPUT_SHA256.txt", "EXECUTION.log"
        }:

            h.write(
                f"{sha(p)}  {p.relative_to(OUT)}\n"
            )

print(json.dumps(summary, indent=2))

print("\n=== B2-D-IV-A COMPLETE ===")

