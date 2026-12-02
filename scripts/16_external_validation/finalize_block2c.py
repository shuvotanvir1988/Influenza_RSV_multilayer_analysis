from pathlib import Path
import pandas as pd
import numpy as np
import hashlib
import json
import shutil
import subprocess
import platform

ROOT = Path.cwd()
LOG = ROOT/"runtime_test_logs"
OUT = LOG/"B2-C-IV"
SRC = LOG/"B2-C-III"
REC = LOG/"B2-C-III-R02"

B1 = ROOT/(
    "logs/session44/B1-FREEZE/"
    "BLOCK1_ELIGIBILITY_FREEZE_v1.0"
)

B2A = ROOT/(
    "logs/session44/B2-A-FREEZE/"
    "BLOCK2A_FINAL_FREEZE_v1.0"
)

B2B = ROOT/(
    "logs/session44/B2-B-FREEZE/"
    "BLOCK2B_FINAL_FREEZE_v1.0"
)

STAGE = OUT/"GITHUB_RELEASE"

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(
            lambda:f.read(1048576),b""
        ):
            h.update(block)
    return h.hexdigest()

def read(p):
    return pd.read_csv(
        p,sep="\t",low_memory=False
    )

def save(d,p):
    pd.DataFrame(d).to_csv(
        p,sep="\t",index=False
    )

def verify_manifest(p,cwd):
    subprocess.run(
        ["sha256sum","-c",str(p.resolve())],
        cwd=cwd,
        check=True,
        stdout=subprocess.DEVNULL
    )

print("=== 1. PREVIOUS FREEZE INTEGRITY ===")

for b in [B1,B2A,B2B]:
    verify_manifest(
        b/"FREEZE_SHA256.txt",b
    )
    print(b.name,"PASS")

protected = read(
    B1/"PROTECTED_SOURCE_SHA256.tsv"
)

assert len(protected)==4

for r in protected.itertuples():
    assert sha(ROOT/r.path)==r.sha256

print("Protected scientific sources: 4 PASS")

print("\n=== 2. BLOCK2C OUTPUT INTEGRITY ===")

verify_manifest(
    SRC/"OUTPUT_SHA256.txt",SRC
)

verify_manifest(
    REC/"FINAL_PRODUCER_SHA256.txt",ROOT
)

PARSER = LOG/"B2-C-II-R01"

verify_manifest(
    PARSER/"OUTPUT_SHA256.txt",PARSER
)

summary = json.loads(
    (SRC/"FINAL_SUMMARY.json").read_text()
)

assert summary["status"]=="VALIDATION_ANALYSIS_PASS"
assert summary["total_models"]==16
assert summary["genome_wide_tested_records"]==205700
assert summary["frozen170_records"]==2720
assert summary["outside_IFN224_records"]==1968
assert summary["strict_priority_records"]==160
assert summary["frozen170_modified"] is False

audit = read(SRC/"VALIDATION_MODEL_AUDIT.tsv")
z = read(SRC/"FROZEN170_EXTERNAL_VALIDATION.tsv")
s = read(SRC/"EXTERNAL_VALIDATION_SUMMARY.tsv")

assert len(audit)==16
assert audit["status"].eq("PASS").all()
assert audit["features_tested"].sum()==205700
assert len(z)==2720
assert len(s)==112

assert not z.duplicated([
    "dataset","study","model","frozen_gene_symbol"
]).any()

print("Statistical models: 16 PASS")
print("Integrated evidence: 2720 PASS")

print("\n=== 3. SCIENTIFIC ACCEPTANCE ===")

claims = [
    (
        "C01",
        "H3N2 DEE2 primary longitudinal concordance",
        "SUPPORTED",
        "129/139 concordant; 38 significant concordant"
    ),
    (
        "C02",
        "H3N2 DEE5 primary longitudinal concordance",
        "SUPPORTED",
        "126/139 concordant; 36 significant concordant"
    ),
    (
        "C03",
        "H1N1 longitudinal concordance",
        "DESCRIPTIVE_ONLY",
        "116/139 and 121/139; no genome-wide FDR05 genes"
    ),
    (
        "C04",
        "RSV longitudinal concordance",
        "DESCRIPTIVE_ONLY",
        "119/139; no genome-wide FDR05 genes"
    ),
    (
        "C05",
        "H3N2 time-weighted sensitivity",
        "SUPPORTED",
        "51 and 62 significant concordant genes"
    ),
    (
        "C06",
        "GSE157240 influenza corroboration",
        "EXPLORATORY_PROVISIONAL",
        "Sex-adjusted 165/168 concordant; 153 significant"
    ),
    (
        "C07",
        "Outside-IFN224 longitudinal evidence",
        "SUPPORTED_WITH_LIMITATIONS",
        "H3N2 primary: 17 and 9 significant concordant"
    ),
    (
        "C08",
        "Outside-IFN224 RNA-seq evidence",
        "EXPLORATORY_PROVISIONAL",
        "118/121 concordant; 106 significant"
    ),
    (
        "C09",
        "Priority10 infection-associated expression",
        "EXPLORATORY_PROVISIONAL",
        "10/10 concordant; 9 significant in GSE157240"
    ),
    (
        "C10",
        "TIMD4 longitudinal corroboration",
        "NOT_EVALUABLE",
        "Not measurable in GSE73072"
    ),
    (
        "C11",
        "TIMD4 RNA-seq statistical corroboration",
        "NOT_ESTABLISHED",
        "Unadjusted FDR 0.916609; adjusted FDR 0.986010"
    ),
    (
        "C12",
        "Independent replication of IFN-adjusted effects",
        "NOT_AUTHORIZED",
        "External models use different estimands"
    ),
    (
        "C13",
        "Biological interferon independence",
        "NOT_AUTHORIZED",
        "Reference nonmembership does not establish independence"
    ),
    (
        "C14",
        "Independent pathogen-specific validation",
        "NOT_AUTHORIZED",
        "Challenge studies are not direct IAV-versus-RSV contrasts"
    ),
    (
        "C15",
        "Regulatory or causal function of priority genes",
        "NOT_AUTHORIZED",
        "Expression concordance is not functional validation"
    ),
    (
        "C16",
        "HRV directional comparison",
        "NOT_EVALUABLE",
        "No matched HRV discovery contrast"
    ),
    (
        "C17",
        "GSE157240 confirmatory validation",
        "NOT_AUTHORIZED",
        "Age confounding and unresolved processing provenance"
    )
]

claims = pd.DataFrame(
    claims,
    columns=[
        "claim_id","claim","authorization",
        "evidence_or_reason"
    ]
)

# Verify principal numerical statements against outputs.

checks = [
    ("GSE73072","H3N2 DEE2",
     "PRIMARY_MEAN_RESPONSE","ALL170",139,129,38),
    ("GSE73072","H3N2 DEE5",
     "PRIMARY_MEAN_RESPONSE","ALL170",139,126,36),
    ("GSE73072","H1N1 DEE 4",
     "PRIMARY_MEAN_RESPONSE","ALL170",139,116,0),
    ("GSE73072","H1N1 DEE3",
     "PRIMARY_MEAN_RESPONSE","ALL170",139,121,0),
    ("GSE73072","RSV DEE1",
     "PRIMARY_MEAN_RESPONSE","ALL170",139,119,0),
    ("GSE73072","H3N2 DEE2",
     "TIME_WEIGHTED_120H","ALL170",139,128,51),
    ("GSE73072","H3N2 DEE5",
     "TIME_WEIGHTED_120H","ALL170",139,129,62),
    ("GSE157240","Influenza",
     "EXPLORATORY_SEX_ADJUSTED","ALL170",168,165,153),
    ("GSE157240","Influenza",
     "EXPLORATORY_SEX_ADJUSTED","OUTSIDE_IFN224",121,118,106),
    ("GSE157240","Influenza",
     "EXPLORATORY_SEX_ADJUSTED","STRICT_PRIORITY10",10,10,9),
    ("GSE73072","H3N2 DEE2",
     "PRIMARY_MEAN_RESPONSE","OUTSIDE_IFN224",99,89,17),
    ("GSE73072","H3N2 DEE5",
     "PRIMARY_MEAN_RESPONSE","OUTSIDE_IFN224",99,86,9)
]

for ds,study,model,subset,n,c,f in checks:

    q = s.loc[
        s["dataset"].eq(ds)
        & s["study"].eq(study)
        & s["model"].eq(model)
        & s["subset"].eq(subset)
    ]

    assert len(q)==1

    r = q.iloc[0]

    assert int(r["measurable"])==n
    assert int(r["direction_concordant"])==c
    assert int(r["significant_concordant"])==f

t = z.loc[
    z["frozen_gene_symbol"].eq("TIMD4")
]

assert len(t)==16

assert t.loc[
    t["dataset"].eq("GSE73072"),"effect"
].isna().all()

assert np.allclose(
    sorted(t.loc[
        t["dataset"].eq("GSE157240"),"adj.P.Val"
    ]),
    [0.916609,0.986010],
    atol=1e-6
)

save(
    claims,
    OUT/"MANUSCRIPT_CLAIM_AUTHORIZATION_REGISTRY.tsv"
)

print("Scientific claims:",len(claims))
print("Numerical claim checks:",len(checks),"PASS")

print("\n=== 4. LIMITATION REGISTER ===")

limitations = [
    ("L01","GSE73072",
     "Participant response summaries are not clinical cross-sectional contrasts"),
    ("L02","GSE73072",
     "Unequal follow-up schedules and durations"),
    ("L03","GSE73072",
     "Time-weighted sensitivity uses observed intervals within 120 hours"),
    ("L04","GSE73072",
     "Small and unequal infected/uninfected groups"),
    ("L05","GSE73072",
     "No genome-wide significant genes in H1N1 or RSV models"),
    ("L06","GSE73072",
     "139 of 170 discovery identifiers measurable"),
    ("L07","GSE73072",
     "Historical Brainarray annotation; exact-ID matching only"),
    ("L08","GSE157240",
     "Age and clinical recruitment confounding"),
    ("L09","GSE157240",
     "187 deposited versus 182 published samples"),
    ("L10","GSE157240",
     "Exact deposited transformation remains unresolved"),
    ("L11","GSE157240",
     "Expression effects reported in deposited units"),
    ("L12","GSE157240",
     "No RSV-specific contrast"),
    ("L13","Integration",
     "Outside-reference membership is not biological IFN independence"),
    ("L14","Integration",
     "External models do not reproduce IFN-adjusted discovery contrasts"),
    ("L15","Integration",
     "Priority genes are not validated causal regulators"),
    ("L16","Integration",
     "Missing measurements are not negative evidence"),
    ("L17","Integration",
     "Full Frozen170 and strict discovery mapping must remain distinguishable"),
    ("L18","Integration",
     "Existing RNA-seq seasonal and cellular evidence requires later M4/M5 consolidation"),
    ("L19","GSE157240",
     "Exploratory outputs retained provisionally; expression-scale gate not fully resolved")
]

save(
    pd.DataFrame(
        limitations,
        columns=["limitation_id","scope","limitation"]
    ),
    OUT/"FINAL_LIMITATION_REGISTER.tsv"
)

print("Limitations:",len(limitations))

print("\n=== 5. CORRECTION REGISTER ===")

corrections = [
    {
        "correction_id":"B2-C-CORR-001",
        "cause":"Quoted whitespace-delimited RNA-seq table",
        "resolution":"Quote-aware parsing with shlex",
        "status":"RESOLVED",
        "frozen_scientific_results_changed":False
    },
    json.loads(
        (REC/"CORRECTION_REGISTER.json").read_text()
    )
]

assert corrections[1]["status"]=="RESOLVED"

(OUT/"FINALIZED_CORRECTION_REGISTER.json").write_text(
    json.dumps(corrections,indent=2)+"\n"
)

print("Resolved corrections:",len(corrections))

print("\n=== 6. RECONSTRUCT RNA-SEQ PARSING PRODUCER ===")

# Reconstruct the earlier inline parsing step as a
# standalone producer and verify exact parsed values.

parser = OUT/"parse_GSE157240.py"

parser.write_text('''from pathlib import Path
import argparse
import gzip
import shlex
import pandas as pd
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("--root",type=Path,default=Path.cwd())
p.add_argument("--output",type=Path,required=True)
args = p.parse_args()

source = args.root/(
    "data/literature/session44/geo/GSE157240/"
    "GSE157240_sbst1_norm_RVI_Tsalik_020420.txt.gz"
)

with gzip.open(source,"rt") as f:
    header = shlex.split(next(f))
    rows = []
    for line in f:
        if not line.strip():
            continue
        row = shlex.split(line)
        assert len(row)==len(header)+1
        rows.append(row)

d = pd.DataFrame(
    rows,columns=["source_row"]+header
)

assert d.shape==(19203,196)

for c in d.columns[9:]:
    d[c] = pd.to_numeric(d[c],errors="raise")

assert np.isfinite(
    d.iloc[:,9:].to_numpy(dtype=float)
).all()

args.output.parent.mkdir(
    parents=True,exist_ok=True
)

d.to_csv(
    args.output,sep=chr(9),
    index=False,compression="gzip"
)
''')

replay = OUT/"GSE157240_PARSER_REPLAY.tsv.gz"

subprocess.run([
    "python",str(parser),
    "--root",str(ROOT),
    "--output",str(replay)
],check=True)

a = read(
    PARSER/"GSE157240_PARSED_EXPRESSION.tsv.gz"
)

b = read(replay)

assert a.shape==b.shape
assert list(a.columns)==list(b.columns)

# Compare annotations as strings, preserving missingness.
for c in a.columns[:9]:
    assert a[c].fillna("").astype(str).equals(
        b[c].fillna("").astype(str)
    ),c

assert np.array_equal(
    a.iloc[:,9:].to_numpy(dtype=float),
    b.iloc[:,9:].to_numpy(dtype=float)
)

replay.unlink()

print("Reconstructed parsing producer: exact replay PASS")

print("\n=== 7. RELEASE STAGING ===")

if STAGE.exists():
    raise RuntimeError(
        "Release staging already exists; inspect before rerun"
    )

SCRIPTS = STAGE/"scripts/16_external_validation"
PROV = STAGE/"provenance/block2c"
DOCS = STAGE/"docs"

for p in [SCRIPTS,PROV,DOCS]:
    p.mkdir(parents=True,exist_ok=True)

producers = [
    parser,
    REC/"prepare_validation_inputs.py",
    REC/"run_validation_models.R",
    REC/"integrate_validation_results.py",
    OUT/"finalize_block2c.py"
]

registry = []

for p in producers:

    dest = SCRIPTS/p.name

    shutil.copy2(p,dest)

    assert sha(p)==sha(dest)

    registry.append({
        "source":str(p.relative_to(ROOT)),
        "release_path":str(dest.relative_to(STAGE)),
        "sha256":sha(dest)
    })

save(
    registry,
    PROV/"PRODUCER_REGISTRY.tsv"
)

for p in [
    SRC/"VALIDATION_PROTOCOL_v1.0.json",
    OUT/"MANUSCRIPT_CLAIM_AUTHORIZATION_REGISTRY.tsv",
    OUT/"FINAL_LIMITATION_REGISTER.tsv",
    OUT/"FINALIZED_CORRECTION_REGISTER.json"
]:
    shutil.copy2(p,PROV/p.name)

versions = [
    ("Python",platform.python_version()),
    ("pandas",pd.__version__),
    ("numpy",np.__version__)
]

import scipy
versions.append(("scipy",scipy.__version__))

save(
    pd.DataFrame(
        versions,columns=["software","version"]
    ),
    PROV/"SOFTWARE_VERSIONS.tsv"
)

shutil.copy2(
    SRC/"R_SESSION_INFO.txt",
    PROV/"R_SESSION_INFO.txt"
)

(DOCS/"block2c_reproducibility.md").write_text(
    """# Block 2C: External and longitudinal validation

## Scope

GSE73072: seven participant-level primary models and
seven observed-time-weighted sensitivity models.

GSE157240: two exploratory influenza-versus-healthy models.

The deposited expression scale was retained without an
additional transformation. Exact transformation provenance
for GSE157240 remains unresolved. Its results are provisional.

## Execution

Run the producers from the original Influenza_RSV_Project
working directory with the frozen Block 1, Block 2A and
Block 2B dependencies available.

The producers retain historical runtime paths.
The repository alone is not a self-contained runtime bundle.

Use parse_GSE157240.py to reconstruct the parsed input:

python scripts/16_external_validation/parse_GSE157240.py \\\\
  --output runtime_test_logs/B2-C-II-R01/GSE157240_PARSED_EXPRESSION.tsv.gz

Create runtime_test_logs/B2-C-III before running the
preparation, model and integration producers.

The finalization producer requires the original local
execution and provenance records.

## Interpretation

External infection-associated expression concordance does not
establish pathogen specificity, biological IFN independence,
causal regulation or replication of IFN-adjusted contrasts.

No individual-level expression matrices or clinical metadata
are included in this code release.
"""
)

with (PROV/"PRODUCER_SHA256.txt").open("w") as f:
    for r in registry:
        f.write(
            r["sha256"]+"  "+r["release_path"]+"\n"
        )

print("Release producers:",len(producers))

print("\n=== 8. EXTERNAL DEPENDENCY REGISTRY ===")

deps = [
    (
        ROOT/"data/literature/session44/geo/GSE73072/"
        "GSE73072_series_matrix.txt.gz",
        "GSE73072 deposited expression"
    ),
    (
        ROOT/"data/literature/session44/geo/GSE73072/"
        "GPL14604_family.soft.gz",
        "GSE73072 platform annotation"
    ),
    (
        ROOT/"data/literature/session44/geo/GSE157240/"
        "GSE157240_sbst1_norm_RVI_Tsalik_020420.txt.gz",
        "GSE157240 deposited expression"
    ),
    (
        ROOT/"logs/session44/B1-F/GSE157240_SAMPLE_MATCHING.tsv",
        "GSE157240 sample mapping"
    ),
    (
        B1/"evidence/B1-J-FINAL/"
        "GSE73072_EXPRESSION_LINKED_METADATA.tsv",
        "GSE73072 frozen metadata"
    ),
    (
        B1/"evidence/B1-J-FINAL/"
        "GSE73072_SUBJECT_ELIGIBILITY.tsv",
        "GSE73072 frozen eligibility"
    ),
    (
        LOG/"B2-A-05/FROZEN170_IFN_GENE_LEVEL_REGISTRY.tsv",
        "Discovery architecture registry"
    ),
    (
        LOG/"B2-B-IV-A/FINAL_INTEGRATED_CANDIDATES.tsv",
        "Priority candidate registry"
    )
]

records = []

for p,role in deps:
    assert p.is_file(),p
    records.append({
        "path":str(p.relative_to(ROOT)),
        "role":role,
        "sha256":sha(p)
    })

save(
    records,
    OUT/"EXTERNAL_DEPENDENCY_REGISTRY.tsv"
)

print("External dependencies:",len(records))

print("\nB2_C_IV_RELEASE_PREPARATION=PASS")
