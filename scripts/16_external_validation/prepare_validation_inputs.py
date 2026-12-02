from pathlib import Path
import pandas as pd
import numpy as np
import gzip
import hashlib
import json
import re

ROOT = Path.cwd()
OUT = ROOT/"runtime_test_logs/B2-C-III"
L = ROOT/"logs/session44"
B1 = L/"B1-FREEZE/BLOCK1_ELIGIBILITY_FREEZE_v1.0"
GEO = ROOT/"data/literature/session44/geo"

def read(p):
    return pd.read_csv(p, sep="\t", low_memory=False)

def save(d, name):
    d.to_csv(OUT/name, sep="\t", index=False)

def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda:f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()

def boolean(s):
    z = s.astype(str).str.lower()
    assert z.isin(["true","false","1","0"]).all()
    return z.isin(["true","1"])

def entrez(s):
    z = s.astype(str).str.strip().str.replace(
        r"\.0$", "", regex=True
    )
    return z.where(z.str.fullmatch(r"[1-9][0-9]*"))

print("=== 1. PROTECTED SOURCE VERIFICATION ===")

protected = read(B1/"PROTECTED_SOURCE_SHA256.tsv")

for r in protected.itertuples():
    assert sha(ROOT/r.path)==r.sha256, r.path

print("Protected sources:",len(protected),"PASS")

print("\n=== 2. GSE73072 PREPARATION ===")

p = GEO/"GSE73072/GSE73072_series_matrix.txt.gz"

with gzip.open(p,"rt") as f:
    for line in f:
        if line.startswith("!series_matrix_table_begin"):
            break
    else:
        raise RuntimeError("Matrix start missing")

    d = pd.read_csv(f,sep="\t",comment="!")

assert d.shape==(12023,2887)

d = d.rename(columns={d.columns[0]:"feature_id"})
d["feature_id"] = d["feature_id"].astype(str)

assert d["feature_id"].is_unique

meta = read(
    B1/"evidence/B1-J-FINAL/"
    "GSE73072_EXPRESSION_LINKED_METADATA.tsv"
)

subjects = read(
    B1/"evidence/B1-J-FINAL/"
    "GSE73072_SUBJECT_ELIGIBILITY.tsv"
)

eligible = subjects.loc[
    boolean(subjects["primary_longitudinal_eligible"])
].copy()

assert len(eligible)==141
assert eligible["join_key"].is_unique

m = meta.loc[
    meta["join_key"].isin(eligible["join_key"])
].copy()

m["infected"] = boolean(m["infected"]).astype(int)

assert not boolean(m["sham"]).any()
assert m["sample_id"].is_unique
assert m["join_key"].nunique()==141
assert len(m)==2759
assert set(m["sample_id"]).issubset(d.columns)

assert m.groupby("join_key")["infected"].nunique().max()==1

subject_counts = m.drop_duplicates("join_key")
assert subject_counts["infected"].sum()==91

# Recover platform annotation directly.

soft = GEO/"GSE73072/GPL14604_family.soft.gz"

with gzip.open(soft,"rt") as f:

    for line in f:
        if line.startswith("!platform_table_begin"):
            break
    else:
        raise RuntimeError("Platform table missing")

    lines = []

    for line in f:
        if line.startswith("!platform_table_end"):
            break
        lines.append(line)

from io import StringIO

ann = pd.read_csv(
    StringIO("".join(lines)),
    sep="\t",
    dtype=str
)

print("Platform annotation columns:",list(ann.columns))

assert "GENE_ID" in ann.columns
candidates = ["GENE_ID"]
assert "ID" in ann.columns

a = ann[["ID",candidates[0]]].rename(
    columns={
        "ID":"feature_id",
        candidates[0]:"entrez_id"
    }
)

assert a["feature_id"].is_unique

a["entrez_id"] = entrez(a["entrez_id"])

a = d[["feature_id"]].merge(
    a,on="feature_id",how="left",
    validate="one_to_one"
)

a["strict_mapping"] = (
    a["entrez_id"].notna()
    & ~a["entrez_id"].duplicated(keep=False)
)

save(a,"GSE73072_FEATURE_MAPPING.tsv")
save(m,"GSE73072_METADATA.tsv")

d[["feature_id"]+m["sample_id"].tolist()].to_csv(
    OUT/"GSE73072_EXPRESSION.tsv.gz",
    sep="\t",index=False,compression="gzip"
)

print("Longitudinal samples:",len(m))
print("Strictly mapped features:",a.strict_mapping.sum())

del d

print("\n=== 3. GSE157240 PREPARATION ===")

p = ROOT/(
    "runtime_test_logs/B2-C-II-R01/"
    "GSE157240_PARSED_EXPRESSION.tsv.gz"
)

d = read(p)

assert d.shape==(19203,196)

m = read(L/"B1-F/GSE157240_SAMPLE_MATCHING.tsv")

assert len(m)==187
assert m["matching_status"].eq("UNIQUE_MATCH").all()
assert m["expression_sample"].is_unique
assert m["geo_sample"].is_unique

m = m.loc[m["clinical_status"].isin([
    "Influenza virus infected patient",
    "healthy_ctrl"
])].copy()

m["infected"] = m["clinical_status"].eq(
    "Influenza virus infected patient"
).astype(int)

assert len(m)==85
assert m["infected"].sum()==65
assert m["Sex"].isin(["FEMALE","MALE"]).all()

assert set(m["expression_sample"]).issubset(d.columns)

a = d[[
    "ENSEMBL_gene_ID",
    "gene_symbol",
    "entrezgene_id"
]].rename(columns={
    "ENSEMBL_gene_ID":"feature_id",
    "entrezgene_id":"entrez_id"
})

assert a["feature_id"].is_unique

a["entrez_id"] = entrez(a["entrez_id"])

a["strict_mapping"] = (
    a["entrez_id"].notna()
    & ~a["entrez_id"].duplicated(keep=False)
)

save(a,"GSE157240_FEATURE_MAPPING.tsv")
save(m,"GSE157240_METADATA.tsv")

d = d.rename(columns={"ENSEMBL_gene_ID":"feature_id"})

d[["feature_id"]+m["expression_sample"].tolist()].to_csv(
    OUT/"GSE157240_EXPRESSION.tsv.gz",
    sep="\t",index=False,compression="gzip"
)

print("Influenza/healthy samples:",len(m))
print("Strictly mapped features:",a.strict_mapping.sum())

print("\nVALIDATION_INPUT_PREPARATION=PASS")
