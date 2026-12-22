#!/usr/bin/env python3
"""G0/G1: qualify frozen memberships, sample labels and probe coverage without reading expression values."""
import argparse
import collections
import csv
import datetime as dt
import gzip
import hashlib
import os
from pathlib import Path
import re
import sys
import pandas as pd

EXPECTED_SHA = "6759320c70efdd0dc03a101e93f6c841ccdc0b661b2877d4e3a747fb58b5f33e"
ARCH = "results/figure2_influenza_centered/frozen_submission_v5/tables/Figure2C_v8_replicated_170_gene_architecture.tsv"
S11 = "results/session39_additional_supplementary_tables/frozen/S11/workbook/Supplementary_Table_S11_Evidence_Weighted_Gene_Prioritization_v1.0.xlsx"
STRICT = "logs/session44/B2-C-FREEZE/BLOCK2C_FINAL_FREEZE_v1.0/evidence/B2-C-III/STRICT10_EXTERNAL_VALIDATION.tsv"
ANNOT = "data/interim/DS001_GSE38900/annotation/GPL10558_annotation_clean.tsv"
IFNDIR = "logs/session44/B2-A-FREEZE/BLOCK2A_FINAL_FREEZE_v1.0/accepted_evidence/B2-A-06B-R02"
REG = "runtime_test_logs/NN-04E-02A/PUBLISHED_DATASET_ACCESSION_REGISTRY.tsv"

def sha(p):
    with p.open("rb") as f:
        h=hashlib.sha256()
        for b in iter(lambda: f.read(1048576), b""): h.update(b)
        return h.hexdigest()

def normalized(s):
    return re.sub(r"[^a-z0-9]", "", str(s).lower())

def col(df, aliases):
    exact = [c for c in df.columns if normalized(c) in set(aliases)]
    return exact[0] if len(exact)==1 else None

def ids_only(matrix):
    rows=[]
    in_table=False
    finished=False
    header=None
    with gzip.open(matrix,"rt",encoding="utf-8-sig",newline="") as f:
        for line in f:
            if line.rstrip("\r\n") == "!series_matrix_table_begin":
                if in_table: raise ValueError("Repeated matrix begin")
                in_table=True
                header=next(csv.reader([next(f)],delimiter="\t"))
                continue
            if not in_table: continue
            if line.rstrip("\r\n") == "!series_matrix_table_end":
                finished=True
                break
            # Only the first tab-delimited field is interpreted.
            rows.append(line.partition("\t")[0].strip('"\r\n'))
    if not finished or not rows or len(rows)!=len(set(rows)) or not header or header[0]!="ID_REF":
        raise ValueError("Missing/duplicate probe IDs or invalid matrix boundaries")
    return header[1:], set(rows)

def annotation_coverage(ann, probes):
    pc="probe_id" if "probe_id" in ann.columns else None
    gc="gene_symbol" if "gene_symbol" in ann.columns else None
    if not pc or not gc:
        return None, pc, gc
    a=ann[[pc,gc]].copy()
    a.columns=["probe","gene"]
    a["probe"]=a["probe"].str.strip()
    a["gene"]=a["gene"].str.strip()
    a=a[a["probe"].isin(probes)]
    # Reject ambiguous annotation or missing symbols; avoid splitting multi-gene probes.
    bad = a["gene"].str.lower().isin({"","na","n/a","null","nan","---","unknown"}) | a["gene"].str.contains(r"[|;,/\s]",regex=True)
    bad_probes=set(a.loc[bad,"probe"])
    a=a[~a["probe"].isin(bad_probes)].drop_duplicates()
    multi=set(a.groupby("probe")["gene"].nunique().loc[lambda s:s>1].index)
    a=a[~a["probe"].isin(multi)]
    return a,pc,gc

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",required=True,type=Path)
    ap.add_argument("--preflight",required=True,type=Path)
    args=ap.parse_args()
    root=args.root.resolve(strict=True)
    pf=args.preflight if args.preflight.is_absolute() else root/args.preflight
    pf=pf.resolve(strict=True)
    matrix=pf/"GSE111368_series_matrix.txt.gz"
    mfile=pf/"sample_metadata_raw.tsv"
    paths=[root/p for p in [ARCH,S11,STRICT,ANNOT]]
    for p in [matrix,mfile,*paths]:
        if not p.is_file(): raise FileNotFoundError(p)
    ts=dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ")
    out=root/"results/p1_additional_evidence/qualification"/("P1A_"+ts)
    out.mkdir(parents=True,exist_ok=False)
    report=(out/"P1A_qualification_report.txt").open("w",encoding="utf-8")
    def log(s=""):
        print(s,flush=True)
        print(s,file=report,flush=True)
    try:
        log("=== P1-A QUALIFICATION v1.1: METADATA / PROBE IDENTIFIERS ONLY ===")
        log("OUT="+str(out))
        digest=sha(matrix)
        if digest!=EXPECTED_SHA: raise ValueError("GSE111368 matrix differs from preflight checksum")
        log("MATRIX_SHA256_CHECK=PASS")
        meta=pd.read_csv(mfile,sep="\t",dtype=str,keep_default_na=False)
        t1=meta[meta["char_timepoint"].eq("T1")].copy()
        iav=t1[t1["char_flu_type"].isin(["A","H1N1","H3N2"])].copy()
        if len(t1)!=109 or len(iav)!=97 or iav["char_subject_id"].nunique()!=97 or iav["char_subject_id"].eq("").any():
            raise ValueError("Cohort does not reproduce verified unique patient counts")
        if set(iav["char_t1severity"])!={"1","2","3"}:
            raise ValueError("Unexpected severity codes")
        log("COHORT=97 unique first-visit IAV; NO healthy/B/repeated visits included")
        log(iav["char_t1severity"].value_counts().sort_index().to_string())
        log("BACTERIAL_STATUS_BY_SEVERITY:")
        log(pd.crosstab(iav["char_t1severity"],iav["char_bacterial_status"]).to_string())
        log("KNOWN_BACTERIAL_N="+str(iav["char_bacterial_status"].isin(["Yes","No"]).sum()))
        for c in ["char_age","char_day_of_illness"]:
            x=pd.to_numeric(iav[c],errors="coerce")
            log(f"{c}: missing={x.isna().sum()}; min={x.min()}; max={x.max()}")
        log("SEX_COUNTS="+str(iav["char_sex"].value_counts().to_dict()))
        for c in [x for x in meta.columns if "data_processing" in x.lower()]:
            for v in meta[c].drop_duplicates():
                log(f"SUBMITTER_PROCESSING {c}: {v[:1800]}")
        fields=["gsm","char_subject_id","char_flu_type","char_t1severity","char_age","char_sex","char_day_of_illness","char_bacterial_status"]
        iav[fields].to_csv(out/"IAV_T1_metadata_candidate.tsv",sep="\t",index=False)
        log("\n=== FROZEN 170 AGREEMENT ===")
        a=pd.read_csv(paths[0],sep="\t",dtype=str,keep_default_na=False)
        w=pd.read_excel(paths[1],sheet_name="Master_170",dtype=str,keep_default_na=False)
        if len(a)!=170 or len(w)!=170 or a.gene_symbol.nunique()!=170 or w.gene_symbol.nunique()!=170: raise ValueError("Frozen table cardinality violation")
        if set(a.gene_symbol)!=set(w.gene_symbol) or "" in set(a.gene_symbol): raise ValueError("Frozen 170 membership mismatch")
        aa=a.set_index("gene_symbol")
        ww=w.set_index("gene_symbol").loc[aa.index]
        fl=pd.to_numeric(aa["flu_logFC"],errors="raise")
        wf=pd.to_numeric(ww["discovery_iav_logFC"],errors="raise")
        if fl.isna().any() or wf.isna().any() or (fl*wf<=0).any(): raise ValueError("Frozen IAV direction disagreement")
        log("FROZEN170_MEMBERSHIP_AND_SIGN_AGREEMENT=PASS")
        log("FROZEN170_CLASS_COUNTS="+str(a["architecture_class"].value_counts().to_dict()))
        log("FROZEN170_SIGN_COUNTS="+str(fl.gt(0).map({True:"UP",False:"DOWN"}).value_counts().to_dict()))
        log("FROZEN170_MAX_ABS_LOGFC_DIFFERENCE="+str((fl-wf).abs().max()))
        s11dir=paths[1].parent.parent
        for p in sorted((s11dir/"provenance").glob("*FREEZE_SHA256*.txt")):
            log("S11_MANIFEST="+str(p.relative_to(root)))
            matches=[ln for ln in p.read_text(errors="replace").splitlines() if paths[1].name in ln]
            log("S11_WORKBOOK_HASH_IN_MANIFEST="+str(any(ln.split()[0]==sha(paths[1]) for ln in matches if ln.split())))
        for p in paths:
            log(f"INPUT_SHA256 {sha(p)}  {p.relative_to(root)}")
        log("\n=== STRICT10 EXISTING RELEASE ===")
        s=pd.read_csv(paths[2],sep="\t",dtype=str,keep_default_na=False)
        log(f"SHAPE={s.shape}; COLUMNS={list(s.columns)}")
        strict=None
        required={"frozen_gene_symbol","strict_priority_candidate","current_entrez_id","current_gene_symbol","flu_logFC","flu_vs_rsv_logFC"}
        if required.issubset(s.columns):
            flag=s["strict_priority_candidate"].str.strip().str.lower()
            log("STRICT_PRIORITY_FLAG_COUNTS="+str(flag.value_counts().to_dict()))
            if not set(flag).issubset({"true","false","1","0","1.0","0.0","yes","no"}):
                log("STRICT10_FLAG_ENCODING_REVIEW_REQUIRED")
            else:
                z=s[flag.isin({"true","1","1.0","yes"})].copy()
                gs=sorted(set(z["frozen_gene_symbol"].str.strip())-{""})
                log("STRICT10_FLAGGED_UNIQUE_GENE_COUNT="+str(len(gs)))
                log("STRICT10_GENES="+",".join(gs))
                if len(gs)==10 and set(gs).issubset(set(a.gene_symbol)):
                    zcols=["frozen_gene_symbol","current_gene_symbol","current_entrez_id","flu_logFC","flu_vs_rsv_logFC"]
                    z=z[zcols].drop_duplicates()
                    if len(z)!=10 or z["frozen_gene_symbol"].nunique()!=10:
                        log("STRICT10_ID_OR_EFFECT_CONFLICT: review before freezing")
                    else:
                        z=z.set_index("frozen_gene_symbol").loc[gs]
                        v=pd.to_numeric(z["flu_logFC"],errors="raise")
                        ref=fl.loc[gs]
                        if (v*ref<=0).any() or not ((v-ref).abs()<=1e-7).all():
                            log("STRICT10_DISCOVERY_LOGFC_DISAGREEMENT")
                        else:
                            strict=set(gs)
                            log("STRICT10_MEMBERSHIP_AND_IAV_EFFECT_AGREEMENT=PASS")
                            log(z.to_string())
                            z.reset_index().to_csv(out/"strict10_candidate_membership.tsv",sep="\t",index=False)
                else:
                    log("STRICT10_MEMBERSHIP_REVIEW_REQUIRED")
        else:
            log("STRICT10_EXPECTED_COLUMN_MISSING")
        for mp in [paths[2].parent/"OUTPUT_SHA256.txt",root/"logs/session44/B2-C-FREEZE/BLOCK2C_FINAL_FREEZE_v1.0/FREEZE_SHA256.txt"]:
            if mp.is_file():
                lines=[ln for ln in mp.read_text(errors="replace").splitlines() if paths[2].name in ln]
                log(f"STRICT10_MANIFEST {mp.name}: matches={len(lines)}; hash_verified={any(ln.split()[0]==sha(paths[2]) for ln in lines if ln.split())}")
        log("STRICT10_FREEZE_PROVENANCE_FILES:")
        strictdir=root/"logs/session44/B2-C-FREEZE/BLOCK2C_FINAL_FREEZE_v1.0"
        for p in sorted(strictdir.rglob("*")):
            if p.is_file() and ("manifest" in p.name.lower() or "sha256" in p.name.lower() or "strict10" in p.name.lower()):
                log(str(p.relative_to(root)))
        log("\n=== MATRIX PROBE-IDENTIFIER COVERAGE ===")
        gsm,probes=ids_only(matrix)
        if gsm!=meta.gsm.tolist(): raise ValueError("Matrix IDs differ from metadata order")
        log(f"MATRIX_PROBES={len(probes)}; SAMPLE_HEADERS={len(gsm)}")
        ann=pd.read_csv(paths[3],sep="\t",dtype=str,keep_default_na=False)
        log(f"ANNOTATION_SHAPE={ann.shape}; COLUMNS={list(ann.columns)}")
        log(ann.head(3).to_string(index=False,max_cols=14))
        mapping,pc,gc=annotation_coverage(ann,probes)
        if mapping is None:
            log(f"COVERAGE=REVIEW_REQUIRED: annotation columns unresolved; probe={pc}; gene={gc}")
        else:
            log(f"ANNOTATION_COLUMNS={pc},{gc}")
            counts=mapping.groupby("gene")["probe"].nunique()
            genes=pd.DataFrame({"gene_symbol":aa.index,"discovery_iav_logFC":fl.values,"architecture_class":aa.architecture_class.values})
            genes["n_unambiguous_matrix_probes"]=genes.gene_symbol.map(counts).fillna(0).astype(int)
            if strict is not None: genes["strict10_candidate"]=genes.gene_symbol.isin(strict)
            genes.to_csv(out/"frozen170_probe_coverage.tsv",sep="\t",index=False)
            mapping[mapping.gene.isin(set(a.gene_symbol))].to_csv(out/"frozen170_unambiguous_probe_map.tsv",sep="\t",index=False)
            log(f"UNAMBIGUOUS_MAPPED_PROBES={len(mapping)}")
            for name,grp in genes.groupby("architecture_class"):
                log(f"COVERAGE {name}={(grp.n_unambiguous_matrix_probes>0).sum()}/{len(grp)}")
            log(f"COVERAGE ALL170={(genes.n_unambiguous_matrix_probes>0).sum()}/170")
            log("UNMAPPED170="+",".join(genes.loc[genes.n_unambiguous_matrix_probes.eq(0),"gene_symbol"]))
            if strict is not None:
                sg=genes[genes.strict10_candidate]
                log(f"COVERAGE STRICT10={(sg.n_unambiguous_matrix_probes>0).sum()}/10")
                log(sg[["gene_symbol","n_unambiguous_matrix_probes"]].to_string(index=False))
        log("\n=== IFN REFERENCE SOURCE DISCOVERY (NOT FROZEN) ===")
        refdir=root/IFNDIR
        for p in sorted(refdir.glob("*")):
            if p.is_file() and ("ifn" in p.name.lower() or "reference" in p.name.lower()):
                log(f"{p.name} ({p.stat().st_size} bytes)")
                if "verified_historical_reference_features" in p.name.lower() and p.suffix.lower()==".tsv":
                    q=pd.read_csv(p,sep="\t",dtype=str,keep_default_na=False)
                    log(f"REFERENCE_SHAPE={q.shape}; COLUMNS={list(q.columns)}")
                    log(q.head(4).to_string(index=False,max_cols=12))
        for name in ["PLATFORM_REFERENCE_MEMBERSHIP.tsv","IFN220_FEATURE_STANDARDIZATION_AUDIT.tsv","IFN220_RECONSTRUCTION_CONCORDANCE.tsv"]:
            p=refdir/name
            if p.is_file():
                q=pd.read_csv(p,sep="\t",dtype=str,keep_default_na=False)
                log(f"IFN_REFERENCE_FILE={name}; SHA256={sha(p)}; SHAPE={q.shape}; COLUMNS={list(q.columns)}")
                log(q.head(5).to_string(index=False,max_cols=20))
        p=refdir/"reconstruct_ifn_sample_scores.py"
        if p.is_file():
            log("RECONSTRUCTION_SCRIPT_SHA256="+sha(p))
            lines=p.read_text(errors="replace").splitlines()
            picks=[(i,line) for i,line in enumerate(lines,1) if re.search(r"IFN220|PLATFORM_REFERENCE_MEMBERSHIP|IFN220_FEATURE_STANDARDIZATION_AUDIT",line,re.I)]
            for i,line in picks[:35]: log(f"REFERENCE_CODE_LINE {i}: {line[:400]}")
        log("IFN_REFERENCE_MEMBERSHIP=REVIEW_REQUIRED: distinguish historical feature list from actual IFN220 membership; resolve gene-ID overlap before protocol freeze")
        log("\n=== PUBLISHED DATASET REGISTRY ===")
        rp=root/REG
        if rp.exists():
            r=pd.read_csv(rp,sep="\t",dtype=str,keep_default_na=False)
            log(f"REGISTRY_COLUMNS={list(r.columns)}")
            log(f"REGISTRY_SHA256={sha(rp)}")
            log("GSE111368 matches are from published benchmark registry; confirm no outcome-guided use of this cohort in frozen signature creation.")
        log("\nG0=REVIEW_REQUIRED; G1=REVIEW_REQUIRED; G2=NOT_RUN; G3=NOT_RUN")
        log("EXPRESSION_VALUES_INTERPRETED=NO; OUTCOME_ASSOCIATION_TESTS=NO")
        log("REPORT="+str(out/"P1A_qualification_report.txt"))
    finally:
        report.close()
    return 0
if __name__=="__main__":
    sys.exit(main())
