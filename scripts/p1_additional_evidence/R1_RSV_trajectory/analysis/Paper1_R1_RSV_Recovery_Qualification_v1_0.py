#!/usr/bin/env python3
"""G0/G1 R1 qualification: metadata, checksums, and Entrez feature IDs only.
No numeric expression parsing, score computation, clinical outcomes, or hypothesis tests.
"""
import argparse, csv, datetime as dt, gzip, hashlib, json, os, re, shutil, subprocess, sys
from collections import Counter, defaultdict
from pathlib import Path, PurePosixPath
import pandas as pd

ACC="GSE188427"
URL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE188nnn/GSE188427/matrix/GSE188427_series_matrix.txt.gz"
PLATFORM="GPL25336"
EXPECTED_SAMPLES=353
EXPECTED_FEATURES=18604
DISCOVERY="GSE38900"
SOURCE="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE188427"
RECOVERY_PAPER="https://doi.org/10.1186/s12985-026-03400-1"
R1_DIR="results/p1_additional_evidence/R1_RSV_recovery_qualification"

def req(ok,msg):
    if not ok:raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""):h.update(b)
    return h.hexdigest()
def verify(folder,name):
    seen=set()
    for line in (folder/name).read_text().splitlines():
        m=re.fullmatch(r"([0-9a-f]{64})  (.+)",line);req(m is not None,"Bad manifest line")
        h,r=m.groups();p=PurePosixPath(r)
        req(not p.is_absolute() and ".." not in p.parts and r not in seen,"Bad manifest path")
        seen.add(r);q=folder/r;req(q.is_file() and not q.is_symlink() and sha(q)==h,"Checksum failure: "+str(q))
    req(bool(seen),"Empty manifest")
def seal(out):
    fs=sorted(p for p in out.rglob("*") if p.is_file() and p.name!="QUALIFICATION_SHA256.txt")
    (out/"QUALIFICATION_SHA256.txt").write_text("".join(f"{sha(p)}  {p.relative_to(out)}\n" for p in fs))
def tab(p):return pd.read_csv(p,sep="\t",dtype=str,keep_default_na=False)
def save(df,p):df.to_csv(p,sep="\t",index=False,na_rep="NA")
def key(s):return re.sub(r"[^a-z0-9]+","_",s.strip().lower()).strip("_")
def stable(v):
    s=str(v).strip()
    if not re.fullmatch(r"[1-9][0-9]*",s):return ""
    return "729230" if s=="1231" else s

def inventory(root,out,log):
    paths=[]; matrices=[]; discovery=[]; registry=[]
    for dp,ds,fs in os.walk(root):
        ds[:]=[d for d in ds if d not in {".git","__pycache__",".ipynb_checkpoints",".snakemake"}]
        p=Path(dp)
        if p==root/R1_DIR:ds[:]=[];continue
        for f in fs:
            lf=f.lower(); q=p/f
            if not q.is_file() or q.is_symlink():continue
            if ACC.lower() in lf:
                paths.append({"path":str(q.relative_to(root)),"bytes":q.stat().st_size})
                if f==ACC+"_series_matrix.txt.gz":matrices.append(q)
            if DISCOVERY.lower() in lf and lf.endswith(".gz") and "series_matrix" in lf:discovery.append(q)
            if q.suffix.lower() in {".tsv",".txt",".csv",".json",".md"} and re.search("registry|manifest|accession|dataset",lf) and q.stat().st_size<=2_000_000:
                registry.append(q)
    hits=[]
    for q in registry:
        try:
            lines=q.read_text(errors="replace").splitlines()
            for i,l in enumerate(lines,1):
                if re.search(r"\bGSE188427\b",l,re.I):
                    hits.append({"path":str(q.relative_to(root)),"line":i,"context":l[:500]})
        except OSError:continue
    save(pd.DataFrame(paths,columns=["path","bytes"]),out/"existing_accession_file_inventory.tsv")
    save(pd.DataFrame(hits,columns=["path","line","context"]),out/"existing_accession_registry_mentions.tsv")
    log(f"PRIOR_EXPOSURE_BOUNDED_SCAN: accession_named_files={len(paths)}; small_registry_manifest_files_scanned={len(registry)}; matched_rows={len(hits)}")
    log("This inventory is not proof of no previous outcome-guided use or patient overlap.")
    for row in hits[:12]:log(f"  REGISTRY_MATCH {row['path']}:{row['line']}")
    return matrices,discovery

def download_matrix(out,prior,log):
    if prior:
        h={sha(q) for q in prior}
        req(len(h)==1,"Multiple existing GSE188427 matrices with nonidentical hashes")
        p=sorted(prior)[0];log(f"REUSE_EXISTING_FILE={p}")
    else:
        p=out/(ACC+"_series_matrix.txt.gz")
        temp=p.with_suffix(p.suffix+".part")
        log("DOWNLOAD_URL="+URL)
        subprocess.run(["curl","--fail","--location","--silent","--show-error","--retry","2","--connect-timeout","20","--max-time","360","--output",str(temp),URL],check=True)
        temp.replace(p)
    log(f"MATRIX_BYTES={p.stat().st_size}; MATRIX_SHA256={sha(p)}")
    save(pd.DataFrame([{"accession":ACC,"source_url":URL,"matrix_path":str(p),"bytes":p.stat().st_size,"sha256":sha(p),"source_record":SOURCE,"license":"Public GEO processed data; record-specific reuse terms/publisher caveats to review before redistribution"}]),out/"matrix_provenance.tsv")
    return p

def parse_geo(p,features):
    fields=defaultdict(list); series=[]; ids=[]; head=None;start=False;end=False
    with gzip.open(p,"rt",encoding="utf-8-sig",newline="") as f:
        for line in f:
            line=line.rstrip("\r\n")
            if line=="!series_matrix_table_begin":
                head=next(csv.reader([next(f).rstrip("\r\n")],delimiter="\t"))
                req(head[0]=="ID_REF","Missing ID_REF header")
                start=True
                if not features:break
                continue
            if start:
                if line=="!series_matrix_table_end":end=True;break
                if not line:continue
                # Only identify the first field and tab count; no expression token parsing.
                first,sep,rest=line.partition("\t");req(bool(sep),"Malformed matrix row")
                req(rest.count("\t")==len(head)-2,"Matrix row width differs")
                ids.append(first.strip('"'));continue
            if line.startswith("!Sample_"):
                row=next(csv.reader([line],delimiter="\t"));fields[row[0][8:]].append(row[1:])
            elif line.startswith("!Series_"):
                series.append(line)
        if features:
            req(end,"Missing matrix table end")
            # Complete gzip stream for CRC validation, without interpreting numeric matrix values.
            for line in f:pass
    req(start and head is not None,"Missing matrix header")
    samples=head[1:];req(len(samples)==len(set(samples)),"Duplicate GSM")
    req(all(re.fullmatch(r"GSM\d+",x) for x in samples),"Unexpected sample identifier")
    md=pd.DataFrame({"gsm":samples})
    for name,arrays in fields.items():
        for j,vals in enumerate(arrays):
            if len(vals)!=len(samples):continue
            if name=="characteristics_ch1":
                rawcol=f"characteristics_ch1_{j+1:02d}";md[rawcol]=vals
                keyed=defaultdict(dict)
                for i,v in enumerate(vals):
                    if ":" in v:
                        k,val=v.split(":",1);keyed[key(k)][i]=val.strip()
                for k,d in keyed.items():
                    if not k:continue
                    dest="char_"+k
                    if dest not in md:md[dest]=""
                    for i,v in d.items():
                        prev=md.at[i,dest]
                        req(not prev or prev==v,"Conflicting characteristic for "+dest)
                        md.at[i,dest]=v
            else:
                dest=name if len(arrays)==1 else name+"_"+str(j+1)
                md[dest]=vals
    req("geo_accession" in md and md.geo_accession.tolist()==samples,"Sample metadata/matrix mismatch")
    return md,ids,series

def metadata_diagnostics(md,out,log):
    miss={"","na","n/a","nan","null","unknown","not available","not applicable","-"}
    stats=[]
    log("=== R1 METADATA SCHEMA ===")
    for c in md.columns:
        if not (c.startswith("char_") or c in {"title","source_name_ch1","platform_id","description","data_processing","organism_ch1","characteristics_ch1_01","characteristics_ch1_02","characteristics_ch1_03","characteristics_ch1_04"}):continue
        vals=md[c].astype(str); n=int(vals.str.strip().str.lower().isin(miss).sum()); u=int(vals.nunique())
        stats.append({"field":c,"n":len(vals),"missing_like":n,"distinct":u})
        log(f"FIELD {c}: n={len(vals)}; missing_like={n}; distinct={u}")
        if u<=20 and c!="data_processing":
            for v,k in vals.value_counts(dropna=False).items():log(f"  COUNT {c} | {str(v)[:180]!r} | {k}")
    save(pd.DataFrame(stats),out/"metadata_field_inventory.tsv")
    # Candidate pairing fields need review; never parse or infer patient identity from array file order.
    subj=[c for c in md if c.startswith("char_") and re.search(r"(^|_)(subject|patient|participant|donor)(_|$)",c)]
    time=[c for c in md if c.startswith("char_") and re.search(r"(^|_)(day|visit|timepoint|time_point|time|followup|follow_up)(_|$)",c)]
    group=[c for c in md if c.startswith("char_") and re.search("group|diagnos|disease|severity|clinical|status|hospital|infection",c)]
    log("SUBJECT_FIELDS="+str(subj));log("TIMEPOINT_FIELDS="+str(time));log("GROUP_FIELDS="+str(group))
    for s in subj:
        log(f"SUBJECT_FIELD {s}: distinct={md[s].replace('',pd.NA).nunique()}; repeated_values={int((md[s].value_counts().drop(labels=[''],errors='ignore')>1).sum())}")
    for s in subj:
        for t in time:
            d=md.loc[~md[s].str.lower().isin(miss)&~md[t].str.lower().isin(miss),[s,t]]
            if not len(d):continue
            dup=int(d.duplicated([s,t],keep=False).sum())
            log(f"CANDIDATE_PAIRING {s} x {t}: n_nonmissing={len(d)}; duplicate_subject_time_rows={dup}; distinct_subjects={d[s].nunique()}")
            xt=pd.crosstab(d[s],d[t])
            if xt.shape[1]<=12:
                present=xt.gt(0)
                for i,c1 in enumerate(present.columns):
                    for c2 in present.columns[i+1:]:
                        log(f"  CANDIDATE_PAIRED_COUNTS {c1!r} / {c2!r}: {int((present[c1]&present[c2]).sum())}")
    # diagnostic only; title or array-name tokens cannot establish a longitudinal patient join.
    log("PAIRING=REVIEW_REQUIRED; explicit source-defined patient and visit labels must be approved before freeze.")

def program_coverage(a,ids,out,log):
    pf=a/"evidence/protocol_frozen";program=tab(pf/"frozen170_program.tsv")
    log("FROZEN170_COLUMNS="+str(list(program.columns)))
    req({"gene_symbol","entrez_id","direction"}.issubset(program.columns),"Frozen program fields missing")
    req(len(program)==program.entrez_id.nunique()==170 and program.gene_symbol.is_unique,"Frozen target membership differs")
    classcol=next((x for x in ["architecture_class","class","architecture"] if x in program),None)
    req(classcol is not None,"Frozen architecture class field unresolved")
    log("ARCHITECTURE_CLASS_COUNTS="+str(program[classcol].value_counts().to_dict()))
    shared=program[program[classcol].str.strip().str.lower().eq("shared core")].copy()
    req(len(shared)==130,"Expected 130 frozen shared-core genes")
    shared["stable_entrez"]=shared.entrez_id.map(stable)
    req(shared.stable_entrez.ne("").all() and shared.stable_entrez.is_unique,"Stable IDs unresolved")
    direction=pd.to_numeric(shared.direction,errors="raise").astype(int)
    req(set(direction).issubset({-1,1}),"Unexpected frozen direction values")
    features=defaultdict(list);unparsed=0
    for f in ids:
        m=re.fullmatch(r"([1-9]\d*)_at",f)
        if m:features[stable(m.group(1))].append(f)
        else:unparsed+=1
    req(len(set(ids))==len(ids),"Duplicate matrix feature identifier")
    shared["feature_ids"]=shared.stable_entrez.map(lambda x:";".join(features.get(x,[])))
    shared["n_mapped_features"]=shared.stable_entrez.map(lambda x:len(features.get(x,[])))
    shared["coverage_status"]=shared.n_mapped_features.map(lambda n:"MEASURABLE" if n==1 else ("AMBIGUOUS" if n>1 else "NOT_MEASURABLE"))
    save(shared,out/"frozen_shared130_entrez_coverage.tsv")
    counts=shared.coverage_status.value_counts().to_dict();m=shared.coverage_status.eq("MEASURABLE")
    log(f"ENTREZ_FEATURE_IDS_PARSED={len(ids)-unparsed}/{len(ids)}; source RMA gene-level alternative CDF")
    log(f"SHARED130_COVERAGE={int(m.sum())}/130; status={counts}")
    ok=m.sum()>=117 and not shared.coverage_status.eq("AMBIGUOUS").any()
    for sign in sorted(set(direction)):
        total=int(direction.eq(sign).sum());obs=int((m&direction.eq(sign)).sum())
        log(f"SHARED130_DIRECTION_{sign}_COVERAGE={obs}/{total}")
        ok=ok and obs/total>=.8
    log("UNMEASURABLE_SHARED130="+",".join(shared.loc[~m,"gene_symbol"]))
    log("COVERAGE_CANDIDATE_GATE="+("PASS" if ok else "HOLD"))
    log("RSV SIGN CHECK=REVIEW_REQUIRED against original frozen RSV effects; P1-A numeric direction was frozen for IAV.")
    return ok

def discovery_overlap(discovery,md,out,log):
    log("=== GSE38900 DISCOVERY OVERLAP AUDIT (METADATA ONLY) ===")
    rows=[]
    for p in sorted(discovery):
        try:
            d,_,series=parse_geo(p,False)
            match=set(d.gsm)&set(md.gsm)
            columns=[c for c in d if c.startswith("char_") and re.search("subject|patient|participant|donor",c)]
            log(f"DISCOVERY_MATRIX={p}; n={len(d)}; shared_GSM={len(match)}; subject_id_columns={columns}")
            rows.append({"file":str(p),"n_samples":len(d),"shared_GSM":len(match),"candidate_subject_fields":";".join(columns),"source_sha256":sha(p)})
            for c in columns:
                for b in [c for c in md if c.startswith("char_") and re.search("subject|patient|participant|donor",c)]:
                    common=set(x for x in d[c] if x.strip())&set(x for x in md[b] if x.strip())
                    log(f"  ID_TOKEN_OVERLAP {c} / {b}: {len(common)} (not cross-study identity proof)")
        except (OSError,ValueError,EOFError,csv.Error) as exc:log(f"DISCOVERY_MATRIX_METADATA_REVIEW_REQUIRED {p}: {exc}")
    save(pd.DataFrame(rows,columns=["file","n_samples","shared_GSM","candidate_subject_fields","source_sha256"]),out/"discovery_overlap_metadata_audit.tsv")
    if not discovery:log("NO_LOCAL_GSE38900_GEO_MATRIX_IDENTIFIED; source publication and primary metadata review needed")
    log("GSE38900 and GSE188427 share investigators and pediatric RSV context; different GSMs alone do not prove subject independence.")
    log("OVERLAP_STATUS=UNRESOLVED_UNTIL_SOURCE_TIMELINE_AND_IDS_REVIEWED")

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,required=True);ap.add_argument("--p1a-release",type=Path,required=True)
    a=ap.parse_args();root=a.root.resolve(strict=True);rel=(root/a.p1a_release).resolve(strict=True)
    out=root/R1_DIR/("R1_"+dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ"));out.mkdir(parents=True)
    report=out/"R1_qualification_report.txt";rc=0
    with report.open("w",encoding="utf-8") as f:
        def log(msg):print(msg,flush=True);print(msg,file=f,flush=True)
        log("=== PAPER 1 | R1 RSV RECOVERY QUALIFICATION v1.0 ===");log("OUT="+str(out))
        log("SCOPE=metadata + feature IDs only; no expression-value analysis")
        try:
            verify(rel,"RELEASE_SHA256.txt");log("P1A_SOURCE_RELEASE_CHECKSUM=PASS")
            prior,disc=inventory(root,out,log)
            mat=download_matrix(out,prior,log)
            md,ids,series=parse_geo(mat,True)
            req(len(md)==EXPECTED_SAMPLES,"Expected 353 GEO samples")
            req(len(ids)==EXPECTED_FEATURES,"Expected 18604 deposited gene-level feature rows")
            req(set(md.platform_id)=={PLATFORM},"Unexpected array platform")
            log(f"GZIP_METADATA_MATRIX_JOIN=PASS; samples={len(md)}; rows={len(ids)}; platform={PLATFORM}")
            save(md,out/"GSE188427_metadata_raw.tsv")
            save(pd.DataFrame({"feature_id":ids}),out/"GSE188427_feature_ids_only.tsv")
            (out/"GSE188427_series_metadata.txt").write_text("\n".join(series)+"\n")
            metadata_diagnostics(md,out,log)
            ok=program_coverage(rel,ids,out,log)
            discovery_overlap(disc,md,out,log)
            review={"activation_question":"Does the prespecified, discovery-frozen shared RSV/IAV 130-gene program decline within the same RSV-infected children between acute presentation and day 30, with day 180 context?","prior_publication":RECOVERY_PAPER,"scope":"Not a new discovery of RSV recovery programs; targeted trajectory of frozen shared core only; no outcome-derived gene selection.","candidate_primary":"Within-patient day30 minus day1 signed score (paired), using one source-verified sample per patient per visit; candidate primary family of one.","candidate_scale":"Each gene and composite standardized using the fixed eligible acute RSV baseline cohort; apply identical reference to follow-up samples; no across-visit restandardization. Healthy baseline controls descriptive only, not age-matched at follow-up.","candidate_secondary":"Day180 vs day1, day180 vs day30, with separate prespecified Holm family; attrition/complete-triple sensitivity; exact sample membership and thresholds to be frozen only after review.","coverage_candidate_pass":bool(ok),"gates_remaining":["source-defined subject ID, visit and diagnosis mapping","prior exposure and participant overlap with GSE38900; no claim of untouched independent cohort absent evidence","confirm original shared-core RSV directions and source processing","clinical age/time context and paired sample denominators; no claim causal recovery or return to age-matched health","approve final prospective protocol before any numeric expression parsed"]}
            (out/"R1_protocol_candidate_NOT_FROZEN.json").write_text(json.dumps(review,indent=2)+"\n")
            log("G0/G1=REVIEW_REQUIRED; G2=NOT_FROZEN; G3=NOT_RUN")
        except (OSError,ValueError,KeyError,EOFError,subprocess.SubprocessError,csv.Error,pd.errors.ParserError) as exc:
            log("QUALIFICATION=HOLD "+type(exc).__name__+": "+str(exc));rc=2
        log("EXPRESSION_VALUES_INTERPRETED=NO; OUTCOME_TESTS=NO")
        log("REPORT="+str(report))
    shutil.copyfile(Path(__file__).resolve(),out/Path(__file__).name)
    seal(out);return rc
if __name__=="__main__":
    sys.exit(main())
