#!/usr/bin/env python3
"""Verify and release P1-A without refitting selection; preflight P1-B/C metadata in one batch."""
import argparse, collections, csv, datetime as dt, gzip, hashlib, json, os, re, shutil, subprocess, sys
from pathlib import Path, PurePosixPath
import numpy as np
import pandas as pd
from scipy.stats import t as student_t

STRICT=set("EIF2AK2 HERC6 MX1 PARP12 PRIC285 SAMD9L TIMD4 TRIM25 USP18 XAF1".split())
DATASETS=[("P1-B","GSE101702","GPL21185",159,"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE101nnn/GSE101702/matrix/GSE101702_series_matrix.txt.gz"),
          ("P1-C","GSE42026","GPL6947",92,"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE42nnn/GSE42026/matrix/GSE42026_series_matrix.txt.gz")]

def require(v,msg):
    if not v: raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""):h.update(b)
    return h.hexdigest()
def read(p,strings=False):
    return pd.read_csv(p,sep="\t",dtype=str if strings else None,keep_default_na=not strings)
def tsv(d,p):
    d.to_csv(p,sep="\t",index=False,na_rep="NA",float_format="%.12g")
def verify_manifest(directory,name):
    entries={}
    for line in (directory/name).read_text(encoding="utf-8").splitlines():
        match=re.fullmatch(r"([0-9a-f]{64})  (.+)",line)
        require(match is not None,"Malformed manifest")
        digest,rel=match.groups()
        r=PurePosixPath(rel)
        require(not r.is_absolute() and ".." not in r.parts and r.as_posix()==rel and rel not in entries,"Unsafe/duplicate manifest path")
        p=directory/rel
        require(p.is_file() and not p.is_symlink() and sha(p)==digest,"Manifest mismatch: "+rel)
        entries[rel]=digest
    require(len(entries)>0,"Empty manifest")
    return entries
def manifest(d,name):
    files=sorted(p for p in d.rglob("*") if p.is_file() and p.name!=name)
    (d/name).write_text("".join(f"{sha(p)}  {p.relative_to(d)}\n" for p in files),encoding="utf-8")
def standardize(x):
    return (x-x.mean())/x.std(ddof=1)
def close(a,b,label):
    require(np.allclose(a,b,rtol=2e-7,atol=2e-9,equal_nan=False),"Numerical reproduction mismatch: "+label)
def independent_regression(d,outcome,features,term):
    y=d[outcome].to_numpy(float)
    x=np.column_stack([np.ones(len(d)),d[features].to_numpy(float)])
    require(np.linalg.matrix_rank(x)==x.shape[1],"Unexpected rank failure")
    bread=np.linalg.inv(x.T@x)
    b=bread@x.T@y
    h=np.einsum("ij,jk,ik->i",x,bread,x)
    resid=y-x@b
    w=(resid/(1-h))**2
    cov=bread@(x.T@(x*w[:,None]))@bread
    j=features.index(term)+1
    se=np.sqrt(cov[j,j]); df=len(d)-x.shape[1]
    critical=student_t.ppf(.975,df)
    return np.array([b[j],se,b[j]-critical*se,b[j]+critical*se,2*student_t.sf(abs(b[j]/se),df)])
def audit_p1a(src,rel,log):
    allhash=verify_manifest(src,"RUN_SHA256.txt")
    protocol=verify_manifest(src/"protocol_frozen","PROTOCOL_FREEZE_SHA256.txt")
    require({"FROZEN170_severity_models.tsv","Strict10_PRIMARY_BH10.tsv","Strict10_all_models.tsv","IAV97_patient_scores.tsv","technical_gene_QC.tsv"}.issubset(allhash),"Required output evidence absent")
    qc=read(src/"technical_gene_QC.tsv")
    require(len(qc)==329 and qc.status.eq("PASS").all(),"Technical QC did not pass all 329 genes")
    df=read(src/"IAV97_patient_scores.tsv")
    require(len(df)==df.gsm.nunique()==df.char_subject_id.nunique()==97 and df.severity.value_counts().to_dict()=={1:40,2:30,3:27},"Cohort mismatch")
    raw=read(src/"frozen170_collapsed_expression.tsv").set_index("gene_symbol").loc[:,df.gsm]
    ifnraw=read(src/"IFN159_collapsed_expression.tsv",True).set_index("entrez_id").loc[:,df.gsm].astype(float)
    tz=read(src/"frozen170_gene_zscores.tsv").set_index("gene_symbol").loc[:,df.gsm]
    iz=read(src/"IFN159_gene_zscores.tsv",True).set_index("entrez_id").loc[:,df.gsm].astype(float)
    program=read(src/"protocol_frozen"/"frozen170_program.tsv").set_index("gene_symbol")
    require(len(tz)==len(raw)==170 and len(iz)==len(ifnraw)==159,"Wrong score-input cardinality")
    target_reconstructed=raw.sub(raw.mean(axis=1),axis=0).div(raw.std(axis=1,ddof=1),axis=0)
    ifn_reconstructed=ifnraw.sub(ifnraw.mean(axis=1),axis=0).div(ifnraw.std(axis=1,ddof=1),axis=0)
    close(target_reconstructed.loc[tz.index],tz,"target gene standardization")
    close(ifn_reconstructed.loc[iz.index],iz,"IFN gene standardization")
    close(standardize(tz.mul(program.loc[tz.index,"direction"],axis=0).mean(axis=0)).to_numpy(),df.FROZEN170_score,"170 composite")
    close(standardize(iz.mean(axis=0)).to_numpy(),df.IFN_score,"IFN composite")
    for g in sorted(STRICT):close(tz.loc[g].to_numpy(),df["gene_"+g],"Strict10 endpoint "+g)
    log("CHECKSUM_PROTOCOL_MATRIX_DERIVATIVES_AND_SCORES=PASS")
    cc=df[df.bacterial_positive.notna()]; h1=df[df.char_flu_type.eq("H1N1")]
    require(len(cc)==63 and int(cc.severe.sum())==19 and len(h1)==94,"Sensitivity cohort mismatch")
    core=["age_per10","male","log2_day"]; adj=["severe",*core,"IFN_score"]
    opts={
        "unadjusted":(df,["severe"],"severe"),
        "demographic_time_adjusted":(df,["severe",*core],"severe"),
        "PRIMARY_adjusted":(df,adj,"severe"),
        "ordinal_sensitivity":(df,["severity",*core,"IFN_score"],"severity"),
        "bacterial_complete_same_model":(cc,adj,"severe"),
        "bacterial_adjusted":(cc,[*adj,"bacterial_positive"],"severe"),
        "H1N1_only":(h1,adj,"severe")}
    scores=read(src/"FROZEN170_severity_models.tsv")
    strict=read(src/"Strict10_all_models.tsv")
    primary=read(src/"Strict10_PRIMARY_BH10.tsv")
    require(set(scores.model)==set(opts) and len(scores)==7 and scores.status.eq("PASS").all(),"Clinical score model statuses not fully passed")
    require(len(strict)==40 and strict.groupby("gene_symbol").size().eq(4).all() and set(strict.gene_symbol)==STRICT,"Strict10 family/result rows mismatch")
    require(len(primary)==10 and set(primary.gene_symbol)==STRICT and primary.status.eq("PASS").all(),"Primary Strict10 family not fully passed")
    numerics=["estimate","robust_se","ci95_low","ci95_high","p_value"]
    validated=[]
    for r in pd.concat([scores,strict],ignore_index=True).itertuples(index=False):
        sub,features,term=opts[r.model]
        require(r.n==len(sub) and r.n_severe==int(sub.severe.sum()),"Model denominator mismatch")
        if r.status=="PASS":
            got=independent_regression(sub,r.endpoint,features,term)
            close(got,np.array([getattr(r,c) for c in numerics]),r.endpoint+" "+r.model)
            validated.append({"endpoint":r.endpoint,"model":r.model,"verification":"PASS"})
        else:
            validated.append({"endpoint":r.endpoint,"model":r.model,"verification":"LIMITED_AS_REPORTED"})
    p=primary.p_value.to_numpy(float)
    order=np.argsort(p,kind="stable")
    q=np.empty(10); q[order]=np.minimum(1,np.minimum.accumulate((p[order]*10/np.arange(1,11))[::-1])[::-1])
    close(q,primary.BH_q,"BH family ten")
    join=primary.merge(strict[strict.model.eq("PRIMARY_adjusted")],on="gene_symbol",suffixes=("_bh","_all"),validate="one_to_one")
    for k in numerics:close(join[k+"_bh"],join[k+"_all"],"primary strict10 consistency "+k)
    significant=set(primary.loc[primary.BH_q.lt(.05),"gene_symbol"])
    require(significant=={"TRIM25","PRIC285"},"Unexpected strict10 release results")
    main=scores[scores.model.eq("PRIMARY_adjusted")].iloc[0]
    require(main.status=="PASS" and main.p_value<.05 and main.ci95_low>0,"Unexpected primary release result")
    log("INDEPENDENT_MODEL_VERIFICATIONS="+str(sum(x["verification"]=="PASS" for x in validated))+"/47; BH10=PASS")
    log(f"PRIMARY beta={main.estimate:.6g}; CI=[{main.ci95_low:.6g},{main.ci95_high:.6g}]; p={main.p_value:.6g}")
    log("STRICT10_FDR05="+",".join(sorted(significant)))
    for g in sorted(significant):
        sub=strict[strict.gene_symbol.eq(g)]
        log(g+" sensitivity rows:\n"+sub[["model","n","estimate","ci95_low","ci95_high","p_value","status"]].to_string(index=False,float_format=lambda x:f"{x:.6g}"))
    evidence=rel/"evidence"; evidence.mkdir()
    for name,digest in allhash.items():
        p=evidence/name;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(src/name,p)
        require(sha(p)==digest,"Released evidence copy hash mismatch")
    shutil.copyfile(src/"RUN_SHA256.txt",evidence/"RUN_SHA256.txt")
    tsv(pd.DataFrame(validated),rel/"independent_model_verification.tsv")
    verdict={"status":"G4_PASS_P1A","primary":"Positive conditional severity association in GSE111368; no causation or prediction",
             "unadjusted":"Not significant; raw means not monotonic",
             "strict10":"2/10 primary adjusted BH FDR<0.05; report every gene and all sensitivity estimates",
             "limitations":"Single adult cohort, 27 severe cases, observational and conditional association; incomplete bacterial status, subset sensitivity, shared biological IFN regulation despite disjoint gene sets. Bounded prior exposure audit.",
             "source_run":str(src),"source_run_manifest_sha256":sha(src/"RUN_SHA256.txt"),"protocol_manifest_sha256":sha(src/"protocol_frozen"/"PROTOCOL_FREEZE_SHA256.txt"),
             "primary_beta":float(main.estimate),"primary_ci":[float(main.ci95_low),float(main.ci95_high)],"primary_p":float(main.p_value)}
    (rel/"P1A_RELEASE_DECISION.json").write_text(json.dumps(verdict,indent=2)+"\n",encoding="utf-8")
    shutil.copyfile(Path(__file__).resolve(),rel/"Paper1_P1A_Release_P1BC_Preflight_v1_0.py")
    manifest(rel,"RELEASE_SHA256.txt")
    verify_manifest(rel,"RELEASE_SHA256.txt")
    log("P1-A_G4=PASS; FROZEN_RELEASE="+str(rel))

def header_only(path,acc):
    series=[]; sample=[]; end=False; rowcount=0; probes=set()
    with gzip.open(path,"rt",encoding="utf-8-sig",newline="") as f:
        for line in f:
            if line.rstrip("\r\n")=="!series_matrix_table_begin":
                table=next(csv.reader([next(f)],delimiter="\t"))
                break
            if line.startswith(("!Series_","!Sample_")):
                parts=next(csv.reader([line],delimiter="\t"))
                (sample if parts[0].startswith("!Sample_") else series).append((parts[0][8:],parts[1:]))
        else:raise ValueError("Missing series matrix begin")
        for line in f:
            if line.rstrip("\r\n")=="!series_matrix_table_end":end=True;break
            probe=line.partition("\t")[0].strip('"\r\n')
            require(probe and probe not in probes,"Empty or duplicate probe ID")
            probes.add(probe);rowcount+=1
    require(end and rowcount>0,"Empty or incomplete matrix")
    require(any(k=="geo_accession" and acc in v for k,v in series),"Wrong accession")
    matches=[v for k,v in sample if k=="geo_accession"]
    require(len(matches)==1,"Missing or duplicate sample accession row")
    gsm=matches[0]; require(len(set(gsm))==len(gsm) and all(re.fullmatch(r"GSM\d+",x) for x in gsm) and table==["ID_REF",*gsm],"Matrix/metadata join mismatch")
    rec=[{"gsm":g} for g in gsm]; repetitions=collections.Counter()
    for k,vals in sample:
        require(len(vals)==len(gsm),"Sample row width mismatch: "+k)
        repetitions[k]+=1
        key=k if repetitions[k]==1 else f"{k}__{repetitions[k]}"
        for d,v in zip(rec,vals):
            d[key]=v
            if k.startswith("characteristics_ch") and ":" in v:
                label,value=v.split(":",1)
                normalized="char_"+re.sub(r"[^a-z0-9]+","_",label.lower().strip()).strip("_")
                d[normalized]=(d.get(normalized,"")+" || "+value.strip()).lstrip(" |") if normalized in d else value.strip()
    return pd.DataFrame(rec).fillna(""), sorted(probes)

def locate(root,acc,platform):
    matrices=[]; metadata=[]; platform_files=[]
    # Search existing project paths once; avoid expanded Git objects, environment and new result batch.
    for dirname,dirs,names in os.walk(root,followlinks=False):
        d=Path(dirname)
        dirs[:]=[x for x in dirs if x not in {".git",".venv","venv","__pycache__","node_modules","p1_additional_evidence"} and not (d/x).is_symlink()]
        for name in names:
            p=d/name
            if p.is_symlink():continue
            rel=str(p.relative_to(root))
            low=rel.lower()
            if acc.lower() in low:
                if re.search(r"series_matrix.*\.gz$",name,re.I):matrices.append(p)
                if re.search(r"metadata|covariate|phenotype|clinical|sample.*(?:map|group)|design",name,re.I) and p.suffix.lower() in {".tsv",".csv",".txt",".xlsx",".xls",".json",".gz"}:metadata.append(p)
            if platform.lower() in name.lower() and re.search(r"annot|platform|\bGPL\d+\.(txt|soft|annot)",name,re.I):platform_files.append(p)
    return sorted(matrices),sorted(metadata),sorted(platform_files)
def preflight(root,out,spec,log):
    label,acc,plat,expected,url=spec
    sub=out/acc;sub.mkdir()
    log(f"\n=== {label} {acc} FILE / METADATA PREFLIGHT ONLY ===")
    matrices,metadata,platforms=locate(root,acc,plat)
    records=[]
    for typ,paths in [("matrix",matrices),("metadata_candidate",metadata),("platform_annotation_candidate",platforms)]:
        for p in paths:
            records.append({"kind":typ,"relative_path":str(p.relative_to(root)),"bytes":p.stat().st_size})
    tsv(pd.DataFrame(records,columns=["kind","relative_path","bytes"]),sub/"existing_project_candidates.tsv")
    for p in metadata[:30]:log("METADATA_CANDIDATE "+str(p.relative_to(root)))
    for p in platforms[:15]:log("ANNOTATION_CANDIDATE "+str(p.relative_to(root)))
    if matrices:
        digests={sha(p) for p in matrices}
        require(len(digests)==1,"Multiple different existing GEO matrices; resolve provenance without overwriting")
        path=matrices[0];origin="REUSED_EXISTING"
    else:
        path=sub/f"{acc}_series_matrix.txt.gz";partial=path.with_suffix(".gz.part")
        log("DOWNLOAD_URL="+url)
        subprocess.run(["curl","--fail","--location","--retry","2","--connect-timeout","25","--max-time","600","--silent","--show-error","--output",str(partial),url],check=True)
        partial.replace(path);origin="DOWNLOADED"
    digest=sha(path)
    meta,probes=header_only(path,acc)
    actual=set(meta.platform_id)
    require(actual=={plat} and len(meta)==expected,"Platform/sample count differs from GEO record")
    tsv(meta,sub/"sample_metadata_raw.tsv")
    tsv(pd.DataFrame({"probe_id":probes}),sub/"probe_ids_only.tsv")
    tsv(pd.DataFrame([{"accession":acc,"source_url":url,"matrix_path":str(path),"origin":origin,"bytes":path.stat().st_size,"sha256":digest,"platform":plat,"samples":len(meta),"license_status":"Public GEO deposit; reuse terms require review"}]),sub/"file_provenance.tsv")
    stats=[]; counts=[]
    for col in meta.columns:
        vals=meta[col].astype(str).str.strip().value_counts(dropna=False)
        missing=sum(n for v,n in vals.items() if str(v).lower() in {"","na","n/a","unknown","not available","nan"})
        stats.append((col,len(meta),missing,len(vals)))
        if (col.startswith("char_") or col=="source_name_ch1") and len(vals)<=25:
            for v,n in vals.items():counts.append((col,str(v),n))
    tsv(pd.DataFrame(stats,columns=["field","n_samples","missing_like","n_distinct"]),sub/"metadata_field_summary.tsv")
    tsv(pd.DataFrame(counts,columns=["field","value","n_samples"]),sub/"metadata_value_counts.tsv")
    log(f"MATRIX_CHECK=PASS; location={path}; bytes={path.stat().st_size}; SHA256={digest}; samples={len(meta)}; probes={len(probes)}; platform={plat}")
    for c,n,miss,unique in stats:
        if c.startswith("char_") or c in {"title","source_name_ch1","platform_id"}:
            log(f"FIELD {c}: n={n}; missing_like={miss}; unique={unique}")
    for c,v,n in counts:
        if re.search(r"severity|clinical|pathogen|diagnos|disease|infection|coinfect|bacterial|sex|gender|age|timepoint|source_name",c,re.I) and not re.search(r"identifier|patient|subject",c,re.I):
            log(f"COUNT {c} | {v!r} | {n}")
    log(f"{label}=HOLD: authoritative per-sample endpoint, covariate support, and study independence/eligibility review required; no expression values analyzed")
    manifest(sub,"PREFLIGHT_SHA256.txt")
    return True

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",required=True,type=Path)
    ap.add_argument("--p1a-run",required=True,type=Path)
    ap.add_argument("--approve",action="store_true")
    ap.add_argument("--release-only",action="store_true",help="Skip external dataset acquisition")
    args=ap.parse_args()
    if not args.approve:ap.error("--approve required to release P1-A evidence")
    root=args.root.resolve(strict=True); src=(root/args.p1a_run).resolve(strict=True)
    stamp=dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ")
    batch=root/"results/p1_additional_evidence/P1A_release_and_P1BC_preflight"/("BATCH_"+stamp)
    batch.mkdir(parents=True,exist_ok=False)
    report=batch/"batch_report.txt"
    rc=0
    with report.open("w",encoding="utf-8") as f:
        def log(s): print(s,flush=True);print(s,file=f,flush=True)
        log("=== P1-A RELEASE AND P1-B/C PREFLIGHT ===")
        log("OUT="+str(batch))
        try:
            rel=batch/"P1A_frozen_release";rel.mkdir()
            audit_p1a(src,rel,log)
        except (OSError,ValueError,KeyError,np.linalg.LinAlgError,pd.errors.ParserError) as exc:
            log("P1A_G4=HOLD "+type(exc).__name__+": "+str(exc))
            log("P1BC=NOT_STARTED");log("REPORT="+str(report));return 2
        if not args.release_only:
            ext=batch/"P1BC_preflight";ext.mkdir()
            for spec in DATASETS:
                try:preflight(root,ext,spec,log)
                except (OSError,ValueError,KeyError,EOFError,subprocess.SubprocessError,UnicodeError,pd.errors.ParserError) as exc:
                    log(f"{spec[0]}={spec[1]} BLOCKED: {type(exc).__name__}: {exc}");rc=2
        log("P1-A frozen; external dataset qualification remains separate. No new external outcome tests performed.")
        log("REPORT="+str(report))
    manifest(batch,"BATCH_SHA256.txt")
    return rc
if __name__=="__main__":
    sys.exit(main())
