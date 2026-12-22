#!/usr/bin/env python3
"""Freeze the approved P1-A protocol and execute the complete, prespecified clinical batch."""
import argparse, csv, datetime as dt, gzip, hashlib, json, platform, re, shutil, sys, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.stats import t as student_t

VERSION="1.0"
MATRIX_SHA="6759320c70efdd0dc03a101e93f6c841ccdc0b661b2877d4e3a747fb58b5f33e"
MATRIX_ROWS=18974
MATRIX_SAMPLES=359
STRICT10=set("EIF2AK2 HERC6 MX1 PARP12 PRIC285 SAMD9L TIMD4 TRIM25 USP18 XAF1".split())
CANDIDATE_PROTOCOL="P1A_statistical_protocol_CANDIDATE_v1.1.md"
REQUIRED_CANDIDATE={"IAV97_metadata.tsv","frozen170_program.tsv","frozen170_probe_map.tsv",
    "IFN220_nonoverlap_eligibility.tsv","IFN_nonoverlap_probe_map.tsv",CANDIDATE_PROTOCOL,
    "CCR2_NCBI_GeneID_history_audit.tsv","P1A_protocol_qualification_report.txt"}
MISSING={"","na","n/a","nan","null","none","--","---"}

def sha(p):
    with p.open("rb") as f:
        h=hashlib.sha256()
        for b in iter(lambda:f.read(1024*1024),b""): h.update(b)
        return h.hexdigest()

def require(ok,msg):
    if not ok: raise ValueError(msg)

def read(p):
    return pd.read_csv(p,sep="\t",dtype=str,keep_default_na=False)

def tsv(df,p):
    df.to_csv(p,sep="\t",index=False,na_rep="NA",float_format="%.12g")

def verify_manifest(directory):
    mf=directory/"CANDIDATE_SHA256.txt"
    entries={}
    for line in mf.read_text(encoding="utf-8").splitlines():
        match=re.fullmatch(r"([0-9a-f]{64})  ([^/\\]+)",line)
        require(match is not None,"Malformed or unsafe candidate manifest line")
        digest,name=match.groups()
        require(name not in entries and name not in {".","..","CANDIDATE_SHA256.txt"},"Duplicate/invalid candidate manifest path")
        p=directory/name
        require(p.is_file() and not p.is_symlink() and sha(p)==digest,"Candidate checksum mismatch: "+name)
        entries[name]=digest
    require(REQUIRED_CANDIDATE.issubset(entries),"Missing required files in verified candidate manifest")
    return entries

def manifest(directory,name):
    files=sorted(p for p in directory.rglob("*") if p.is_file() and p.name!=name)
    (directory/name).write_text("".join(f"{sha(p)}  {p.relative_to(directory)}\n" for p in files),encoding="utf-8")

def read_selected_matrix(path,patient_ids,probe_ids,expected_header):
    data={}
    seen=set()
    in_table=False; finished=False; header=None
    with gzip.open(path,"rt",encoding="utf-8-sig",newline="") as f:
        for line in f:
            if line.rstrip("\r\n")=="!series_matrix_table_begin":
                require(not in_table,"Multiple matrix begin markers")
                in_table=True
                header=next(csv.reader([next(f)],delimiter="\t"))
                require(header==["ID_REF",*expected_header] and len(expected_header)==MATRIX_SAMPLES,"Matrix sample header differs")
                positions=[header.index(p) for p in patient_ids]
                continue
            if not in_table: continue
            if line.rstrip("\r\n")=="!series_matrix_table_end":
                finished=True; break
            probe=line.partition("\t")[0].strip('"\r\n')
            require(probe and probe not in seen,"Duplicate/empty probe identifier")
            seen.add(probe)
            if probe not in probe_ids: continue
            parts=next(csv.reader([line],delimiter="\t"))
            require(len(parts)==len(header) and parts[0]==probe,"Mapped probe row width mismatch: "+probe)
            vals=[]
            for idx in positions:
                v=parts[idx].strip()
                if v.lower() in MISSING:
                    vals.append(np.nan)
                else:
                    try: num=float(v)
                    except ValueError: raise ValueError(f"Non-numeric mapped expression token for {probe}")
                    vals.append(num if np.isfinite(num) else np.nan)
            data[probe]=vals
    require(finished and len(seen)==MATRIX_ROWS and set(data)==probe_ids,"Matrix probe IDs do not match frozen maps")
    return pd.DataFrame.from_dict(data,orient="index",columns=patient_ids).astype(float)

def collapse(values,mapping,key,genes):
    by=mapping.groupby(key)["probe"].apply(list).to_dict()
    require(set(by)==set(genes),"Unexpected map membership")
    collapsed=[]; qc=[]
    for gene in genes:
        arr=values.loc[by[gene]].to_numpy(dtype=float)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore",category=RuntimeWarning)
            y=np.nanmedian(arr,axis=0)
        finite=np.isfinite(y)
        sd=float(np.std(y,ddof=1)) if finite.all() else np.nan
        qc.append({"gene_id":gene,"n_probes":arr.shape[0],"n_patients":arr.shape[1],
                   "nonfinite_probe_values":int((~np.isfinite(arr)).sum()),"finite_patient_values":int(finite.sum()),
                   "min_finite_probes_per_patient":int(np.isfinite(arr).sum(axis=0).min()),
                   "sd_collapsed":sd,"status":"PASS" if finite.all() and np.isfinite(sd) and sd>0 and np.ptp(y)>0 else "HOLD"})
        collapsed.append(y)
    return np.asarray(collapsed),pd.DataFrame(qc)

def z_rows(x):
    sd=np.std(x,axis=1,ddof=1)
    require(np.all(np.isfinite(x)) and np.all(np.isfinite(sd)) and np.all(sd>0),"Nonfinite or zero-variance gene expression")
    return (x-x.mean(axis=1,keepdims=True))/sd[:,None]

def z_vector(x):
    x=np.asarray(x,dtype=float)
    sd=x.std(ddof=1)
    require(np.all(np.isfinite(x)) and np.isfinite(sd) and sd>0,"Nonfinite/zero-variance composite")
    return (x-x.mean())/sd

def vif_for_column(x,j):
    y=x[:,j]
    centered=y-y.mean()
    sst=float(centered@centered)
    if sst<=0: return float("inf")
    other=np.delete(x,j,axis=1)
    coef=np.linalg.lstsq(other,y,rcond=None)[0]
    residual=y-other@coef
    sse=float(residual@residual)
    if sse<=np.finfo(float).eps*sst: return float("inf")
    return max(1.0,sst/sse)

def adjust_bh(p):
    p=np.asarray(p,dtype=float)
    require(p.ndim==1 and len(p)>0 and np.isfinite(p).all() and ((p>=0)&(p<=1)).all(),"Invalid BH p-values")
    order=np.argsort(p,kind="stable")
    ranked=p[order]*len(p)/np.arange(1,len(p)+1)
    q=np.empty_like(p)
    q[order]=np.minimum(1.0,np.minimum.accumulate(ranked[::-1])[::-1])
    return q

def model(endpoint,model_name,df,features,parameter,ordinal=False):
    y=df[endpoint].astype(float).to_numpy()
    x=pd.DataFrame({"const":np.ones(len(df))},index=df.index)
    for feature in features: x[feature]=df[feature].astype(float)
    n=len(y); k=x.shape[1]
    n_severe=int(df.severe.sum())
    row={"endpoint":endpoint,"model":model_name,"n":n,"n_severe":n_severe,"n_nonsevere":n-n_severe,
         "term":parameter,"estimate":np.nan,"robust_se":np.nan,"ci95_low":np.nan,"ci95_high":np.nan,"p_value":np.nan,
         "rank":np.nan,"residual_df":n-k,"max_leverage":np.nan,"max_nonintercept_vif":np.nan,"status":"NOT_ESTIMABLE","reason":""}
    design=x.to_numpy()
    if not np.isfinite(design).all() or not np.isfinite(y).all() or np.ptp(y)==0:
        row["reason"]="Non-finite input or invariant outcome"; return row
    row["rank"]=int(np.linalg.matrix_rank(design))
    eligible_groups=(df.severity.value_counts().reindex([1,2,3],fill_value=0).min()>=10) if ordinal else (min(n_severe,n-n_severe)>=10)
    if not eligible_groups or n-k<20 or row["rank"]!=k:
        row["reason"]="Minimum group/residual df/full-rank gate failed"; return row
    try:
        q,r=np.linalg.qr(design,mode="reduced")
        h=np.square(q).sum(axis=1)
        leverage=float(h.max())
        vif=max(vif_for_column(design,j) for j in range(1,k))
        row.update(max_leverage=leverage,max_nonintercept_vif=vif)
        if np.any(1-h<=np.finfo(float).eps):
            row["reason"]="Perfect leverage; HC3 undefined"; return row
        # A is the least-squares pseudoinverse (X'X)^-1 X'. HC3 is
        # A diag[(residual/(1-h))^2] A'. Use QR rather than inverse X'X.
        A=np.linalg.solve(r,q.T)
        beta=A@y
        residual=y-design@beta
        weighted=A*(residual/(1-h))[None,:]
        covariance=weighted@weighted.T
        j=x.columns.get_loc(parameter)
        est=float(beta[j]); se=float(np.sqrt(covariance[j,j]))
        if not np.isfinite(se) or se<=0:
            row["reason"]="Nonfinite or zero HC3 SE"; return row
        critical=float(student_t.ppf(.975,n-k))
        ci=[est-critical*se,est+critical*se]
        p=float(2*student_t.sf(abs(est/se),n-k))
    except (ValueError,np.linalg.LinAlgError,ZeroDivisionError,FloatingPointError) as exc:
        row["reason"]="Model computation failed: "+str(exc); return row
    if not np.isfinite([est,se,*ci,p]).all() or se<=0:
        row["reason"]="Nonfinite coefficient/uncertainty or zero SE"; return row
    row.update(estimate=est,robust_se=se,ci95_low=ci[0],ci95_high=ci[1],p_value=p,
               status="PASS",reason="HC3 robust, t-based 95% CI")
    if leverage>=.95 or not np.isfinite(vif) or vif>10:
        row.update(status="LIMITED",reason="Leverage or VIF gate failed; estimates descriptive only")
    return row

def validate_frozen(frozen,pf):
    patients=read(frozen/"IAV97_metadata.tsv")
    raw=read(pf/"sample_metadata_raw.tsv")
    actual=raw[raw.char_timepoint.eq("T1")&raw.char_flu_type.isin(["A","H1N1","H3N2"])]
    require(list(patients.columns)==["gsm","char_subject_id","char_flu_type","char_t1severity","char_age","char_sex","char_day_of_illness","char_bacterial_status"],"Unexpected cohort columns")
    require(patients.equals(actual[patients.columns].reset_index(drop=True)),"Frozen patient metadata differs from raw verified metadata")
    require(len(patients)==97 and patients.gsm.nunique()==97 and patients.char_subject_id.nunique()==97 and patients.char_t1severity.value_counts().to_dict()=={"1":40,"2":30,"3":27},"Unexpected cohort")
    known=patients.char_bacterial_status.isin(["Yes","No"])
    require(int(known.sum())==63 and int((known&patients.char_t1severity.eq("3")).sum())==19,"Unexpected confirmed coinfection subgroup")
    require(set(patients.char_sex)=={"Female","Male"} and pd.to_numeric(patients.char_age,errors="coerce").notna().all() and pd.to_numeric(patients.char_day_of_illness,errors="coerce").gt(0).all(),"Invalid core covariates")
    program=read(frozen/"frozen170_program.tsv")
    target_map=read(frozen/"frozen170_probe_map.tsv")
    eligibility=read(frozen/"IFN220_nonoverlap_eligibility.tsv")
    ifn_map=read(frozen/"IFN_nonoverlap_probe_map.tsv")
    require(len(program)==program.gene_symbol.nunique()==program.entrez_id.nunique()==170,"Frozen170 dimensions")
    direction=pd.to_numeric(program.direction,errors="raise").astype(int)
    require(direction.value_counts().to_dict()=={1:163,-1:7},"Frozen170 signs")
    require(set(program.loc[program.strict10.str.lower().eq("true"),"gene_symbol"])==STRICT10,"Strict10 differs")
    require(set(target_map.gene)==set(program.gene_symbol) and target_map.probe.is_unique,"Target coverage")
    require(target_map.entrez_id.eq(target_map.gene.map(program.set_index("gene_symbol").entrez_id)).all(),"Target stable IDs differ")
    require(len(eligibility)==eligibility.entrez_id.nunique()==220 and eligibility.status.value_counts().to_dict()=={"MEASURABLE":159,"EXCLUDED_TARGET_OVERLAP":47,"NOT_MEASURABLE":14},"IFN qualification differs")
    ifn_ids=set(eligibility.loc[eligibility.status.eq("MEASURABLE"),"entrez_id"])
    require(set(ifn_map.entrez_id)==ifn_ids and ifn_map.probe.is_unique,"IFN mapping differs")
    require(not (set(target_map.probe)&set(ifn_map.probe)) and not (set(program.entrez_id)&ifn_ids),"IFN map overlaps with target")
    return patients,raw,program,target_map,eligibility,ifn_map

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",required=True,type=Path)
    ap.add_argument("--preflight",required=True,type=Path)
    ap.add_argument("--protocol-qualification",required=True,type=Path)
    ap.add_argument("--approve",action="store_true",help="Explicitly freeze candidate protocol and start G3")
    args=ap.parse_args()
    if not args.approve: ap.error("Review P1A_statistical_protocol_CANDIDATE_v1.1.md and pass --approve to freeze and execute.")
    root=args.root.resolve(strict=True)
    pf=(root/args.preflight).resolve(strict=True)
    candidate=(root/args.protocol_qualification).resolve(strict=True)
    entries=verify_manifest(candidate)
    matrix=pf/"GSE111368_series_matrix.txt.gz"
    require(sha(matrix)==MATRIX_SHA,"Matrix checksum differs")
    stamp=dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ")
    out=root/"results/p1_additional_evidence/P1A_clinical_analysis"/("P1A_"+stamp)
    out.mkdir(parents=True,exist_ok=False)
    frozen=out/"protocol_frozen"; frozen.mkdir()
    report=out/"P1A_clinical_analysis_report.txt"
    status=0
    with report.open("w",encoding="utf-8") as fp:
        def log(s):
            print(s,flush=True); print(s,file=fp,flush=True)
        try:
            log(f"=== P1-A CLINICAL ANALYSIS v{VERSION} ===")
            log("OUT="+str(out))
            log("CANDIDATE_INPUT_CHECKSUMS=PASS; MATRIX_SHA256_CHECK=PASS")
            for name,expected in entries.items():
                shutil.copyfile(candidate/name,frozen/name)
                require(sha(frozen/name)==expected,"Frozen copy mismatch: "+name)
            shutil.copyfile(candidate/"CANDIDATE_SHA256.txt",frozen/"CANDIDATE_SHA256.txt")
            shutil.copyfile(Path(__file__).resolve(),frozen/"Paper1_P1A_Clinical_Analysis_v1_0.py")
            patients,raw,program,tmap,eligibility,rmap=validate_frozen(frozen,pf)
            approval={"approval_argument":"--approve","utc":stamp,"protocol_sha256":sha(frozen/CANDIDATE_PROTOCOL),
                "matrix_sha256":MATRIX_SHA,"source":str(candidate),"preflight":str(pf),
                "G0_provenance":"Independent adult MOSAIC vs pediatric GSE38900; published benchmark registry marks cohort not our project dataset. Bounded audit, no proof of absence of all prior exposure.",
                "G1":"Metadata, 170/170, Strict10 10/10, IFN159/173 qualified; technical numeric QC follows without severity modeling.",
                "G2":"FROZEN before interpretation of expression values",
                "software":{"python":sys.version,"numpy":np.__version__,"pandas":pd.__version__,"scipy":scipy.__version__,"HC3_implementation":"NumPy QR sandwich, scipy.stats t distribution","platform":platform.platform()}}
            (frozen/"APPROVAL_AND_PROVENANCE.json").write_text(json.dumps(approval,indent=2)+"\n",encoding="utf-8")
            manifest(frozen,"PROTOCOL_FREEZE_SHA256.txt")
            log("G0/G1=QUALIFIED; G2=FROZEN")
            log("PROTOCOL_SHA256="+approval["protocol_sha256"])
            genes=program.gene_symbol.tolist()
            rgenes=eligibility.loc[eligibility.status.eq("MEASURABLE"),"entrez_id"].tolist()
            probe_ids=set(tmap.probe)|set(rmap.probe)
            log("BEGIN_TECHNICAL_QC_NO_SEVERITY_CONTRASTS")
            values=read_selected_matrix(matrix,patients.gsm.tolist(),probe_ids,raw.gsm.tolist())
            target,tqc=collapse(values,tmap,"gene",genes)
            ifn,iqc=collapse(values,rmap,"entrez_id",rgenes)
            tqc["program"]="FROZEN170"; iqc["program"]="NONOVERLAP_IFN"
            qc=pd.concat([tqc,iqc],ignore_index=True)
            tsv(qc,out/"technical_gene_QC.tsv")
            log("MAPPED_PROBES="+str(len(probe_ids)))
            log(f"TECHNICAL_TARGET_PASS={(tqc.status=='PASS').sum()}/170; TECHNICAL_IFN_PASS={(iqc.status=='PASS').sum()}/159")
            require(qc.status.eq("PASS").all(),"Outcome-blind technical gene QC failed; no severity models performed")
            tz=z_rows(target); iz=z_rows(ifn)
            signs=pd.to_numeric(program.direction).to_numpy(dtype=float)
            signed=z_vector((tz*signs[:,None]).mean(axis=0))
            iscore=z_vector(iz.mean(axis=0))
            def matrix_table(arr,ids,key):
                q=pd.DataFrame(arr,columns=patients.gsm.tolist());q.insert(0,key,ids);return q
            tsv(matrix_table(target,genes,"gene_symbol"),out/"frozen170_collapsed_expression.tsv")
            tsv(matrix_table(ifn,rgenes,"entrez_id"),out/"IFN159_collapsed_expression.tsv")
            tsv(matrix_table(tz,genes,"gene_symbol"),out/"frozen170_gene_zscores.tsv")
            tsv(matrix_table(iz,rgenes,"entrez_id"),out/"IFN159_gene_zscores.tsv")
            log("TECHNICAL_QC=PASS; FIXED_SCORES_CALCULATED")
            log(f"COMPOSITE_CORRELATION_TARGET_IFN={np.corrcoef(signed,iscore)[0,1]:.6g} (diagnostic only)")
            df=patients.copy()
            df["severity"]=pd.to_numeric(df.char_t1severity).astype(int)
            df["severe"]=(df.severity==3).astype(int)
            df["age_per10"]=pd.to_numeric(df.char_age)/10
            df["male"]=(df.char_sex=="Male").astype(int)
            df["log2_day"]=np.log2(pd.to_numeric(df.char_day_of_illness))
            df["IFN_score"]=iscore
            df["FROZEN170_score"]=signed
            df["bacterial_positive"]=df.char_bacterial_status.map({"Yes":1.0,"No":0.0})
            for gene in sorted(STRICT10):
                df["gene_"+gene]=tz[genes.index(gene)]
            tsv(df,out/"IAV97_patient_scores.tsv")
            # All pre-analysis processing above is outcome-blind. No adaptive changes below.
            cc=df[df.bacterial_positive.notna()].copy()
            h1=df[df.char_flu_type.eq("H1N1")].copy()
            core=["age_per10","male","log2_day"]
            adj=["severe",*core,"IFN_score"]
            opts=[
                ("unadjusted",df,["severe"],"severe",False),
                ("demographic_time_adjusted",df,["severe",*core],"severe",False),
                ("PRIMARY_adjusted",df,adj,"severe",False),
                ("ordinal_sensitivity",df,["severity",*core,"IFN_score"],"severity",True),
                ("bacterial_complete_same_model",cc,adj,"severe",False),
                ("bacterial_adjusted",cc,[*adj,"bacterial_positive"],"severe",False),
                ("H1N1_only",h1,adj,"severe",False)]
            scores=pd.DataFrame([model("FROZEN170_score",name,d,feats,param,ordflag) for name,d,feats,param,ordflag in opts])
            tsv(scores,out/"FROZEN170_severity_models.tsv")
            strict_models=[]
            for gene in sorted(STRICT10):
                for name,d,feats in [("unadjusted",df,["severe"]),("PRIMARY_adjusted",df,adj),
                    ("bacterial_complete_same_model",cc,adj),("bacterial_adjusted",cc,[*adj,"bacterial_positive"])]:
                    m=model("gene_"+gene,name,d,feats,"severe");m["gene_symbol"]=gene;strict_models.append(m)
            all_strict=pd.DataFrame(strict_models)
            primary=all_strict[all_strict.model.eq("PRIMARY_adjusted")].copy().reset_index(drop=True)
            require(len(primary)==10 and primary.gene_symbol.is_unique,"Strict10 multiplicity denominator mismatch")
            ok=primary.status.eq("PASS")&np.isfinite(primary.p_value)
            p_for_adjustment=primary.p_value.where(ok,1.0).to_numpy(dtype=float)
            qvals=adjust_bh(p_for_adjustment)
            primary["BH_q"]=np.where(ok,qvals,np.nan)
            primary["BH_family_n"]=10
            primary["BH_status"]=np.where(ok,"EVALUABLE","NOT_RELIABLY_ESTIMABLE")
            primary["FDR05"]=np.where(ok,np.where(qvals<.05,"YES","NO"),"NOT_EVALUABLE")
            tsv(all_strict,out/"Strict10_all_models.tsv")
            tsv(primary,out/"Strict10_PRIMARY_BH10.tsv")
            stats=df.groupby("severity")["FROZEN170_score"].agg(["count","mean","std","median","min","max"]).reset_index()
            tsv(stats,out/"FROZEN170_group_descriptives.tsv")
            log("\n=== FROZEN170 SEVERITY ASSOCIATIONS ===")
            cols=["model","n","n_severe","estimate","ci95_low","ci95_high","p_value","max_nonintercept_vif","status"]
            log(scores[cols].to_string(index=False,float_format=lambda a:f"{a:.5g}"))
            log("\n=== STRICT10 ADJUSTED (BH FAMILY OF TEN) ===")
            log(primary[["gene_symbol","n","estimate","ci95_low","ci95_high","p_value","BH_q","FDR05","status"]].to_string(index=False,float_format=lambda a:f"{a:.5g}"))
            log(f"STRICT10_EVALUABLE={int(ok.sum())}/10; BH_FDR05={int((primary.FDR05=='YES').sum())}/10")
            if not ok.all(): log("BH uses 1 solely as a conservative denominator placeholder for non-evaluable tests; their reported p/q are not inferred.")
            log("\n=== SCORE DESCRIPTIVES BY SEVERITY ===")
            log(stats.to_string(index=False,float_format=lambda a:f"{a:.5g}"))
            mainrow=scores[scores.model.eq("PRIMARY_adjusted")].iloc[0]
            if mainrow.status=="PASS":
                log(f"PRIMARY_MODEL=PASS; severe_vs_1_2_beta={mainrow.estimate:.6g}; 95%CI=[{mainrow.ci95_low:.6g},{mainrow.ci95_high:.6g}]; p={mainrow.p_value:.6g}")
                log("PRIMARY_INFERENCE="+("ASSOCIATION_AT_ALPHA_0.05" if mainrow.p_value<.05 else "NOT_SIGNIFICANT_AT_ALPHA_0.05"))
            else:
                log("PRIMARY_INFERENCE=LIMITED_OR_NOT_EVALUABLE; do not promote sensitivity to primary")
            log("G3=COMPLETE_REVIEW_REQUIRED; G4=NOT_RUN")
            log("No prognosis, causal claim, prognostic model or figure selection performed.")
        except (ValueError,KeyError,OSError,pd.errors.ParserError,np.linalg.LinAlgError) as e:
            log("BATCH_HOLD="+type(e).__name__+": "+str(e))
            log("G3=NOT_ACCEPTED; G4=NOT_RUN")
            status=2
        finally:
            log("REPORT="+str(report))
    manifest(out,"RUN_SHA256.txt")
    return status
if __name__=="__main__":
    sys.exit(main())
