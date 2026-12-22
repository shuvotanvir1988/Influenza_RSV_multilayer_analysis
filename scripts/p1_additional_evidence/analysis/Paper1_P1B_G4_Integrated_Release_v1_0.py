#!/usr/bin/env python3
"""Independent technical verification and release of already-executed P1-B.
No novel hypothesis tests, endpoint changes, reserve activation or manuscript edits.
"""
import argparse, csv, datetime as dt, gzip, hashlib, json, re, shutil, sys
from pathlib import Path, PurePosixPath
import numpy as np
import pandas as pd
from scipy.stats import t as student_t

MATRIX_SHA="7985f32244f6b2b6ddbc63a61fdfbd987a8d182b12978a29c38506badbe561db"
STRICT=set("EIF2AK2 HERC6 MX1 PARP12 PRIC285 SAMD9L TIMD4 TRIM25 USP18 XAF1".split())

def require(x,msg):
    if not x: raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""):h.update(b)
    return h.hexdigest()
def verify(folder,name):
    rows={}
    for line in (folder/name).read_text().splitlines():
        m=re.fullmatch(r"([a-f0-9]{64})  (.+)",line)
        require(m is not None,"Malformed manifest: "+name)
        h,r=m.groups(); pp=PurePosixPath(r)
        require(not pp.is_absolute() and ".." not in pp.parts and r not in rows,"Unsafe manifest entry")
        p=folder/r
        require(p.is_file() and not p.is_symlink() and sha(p)==h,"Checksum failure: "+str(p))
        rows[r]=h
    require(bool(rows),"Empty manifest")
    return rows
def seal(folder,name):
    fs=sorted(p for p in folder.rglob("*") if p.is_file() and p!=folder/name)
    (folder/name).write_text("".join(f"{sha(p)}  {p.relative_to(folder)}\n" for p in fs))
def tab(p,strings=False):
    return pd.read_csv(p,sep="\t",dtype=str if strings else None,keep_default_na=not strings)
def save(df,p):
    df.to_csv(p,sep="\t",index=False,na_rep="NA",float_format="%.12g")
def near(a,b,label):
    np.testing.assert_allclose(np.asarray(a,float),np.asarray(b,float),rtol=2e-8,atol=2e-10,err_msg=label)
def zs(x,axis):
    return (x-np.mean(x,axis=axis,keepdims=True))/np.std(x,axis=axis,ddof=1,keepdims=True)

def matrix_probes(path,meta,all_gsm,probes):
    """Independent streaming read; only frozen mapped probes used for technical verification."""
    seen=set(); values={}; inside=False; ended=False
    with gzip.open(path,"rt",encoding="utf-8",errors="strict",newline="") as f:
        for line in f:
            if not inside:
                if line.strip()=="!series_matrix_table_begin":
                    header=next(csv.reader([next(f)],delimiter="\t"))
                    require(header[0]=="ID_REF" and header[1:]==all_gsm,"Matrix sample headers differ")
                    indices=[header.index(s) for s in meta]; inside=True
                continue
            if line.strip()=="!series_matrix_table_end":
                ended=True; break
            r=next(csv.reader([line],delimiter="\t"))
            require(len(r)==160 and r[0] not in seen,"Matrix duplicate or malformed row")
            seen.add(r[0])
            if r[0] in probes:
                a=[]
                for i in indices:
                    v=r[i].strip()
                    a.append(float(v) if v.lower() not in {"","na","nan","null","n/a","na_real_"} else np.nan)
                values[r[0]]=a
    require(ended and len(seen)==31032 and set(values)==probes,"Matrix/probe coverage discrepancy")
    return pd.DataFrame.from_dict(values,orient="index",columns=meta).replace([np.inf,-np.inf],np.nan)

def reconstruction(b,pf,matrix,raw,log):
    md=tab(pf/"GSE101702_mixed_influenza_metadata.tsv",True)
    prog=tab(pf/"target_measurable_membership.tsv",True); ref=tab(pf/"IFN_measurable_membership.tsv",True)
    tm=tab(pf/"target_probe_map.tsv",True); im=tab(pf/"IFN_probe_map.tsv",True)
    require(len(md)==md.gsm.nunique()==107 and md.char_severity.value_counts().to_dict()=={"flu_mod":63,"flu_svre":44},"Cohort count mismatch")
    original=raw[raw.char_diagnosis.eq("influenza")].reset_index(drop=True)
    require(md.gsm.tolist()==original.gsm.tolist(),"Cohort order/membership differs from GEO")
    for c in ["title","char_severity","char_diagnosis","char_sex","char_age"]:
        require(md[c].tolist()==original[c].tolist(),"Frozen metadata differs: "+c)
    require(len(prog)==prog.entrez_id.nunique()==167 and len(ref)==ref.entrez_id.nunique()==159,"Unexpected membership")
    require(set(prog.entrez_id).isdisjoint(ref.entrez_id) and set(tm.probe).isdisjoint(im.probe),"Target/reference overlap")
    require(tm.probe.is_unique and im.probe.is_unique,"Duplicate mapped probe")
    require(set(tm.gene)==set(prog.gene_symbol) and set(im.entrez_id)==set(ref.entrez_id),"Mapping membership mismatch")
    require(set(STRICT)<=set(prog.gene_symbol),"Strict10 coverage differs")
    require(pd.to_numeric(prog.direction).value_counts().to_dict()=={1:161,-1:6},"Signed membership mismatch")
    v=matrix_probes(matrix,md.gsm.tolist(),raw.gsm.tolist(),set(tm.probe)|set(im.probe))
    def collapse(map_,key,ids):
        return np.vstack([v.loc[map_.loc[map_[key].eq(g),"probe"]].median(axis=0,skipna=True).to_numpy() for g in ids])
    genes=prog.gene_symbol.tolist(); refs=ref.entrez_id.tolist()
    ty=collapse(tm,"gene",genes); iy=collapse(im,"entrez_id",refs)
    require(np.isfinite(ty).all() and np.isfinite(iy).all() and (ty.std(axis=1,ddof=1)>0).all() and (iy.std(axis=1,ddof=1)>0).all(),"Technical expression QC failed")
    tz=zs(ty,1); iz=zs(iy,1)
    for filename,key,ids,expected in [
        ("target_collapsed_expression.tsv","gene_symbol",genes,ty),("IFN_collapsed_expression.tsv","entrez_id",refs,iy),
        ("target_gene_zscores.tsv","gene_symbol",genes,tz),("IFN_gene_zscores.tsv","entrez_id",refs,iz)]:
        x=tab(b/filename)
        require(x[key].astype(str).tolist()==ids and x.columns[1:].tolist()==md.gsm.tolist(),"Table identity mismatch: "+filename)
        near(x.iloc[:,1:],expected,filename)
    score=zs((tz*pd.to_numeric(prog.direction).to_numpy()[:,None]).mean(axis=0),0)
    ifn=zs(iz.mean(axis=0),0)
    scores=tab(b/"mixed_influenza_patient_scores.tsv")
    require(scores.gsm.tolist()==md.gsm.tolist(),"Saved score patient membership differs")
    age=pd.to_numeric(md.char_age,errors="coerce")
    require(age.notna().sum()==106 and age.le(18).sum()==2 and age.min()==17 and age.max()==90,"Age qualification mismatch")
    severe=md.char_severity.eq("flu_svre").astype(int); male=md.char_sex.eq("m").astype(int)
    near(scores.severe,severe,"Severity");near(scores.male,male,"Sex");near(scores.age_per10,age/10,"Age")
    near(scores.FROZEN170_score,score,"Composite");near(scores.IFN_score,ifn,"IFN")
    for gene in STRICT:near(scores["gene_"+gene],tz[genes.index(gene)],gene)
    d=pd.DataFrame({"severe":severe,"age_per10":age/10,"age_years":age,"male":male,"IFN_score":ifn,"FROZEN170_score":score})
    for gene in STRICT:d["gene_"+gene]=tz[genes.index(gene)]
    log("INDEPENDENT_RAW_MATRIX_COLLAPSE_ZSCORES_PATIENT_SCORES=PASS")
    return d,prog,ref

def hc3(d,y,cols):
    X=np.column_stack([np.ones(len(d)),d[cols].to_numpy(float)])
    Y=d[y].to_numpy(float); n,k=X.shape
    require(np.linalg.matrix_rank(X)==k and n-k>=20 and min(d.severe.sum(),n-d.severe.sum())>=10,"Regression eligibility changed")
    pinv=np.linalg.pinv(X); beta=pinv@Y; e=Y-X@beta; h=np.einsum("ij,ji->i",X,pinv)
    require(h.max()<.95,"Leverage gate failed")
    cov=(pinv*(e/(1-h))[None,:]**2)@pinv.T
    j=1; est=float(beta[j]); se=float(np.sqrt(cov[j,j])); df=n-k
    require(se>0 and np.isfinite(se),"HC3 SE invalid")
    critical=float(student_t.ppf(.975,df)); p=float(2*student_t.sf(abs(est/se),df))
    return {"n":n,"n_severe":int(d.severe.sum()),"estimate":est,"robust_se":se,"ci95_low":est-critical*se,"ci95_high":est+critical*se,"p_value":p}

def model_checks(b,d,out,log):
    cc=d[d.age_years.notna()].copy(); adult=cc[cc.age_years.gt(18)].copy()
    core=["severe","age_per10","male"]; adj=core+["IFN_score"]
    designs={"unadjusted":(d,["severe"]),"demographic_adjusted":(cc,core),"PRIMARY_adjusted":(cc,adj),"source_age_gt18_sensitivity":(adult,adj)}
    m=tab(b/"mixed_severity_score_models.tsv"); g=tab(b/"Strict10_all_models.tsv")
    require(len(m)==4 and set(m.model)==set(designs),"Composite model registry differs")
    require(len(g)==20 and set(g.gene_symbol)==STRICT and set(g.model)=={"unadjusted","PRIMARY_adjusted"} and not g.duplicated(["gene_symbol","model"]).any(),"Strict10 model registry differs")
    audited=[]
    for table,gene_level in [(m,False),(g,True)]:
        for row in table.itertuples(index=False):
            ep="gene_"+row.gene_symbol if gene_level else "FROZEN170_score"
            ds,features=designs[row.model]; got=hc3(ds,ep,features)
            require(row.status=="PASS","Unexpected stored model failure")
            for k,val in got.items():near(getattr(row,k),val,ep+"/"+row.model+"/"+k)
            audited.append({"endpoint":ep,"model":row.model,**got,"status":"PASS"})
    save(pd.DataFrame(audited),out/"independent_model_verification.tsv")
    gprim=g[g.model.eq("PRIMARY_adjusted")].set_index("gene_symbol").sort_index()
    p=gprim.p_value; ordered=p.sort_values(); q=np.minimum.accumulate((ordered.to_numpy()*10/np.arange(1,11))[::-1])[::-1].clip(0,1)
    independent=pd.Series(q,index=ordered.index).sort_index()
    s=tab(b/"Strict10_PRIMARY_BH10.tsv").set_index("gene_symbol").sort_index()
    require(set(s.index)==STRICT and s.status.eq("PASS").all() and s.BH_family_n.eq(10).all(),"BH family mismatch")
    near(s.p_value,p,"Strict10 primary p");near(s.BH_q,independent,"BH10")
    for col in ["estimate","ci95_low","ci95_high","robust_se"]:
        near(s[col],gprim[col],"Strict10 primary "+col)
    require(s.FDR05.tolist()==np.where(independent<.05,"YES","NO").tolist(),"FDR flag mismatch")
    log(f"INDEPENDENT_MODEL_VERIFICATIONS={len(audited)}/{len(audited)}; BH10=PASS")
    return m,s.reset_index()

def locate_a_models(source):
    options=[]
    for p in sorted(source.glob("*.tsv")):
        cols=pd.read_csv(p,sep="\t",nrows=0).columns
        if {"endpoint","model","estimate","p_value","n"}.issubset(cols):
            x=tab(p)
            y=x[x.endpoint.eq("FROZEN170_score")].copy()
            if len(y) and y.model.eq("PRIMARY_adjusted").sum()==1:options.append((p,y))
    require(bool(options),"Cannot identify frozen P1-A composite model table")
    p,y=options[0]
    for other,z in options[1:]:
        a=y[y.model.eq("PRIMARY_adjusted")].iloc[0]
        b=z[z.model.eq("PRIMARY_adjusted")].iloc[0]
        for col in ["n","estimate","p_value"]:near(a[col],b[col],"Ambiguous P1-A table")
    return p,y

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,required=True);ap.add_argument("--p1a-batch",type=Path,required=True);ap.add_argument("--p1b-batch",type=Path,required=True)
    ap.add_argument("--approve",action="store_true",help="Freeze the verified complementary result and archive P1-C as metadata HOLD.")
    a=ap.parse_args()
    if not a.approve:ap.error("--approve required")
    root=a.root.resolve(strict=True); ab=(root/a.p1a_batch).resolve(strict=True); bb=(root/a.p1b_batch).resolve(strict=True)
    out=root/"results/p1_additional_evidence/P1_AB_final_QA"/("BATCH_"+dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ"))
    out.mkdir(parents=True,exist_ok=False)
    report=out/"P1_AB_final_QA_report.txt"
    try:
        with report.open("w",encoding="utf-8") as f:
            def log(msg):print(msg,flush=True);print(msg,file=f,flush=True)
            log("=== P1-A/B INTEGRATED RELEASE | G4 v1.0 ===");log("OUT="+str(out))
            verify(ab,"BATCH_SHA256.txt");verify(bb,"BATCH_SHA256.txt")
            ar=ab/"P1A_frozen_release";verify(ar,"RELEASE_SHA256.txt")
            b=bb/"P1B_complementary_validation";pf=b/"protocol_frozen";verify(pf,"PROTOCOL_SHA256.txt")
            pre=ab/"P1BC_preflight/GSE101702";verify(pre,"PREFLIGHT_SHA256.txt")
            provenance=json.loads((pf/"PROVENANCE.json").read_text())
            require(provenance["mixed_scope_approved"] is True and provenance["source_release_sha256"]==sha(ar/"RELEASE_SHA256.txt") and provenance["preflight_sha256"]==sha(pre/"PREFLIGHT_SHA256.txt") and provenance["matrix_sha256"]==MATRIX_SHA and provenance["platform_sha256"]==sha(b/"GPL21185_family.soft.gz"),"Frozen provenance mismatch")
            matrix=Path(tab(pre/"file_provenance.tsv",True).iloc[0].matrix_path)
            require(sha(matrix)==MATRIX_SHA,"Original matrix checksum differs")
            log("PARENT_BATCH_PROTOCOL_MATRIX_PLATFORM_CHECKSUMS=PASS")
            d,prog,ref=reconstruction(b,pf,matrix,tab(pre/"sample_metadata_raw.tsv",True),log)
            models,strict=model_checks(b,d,out,log)
            source=ar/"evidence";a_path,am=locate_a_models(source)
            a_strict=tab(source/"Strict10_PRIMARY_BH10.tsv")
            require(set(a_strict.gene_symbol)==STRICT and a_strict.gene_symbol.is_unique,"Frozen P1-A Strict10 family mismatch")
            aa=am.loc[am.model.eq("PRIMARY_adjusted")].iloc[0]; ba=models.loc[models.model.eq("PRIMARY_adjusted")].iloc[0]
            require(int(aa.n)==97 and int(ba.n)==106 and aa.status=="PASS" and ba.status=="PASS","Unexpected primary model status")
            # Check the frozen program membership/ID/direction against the precise P1-A source.
            original=tab(source/"protocol_frozen/frozen170_program.tsv",True)
            require(len(original)==original.entrez_id.nunique()==170,"Original program mismatch")
            merged=prog.merge(original,on="entrez_id",suffixes=("_B","_A"),validate="one_to_one")
            require(len(merged)==167 and merged.gene_symbol_B.eq(merged.gene_symbol_A).all() and pd.to_numeric(merged.direction_B).eq(pd.to_numeric(merged.direction_A)).all(),"B membership/signs differ from frozen A")
            original_ifn=tab(source/"protocol_frozen/IFN220_nonoverlap_eligibility.tsv",True)
            require(set(ref.entrez_id)==set(original_ifn.loc[original_ifn.status.eq("MEASURABLE"),"entrez_id"]),"IFN159 differs from P1-A")
            combined=[]
            for cohort,model,coverage,scope in [("P1-A GSE111368",aa,"170/170","IAV first visit; age, sex, illness time, nonoverlap IFN"),("P1-B GSE101702",ba,"167/170","Mixed influenza; age, sex, same nonoverlap IFN; time and bacterial status unavailable")]:
                combined.append({"cohort":cohort,"scope":scope,"coverage":coverage,**{c:model[c] for c in ["n","n_severe","estimate","ci95_low","ci95_high","p_value"]}})
            save(pd.DataFrame(combined),out/"P1AB_primary_complementary_associations.tsv")
            cmp=a_strict[["gene_symbol","estimate","ci95_low","ci95_high","p_value","BH_q"]].merge(strict[["gene_symbol","estimate","ci95_low","ci95_high","p_value","BH_q"]],on="gene_symbol",suffixes=("_A","_B"),validate="one_to_one")
            cmp["same_direction"]=np.sign(cmp.estimate_A)==np.sign(cmp.estimate_B)
            cmp["significant_both_BH05_and_concordant"]=(cmp.BH_q_A<.05)&(cmp.BH_q_B<.05)&cmp.same_direction
            save(cmp,out/"P1AB_Strict10_complementary_associations.tsv")
            log(f"P1-A primary (n={aa.n}): beta={aa.estimate:.6g}; p={aa.p_value:.6g}")
            log(f"P1-B primary (n={ba.n}): beta={ba.estimate:.6g}; p={ba.p_value:.6g}")
            log("STRICT10_FDR05_BOTH_CONCORDANT="+",".join(cmp.loc[cmp.significant_both_BH05_and_concordant,"gene_symbol"]))
            log(f"STRICT10_SAME_DIRECTION_DESCRIPTIVE={int(cmp.same_direction.sum())}/10")
            # G4 does not repair unavailable author supplements by inference. Preserve failure as a limitation.
            old=(bb/"P1B_P1C_batch_report.txt").read_text()
            require("AUTHOR_SUPPLEMENT_SHEETS_OR_MEMBERS_INSPECTED=0;" in old,"Supplement review state differs from this release protocol")
            require("P1-C=HOLD" in old,"P1-C hold not documented")
            status={"P1A":"G4 previously frozen; unchanged","P1B":"G4 technical QA PASS; complementary mixed-influenza severity association only","P1C":"HOLD / not included in new adjusted evidence; required age and coinfection covariates not recovered","R1":"Not activated; distinct reserve question","supplement_metadata":"Acquisition attempts failed; zero author supplement members inspected. Exact subtype and respiratory support mapping unresolved. No claim of exact IAV-only or mechanical ventilation replication.","interpretation":"Conditional association, not prognosis, causal dependence, mechanistic proof, or meta-analysis. Different severity endpoints/covariates; do not pool. P1-B score measured 167 of 170 genes."}
            (out/"EVIDENCE_SCOPE_AND_LIMITATIONS.json").write_text(json.dumps(status,indent=2)+"\n")
            log("P1-B_SUPPLEMENT_SCOPE=UNRESOLVED; zero members inspected; explicit mixed validation approval retained")
            log("P1-C=HOLD_NOT_ADDED; R1=NOT_ACTIVATED")
            release=out/"P1AB_frozen_release";release.mkdir()
            shutil.copytree(b,release/"P1B_evidence")
            shutil.copytree(bb/"P1C_metadata_qualification",release/"P1C_metadata_HOLD")
            for p in [out/"independent_model_verification.tsv",out/"P1AB_primary_complementary_associations.tsv",out/"P1AB_Strict10_complementary_associations.tsv",out/"EVIDENCE_SCOPE_AND_LIMITATIONS.json",bb/"P1B_P1C_batch_report.txt",bb/"BATCH_SHA256.txt",Path(__file__).resolve()]:
                shutil.copyfile(p,release/p.name)
            # Reference P1-A immutable release, not duplicate or modify it.
            (release/"P1A_RELEASE_REFERENCE.json").write_text(json.dumps({"path":str(ar.relative_to(root)),"manifest_sha256":sha(ar/"RELEASE_SHA256.txt"),"primary_model_table":str(a_path.relative_to(root)),"primary_model_table_sha256":sha(a_path)},indent=2)+"\n")
            seal(release,"RELEASE_SHA256.txt");verify(release,"RELEASE_SHA256.txt")
            log("P1-B_G4=PASS_QUALIFIED_COMPLEMENTARY; P1-A unchanged")
            log("FROZEN_RELEASE="+str(release));log("REPORT="+str(report))
        seal(out,"BATCH_SHA256.txt")
        return 0
    except (OSError,ValueError,KeyError,AssertionError,EOFError,pd.errors.ParserError) as e:
        msg="G4=HOLD "+type(e).__name__+": "+str(e)
        print(msg,flush=True)
        with report.open("a",encoding="utf-8") as f:f.write(msg+"\n")
        print("REPORT="+str(report));return 2
if __name__=="__main__":
    sys.exit(main())
