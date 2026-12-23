#!/usr/bin/env python3
"""R1 independent reconstruction, QA and immutable limited-scope evidence release.
Verification of already performed tests only. No new biological hypothesis tests.
"""
import argparse, datetime as dt, gzip, hashlib, json, re, shutil, sys
from pathlib import Path, PurePosixPath
import numpy as np
import pandas as pd
from scipy import stats

MATRIX_SHA="dae485b3bcbd80fab7a8f590e905115105235b7b8b9b87c01d39894a6d0c8ac8"
PROTOCOL_SHA="ab4794b8fbfbe2fd7d7766b78dcc1fd32ccc6a208cb5760b4ac2f94e901df3c4"
ARCH_PATH="results/figure2_influenza_centered/frozen_submission_v5/tables/Figure2C_v8_replicated_170_gene_architecture.tsv"
S11_PATH="results/session39_additional_supplementary_tables/frozen/S11/workbook/Supplementary_Table_S11_Evidence_Weighted_Gene_Prioritization_v1.0.xlsx"
DAYS=["Day 1","Day 30","Day 180"]
ORPHANS={"GSM5682342":("IN-08","Day 30","A3733_066"),"GSM5682463":("OUT-306","Day 180","A3733_323")}
PAIRS=[("Day 1","Day 30","PRIMARY_D30_minus_D1",85),("Day 1","Day 180","SECONDARY_D180_minus_D1",68),("Day 30","Day 180","SECONDARY_D180_minus_D30",63)]

def req(ok,msg):
    if not ok: raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""):h.update(b)
    return h.hexdigest()
def verify(folder,name):
    seen=set()
    for line in (folder/name).read_text().splitlines():
        m=re.fullmatch(r"([a-f0-9]{64})  (.+)",line);req(m is not None,"Malformed manifest")
        h,r=m.groups(); p=PurePosixPath(r);req(not p.is_absolute() and ".." not in p.parts and r not in seen,"Unsafe manifest")
        seen.add(r);v=folder/r;req(v.is_file() and not v.is_symlink() and sha(v)==h,"Checksum mismatch "+str(v))
    req(bool(seen),"Empty manifest")
def seal(folder,name):
    files=sorted(p for p in folder.rglob("*") if p.is_file() and p!=folder/name)
    (folder/name).write_text("".join(f"{sha(p)}  {p.relative_to(folder)}\n" for p in files))
def tab(p,strings=False):
    return pd.read_csv(p,sep="\t",dtype=str if strings else None,keep_default_na=not strings)
def save(d,p):d.to_csv(p,sep="\t",index=False,na_rep="NA",float_format="%.12g")
def near(a,b,label,prob=False):
    np.testing.assert_allclose(np.asarray(a,float),np.asarray(b,float),rtol=5e-8,atol=1e-29 if prob else 2e-10,err_msg=label)

def membership(md,pf,out,log):
    req(len(md)==md.gsm.nunique()==353,"Metadata sample count")
    rv=md.loc[md.char_disease.eq("RSV")].copy()
    hc=md.loc[md.char_disease.eq("Healthy person")].copy()
    parts=rv.title.str.extract(r"^(IN|OUT)[ -]([0-9]+)(?:-D(1|30|180))?_RSV_Day (1|30|180)_(IN|OUT)$")
    req(parts[[0,1,3,4]].notna().all().all() and (parts[2].isna()|parts[2].eq(parts[3])).all(),"Title parse or suffix mismatch")
    req(rv.char_day.eq("Day "+parts[3]).all() and rv.char_arm.eq(parts[4]).all(),"Trailing title visit/arm disagreement")
    rv["subject_code"]=parts[0]+"-"+parts[1]
    rv["title_prefix"]=parts[0]
    base=rv.loc[rv.char_day.eq("Day 1")]
    req(len(base)==base.subject_code.nunique()==147 and not rv.duplicated(["subject_code","char_day"]).any(),"Patient/visit uniqueness failure")
    excl=rv.loc[~rv.subject_code.isin(base.subject_code)]
    req(len(excl)==2 and {x.gsm:(x.subject_code,x.char_day,x.description) for x in excl.itertuples()}==ORPHANS,"Exclusion changed")
    excl_f=tab(pf/"excluded_unmatched_followups.tsv",True)
    cols=["gsm","title","subject_code","char_day","char_arm","description"]
    pd.testing.assert_frame_equal(excl_f[cols].sort_values("gsm").reset_index(drop=True),excl[cols].sort_values("gsm").reset_index(drop=True))
    req(excl_f.exclusion_reason.str.len().gt(0).all(),"Missing exclusion reason")
    r=rv.loc[~rv.gsm.isin(excl.gsm)]
    cols=["gsm","title","subject_code","char_day","char_arm"]
    p=tab(pf/"RSV_sample_membership.tsv",True)
    pd.testing.assert_frame_equal(r[cols].reset_index(drop=True),p[cols].reset_index(drop=True))
    cols=["gsm","title","char_day","char_arm"]
    pd.testing.assert_frame_equal(hc[cols].reset_index(drop=True),tab(pf/"healthy_descriptive_membership.tsv",True)[cols].reset_index(drop=True))
    w=r.pivot(index="subject_code",columns="char_day",values="gsm").reindex(columns=DAYS)
    expected=tab(pf/"patient_visit_pairing.tsv",True).set_index("subject_code").replace({"NA":"","nan":""})
    pd.testing.assert_frame_equal(w.fillna("").sort_index(),expected[DAYS].sort_index(),check_names=False)
    req(len(r)==300 and len(hc)==51 and len(w.dropna())==63,"Frozen membership counts differ")
    req([int(w[[a,b]].notna().all(axis=1).sum()) for a,b,_,_ in PAIRS]==[85,68,63],"Pair counts changed")
    # Correct a text-only discrepancy without rewriting the original run/report.
    fields=[]
    for field in ["title_prefix","char_arm","source_name_ch1"]:
        if field in base:
            for val,count in base[field].value_counts().items():fields.append({"metadata_field":field,"value":val,"count":count})
    req(base.char_arm.value_counts().to_dict()=={"IN":110,"OUT":37},"Unexpected characteristic-arm counts")
    req(base.title_prefix.value_counts().to_dict()=={"IN":113,"OUT":34},"Unexpected subject-prefix counts")
    save(pd.DataFrame(fields),out/"baseline_arm_field_reconciliation.tsv")
    (out/"PROVENANCE_CLARIFICATION.txt").write_text(
        "The original v1.3 run's BASELINE_ARM_DISCREPANCY sentence conflated deposited fields. "
        "The subject-code prefix counts are IN=113, OUT=34; the actual deposited char_arm "
        "and trailing title arm counts are IN=110, OUT=37. The source_name_ch1 field, when present, "
        "is separately tabulated. No arm-specific contrasts were performed. Full prefixed patient "
        "codes and verified visit pairing remain unchanged. No data, estimates, or original frozen "
        "files were edited.\n")
    log("INDEPENDENT_PATIENT_MEMBERSHIP_AND_EXCLUSIONS=PASS; 85/68/63 pairs")
    log("PROVENANCE_CLARIFICATION=PASS; title-prefix 113/34; char_arm 110/37; no arm inference")
    return r,hc,w

def reconstruct(root,run,q,ar,pf,md,r,hc,matrix,log):
    allprog=tab(pf/"frozen_shared130_all_coverage_and_signs.tsv",True)
    target=tab(pf/"measured_shared124_membership.tsv",True)
    original=tab(ar/"evidence/protocol_frozen/frozen170_program.tsv",True)
    original=original.loc[original.architecture_class.eq("Shared core")].set_index("gene_symbol")
    req(len(original)==len(allprog)==130 and set(allprog.gene_symbol)==set(original.index),"Shared core mismatch")
    req(len(target)==target.gene_symbol.nunique()==target.feature_ids.nunique()==124,"Target uniqueness mismatch")
    req(set(target.gene_symbol)==set(allprog.loc[allprog.coverage_status.eq("MEASURABLE"),"gene_symbol"]),"Measured subset differs")
    req(pd.to_numeric(target.direction).value_counts().to_dict()=={1:118,-1:6},"Signed coverage mismatch")
    req(allprog.set_index("gene_symbol").direction.sort_index().equals(original.direction.sort_index()),"Frozen signs changed")
    qcov=tab(q/"frozen_shared130_entrez_coverage.tsv",True)
    for c in ["stable_entrez","feature_ids","coverage_status"]:
        req(allprog.set_index("gene_symbol")[c].sort_index().equals(qcov.set_index("gene_symbol")[c].sort_index()),"Qualification mapping differs "+c)
    for c in ["flu_logFC_frozen","flu_logFC_arch","rsv6884_logFC","discovery_rsv6884_logFC","discovery_rsv10558_logFC"]:
        req(np.array_equal(np.sign(pd.to_numeric(allprog[c])),pd.to_numeric(allprog.direction)),"Cross-platform discovery sign mismatch "+c)
    # Independent pandas matrix read, not reuse of the trajectory script's parsing/scoring.
    with gzip.open(matrix,"rt",encoding="utf-8") as f:
        for line in f:
            if line.strip()=="!series_matrix_table_begin":break
        else:raise ValueError("Matrix begin marker absent")
        full=pd.read_csv(f,sep="\t",nrows=18604,dtype={"ID_REF":str},index_col="ID_REF")
    req(full.shape==(18604,353) and full.index.is_unique and full.columns.tolist()==md.gsm.tolist(),"Matrix row/header mismatch")
    req(set(target.feature_ids)<=set(full.index),"Feature coverage mismatch")
    vals=full.loc[target.feature_ids].astype(float);del full
    req(np.isfinite(vals.to_numpy()).all(),"Expression QC differs")
    baseline=r.loc[r.char_day.eq("Day 1"),"gsm"].tolist()
    mu=vals[baseline].mean(axis=1); sd=vals[baseline].std(axis=1,ddof=1)
    req((sd>0).all(),"Invariant target gene")
    z=vals.sub(mu,axis=0).div(sd,axis=0)
    directions=pd.Series(pd.to_numeric(target.direction).to_numpy(),index=vals.index)
    raw=z.mul(directions,axis=0).mean(axis=0)
    cm=raw[baseline].mean();cs=raw[baseline].std(ddof=1);req(cs>0,"Invariant score")
    scores=(raw-cm)/cs
    saved=tab(run/"R1_patient_visit_scores.tsv")
    retained=set(r.gsm)|set(hc.gsm)
    req(len(saved)==saved.gsm.nunique()==351 and set(saved.gsm)==retained,"Score sample membership changed")
    for c in ["title","char_disease","char_day","char_arm"]:
        req(saved[c].tolist()==md.set_index("gsm").loc[saved.gsm,c].tolist(),"Saved score metadata differs "+c)
    subjects=r.set_index("gsm").subject_code
    req(saved.loc[saved.char_disease.eq("RSV"),"subject_code"].tolist()==subjects.loc[saved.loc[saved.char_disease.eq("RSV"),"gsm"]].tolist(),"Score subject-code linkage mismatch")
    near(saved.shared124_score,scores.loc[saved.gsm],"All retained specimen scores")
    gene=tab(run/"gene_baseline_standardization_audit.tsv").set_index("feature_ids").loc[target.feature_ids]
    near(gene.baseline_mean,mu,"Gene means");near(gene.baseline_sd,sd,"Gene SD")
    cal=tab(run/"composite_reference_parameters.tsv").iloc[0]
    req(cal.baseline_n==147,"Baseline calibration count")
    near([cal.composite_baseline_mean,cal.composite_baseline_sd],[cm,cs],"Composite calibration")
    s=md.loc[md.gsm.isin(retained),["gsm","title","char_disease","char_day","char_arm"]].copy()
    s["shared124_score"]=s.gsm.map(scores);s["subject_code"]=s.gsm.map(subjects)
    log("INDEPENDENT_RAW_MATRIX_BASELINE_SCALING_AND_351_SCORES=PASS")
    return s

def calc(w,a,b,name):
    x=w[[a,b]].dropna();d=x[b]-x[a]
    test=stats.ttest_1samp(d,0);ci=test.confidence_interval(.95);nz=d[d!=0]
    return dict(contrast=name,n_pairs=len(d),mean_first=x[a].mean(),mean_second=x[b].mean(),estimate=d.mean(),ci95_low=ci.low,ci95_high=ci.high,p_value=test.pvalue,negative_pairs=int((d<0).sum()),median_change=d.median(),wilcoxon_sensitivity_p=stats.wilcoxon(nz,alternative="two-sided",method="auto").pvalue if len(nz) else 1.,status="PASS")
def model_verification(run,s,out,log):
    w=s.loc[s.char_disease.eq("RSV")].pivot(index="subject_code",columns="char_day",values="shared124_score").reindex(columns=DAYS)
    saved_w=tab(run/"R1_patient_wide_scores.tsv").set_index("subject_code")
    req(w.index.tolist()==saved_w.index.tolist(),"Wide score membership")
    near(w,saved_w[DAYS],"Paired score matrix")
    rows=[]
    for data,filename,prefix in [(w,"R1_primary_secondary_paired_models.tsv",""),(w.dropna(),"R1_complete_triple_sensitivity.tsv","COMPLETE_TRIPLE_")]:
        stored=tab(run/filename)
        req(stored.contrast.tolist()==[prefix+p[2] for p in PAIRS] and stored.status.eq("PASS").all(),"Model registry mismatch")
        got=[]
        for a,b,name,n in PAIRS:
            v=calc(data,a,b,prefix+name)
            req(v["n_pairs"]==(63 if prefix else n),"Model denominator")
            row=stored.loc[stored.contrast.eq(v["contrast"])].iloc[0]
            for k in v:
                if k not in {"contrast","status"}:near(row[k],v[k],name+"/"+k,k.endswith("_p") or k=="p_value")
            got.append(v)
        if not prefix:
            p=[got[1]["p_value"],got[2]["p_value"]]
            idx=np.argsort(p);adj=np.empty(2);adj[idx]=np.minimum(1,np.maximum.accumulate(np.array(p)[idx]*np.array([2,1])))
            near(stored.secondary_Holm_q.iloc[1:],adj,"Holm family of two",True)
            req(pd.isna(stored.secondary_Holm_q.iloc[0]),"Primary was unexpectedly adjusted")
            got[0]["secondary_Holm_q"]=np.nan
            for i,qr in enumerate(adj):got[i+1]["secondary_Holm_q"]=qr
        rows+=got
    save(pd.DataFrame(rows),out/"independent_paired_model_verification.tsv")
    desc=s.groupby(["char_disease","char_day"]).shared124_score.agg(["count","mean","std","median","min","max"])
    orig=tab(run/"R1_visit_descriptives.tsv").set_index(["char_disease","char_day"])
    req(desc.index.equals(orig.index),"Visit descriptive group mismatch");near(desc,orig[desc.columns],"Visit descriptives")
    attr=[]
    for day in DAYS[1:]:
        for available in [False,True]:
            x=w.loc[w[day].notna().eq(available),"Day 1"]
            attr.append({"followup":day,"followup_observed":available,"baseline_n":len(x),"baseline_mean":x.mean(),"baseline_sd":x.std(ddof=1)})
    at=pd.DataFrame(attr); old=tab(run/"R1_attrition_descriptive_audit.tsv")
    req(at.followup.tolist()==old.followup.tolist() and at.followup_observed.tolist()==old.followup_observed.tolist(),"Attrition group mismatch")
    near(at.iloc[:,2:],old.iloc[:,2:],"Attrition descriptives")
    log("INDEPENDENT_PAIRED_MODELS=6/6; WILCOXON_SENSITIVITIES=6/6; HOLM2=PASS; DESCRIPTIVES_AND_ATTRITION=PASS")
    return rows

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ["root","r1-run","qualification","p1a-release"]:ap.add_argument("--"+name,type=Path,required=True)
    ap.add_argument("--approve",action="store_true");a=ap.parse_args()
    if not a.approve:ap.error("Explicit qualified R1 release approval required")
    root=a.root.resolve(strict=True);run=(root/a.r1_run).resolve(strict=True);q=(root/a.qualification).resolve(strict=True);ar=(root/a.p1a_release).resolve(strict=True)
    out=root/"results/p1_additional_evidence/R1_RSV_final_QA"/("R1_"+dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ"))
    out.mkdir(parents=True);report=out/"R1_G4_report.txt";pf=run/"protocol_frozen"
    try:
        with report.open("w",encoding="utf-8") as f:
            def log(m):print(m,flush=True);print(m,file=f,flush=True)
            log("=== PAPER 1 R1 | FINAL G4 RELEASE v1.0 ===");log("OUT="+str(out))
            verify(run,"RUN_SHA256.txt");verify(pf,"PROTOCOL_SHA256.txt");verify(q,"QUALIFICATION_SHA256.txt");verify(ar,"RELEASE_SHA256.txt")
            req(sha(pf/"R1_STATISTICAL_PROTOCOL_v1.3.txt")==PROTOCOL_SHA,"Expected frozen protocol SHA differs")
            prov=json.loads((pf/"R1_PROVENANCE.json").read_text())
            req(prov["matrix_sha256"]==MATRIX_SHA and prov["qualification_manifest_sha256"]==sha(q/"QUALIFICATION_SHA256.txt") and prov["p1a_release_manifest_sha256"]==sha(ar/"RELEASE_SHA256.txt"),"Parent provenance differs")
            req(sha(root/ARCH_PATH)==prov["original_architecture_sha256"] and sha(root/S11_PATH)==prov["S11_sha256"],"Original frozen inputs changed")
            req(prov["qualified_scope_approved"] and prov["unmatched_exclusion_approved"] and not prov["independence_verified"] and prov["expected_pairs"]==[85,68,63],"Scope or amendment provenance mismatch")
            matrix=Path(tab(q/"matrix_provenance.tsv",True).iloc[0].matrix_path);req(sha(matrix)==MATRIX_SHA,"Matrix SHA mismatch")
            log("RUN_PROTOCOL_QUALIFICATION_P1A_AND_MATRIX_CHECKSUMS=PASS")
            md=tab(q/"GSE188427_metadata_raw.tsv",True)
            r,hc,_=membership(md,pf,out,log)
            s=reconstruct(root,run,q,ar,pf,md,r,hc,matrix,log)
            rows=model_verification(run,s,out,log)
            # Copy only after every QA gate passes; preserve original v1.3 run bytes.
            staging=out/"R1_RELEASE_STAGING"
            shutil.copytree(run,staging/"evidence/original_run")
            shutil.copyfile(out/"independent_paired_model_verification.tsv",staging/"evidence/independent_paired_model_verification.tsv")
            shutil.copyfile(out/"baseline_arm_field_reconciliation.tsv",staging/"evidence/baseline_arm_field_reconciliation.tsv")
            shutil.copyfile(out/"PROVENANCE_CLARIFICATION.txt",staging/"evidence/PROVENANCE_CLARIFICATION.txt")
            (staging/"provenance").mkdir();shutil.copyfile(Path(__file__).resolve(),staging/"provenance"/Path(__file__).name)
            shutil.copyfile(q/"QUALIFICATION_SHA256.txt",staging/"provenance/QUALIFICATION_SOURCE_SHA256.txt")
            shutil.copyfile(ar/"RELEASE_SHA256.txt",staging/"provenance/P1A_SOURCE_RELEASE_SHA256.txt")
            scope=dict(status="G4_PASS_QUALIFIED_LONGITUDINAL",dataset="GSE188427",frozen_shared_core_n=130,measured_n=124,baseline_n=147,paired_n=[85,68,63],healthy_descriptive_n=51,excluded_unmatched_gsms=sorted(ORPHANS),cross_study_patient_independence_verified=False,scope="Within-cohort paired attenuation of the fixed shared-core score; no clinical recovery, causal, prognostic, age-adjusted, pathogen-specific or independent replication claim",source_run_manifest_sha256=sha(run/"RUN_SHA256.txt"),protocol_sha256=PROTOCOL_SHA,matrix_sha256=MATRIX_SHA)
            (staging/"EVIDENCE_SCOPE_AND_LIMITATIONS.json").write_text(json.dumps(scope,indent=2)+"\n")
            seal(staging,"RELEASE_SHA256.txt");verify(staging,"RELEASE_SHA256.txt")
            release=out/"R1_frozen_release";staging.rename(release);verify(release,"RELEASE_SHA256.txt")
            log(f"PRIMARY estimate={rows[0]['estimate']:.6g}; p={rows[0]['p_value']:.6g}")
            log("R1_G4=PASS_QUALIFIED_LONGITUDINAL; original run unchanged")
            log("FROZEN_RELEASE="+str(release));log("REPORT="+str(report))
        seal(out,"BATCH_SHA256.txt")
        return 0
    except (OSError,ValueError,AssertionError,KeyError,TypeError,pd.errors.ParserError) as e:
        msg="R1_G4=HOLD "+type(e).__name__+": "+str(e)
        print(msg); 
        with report.open("a",encoding="utf-8") as f:f.write(msg+"\n")
        print("REPORT="+str(report));return 2
if __name__=="__main__":sys.exit(main())
