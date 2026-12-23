#!/usr/bin/env python3
"""R1 qualified longitudinal test of the fixed shared130 program.
Verify metadata, gene signs, and exact paired membership; seal protocol before reading
numeric expression. Distinct trajectory question, not independent replication.
"""
import argparse,csv,datetime as dt,gzip,hashlib,json,re,shutil,sys
from pathlib import Path,PurePosixPath
import numpy as np
import pandas as pd
from scipy import stats

MATRIX_SHA="dae485b3bcbd80fab7a8f590e905115105235b7b8b9b87c01d39894a6d0c8ac8"
ARCH_PATH="results/figure2_influenza_centered/frozen_submission_v5/tables/Figure2C_v8_replicated_170_gene_architecture.tsv"
ARCH_SHA="bb9ed8d81d086ed4373dee1b1169efe8f2a727cfa95e34bda938cd4800e21297"
S11_PATH="results/session39_additional_supplementary_tables/frozen/S11/workbook/Supplementary_Table_S11_Evidence_Weighted_Gene_Prioritization_v1.0.xlsx"
S11_SHA="b6267e6d2c24e1de47b2e72ee208452cfcf2d993929cb0939c93ba683c6ab2e9"
TITLE=re.compile(r"^(IN|OUT)[ -]([0-9]+)(?:-D(1|30|180))?_RSV_Day (1|30|180)_(IN|OUT)$")
VISITS=["Day 1","Day 30","Day 180"]
# Exact metadata-only exclusions verified by the user's deposited-title audit.
EXCLUDED_FOLLOWUPS={
    ("GSM5682342","IN-08","Day 30","IN","A3733_066"),
    ("GSM5682463","OUT-306","Day 180","OUT","A3733_323"),
}
EXPECTED_PAIRS=(85,68,63)
LIMITATION=("Cross-study patient overlap with GSE38900 is unresolved; no shared GSMs were found, "
            "but distinct accession IDs do not establish independence. User explicitly approved "
            "qualified within-patient RSV trajectory only. No claims of independent validation, "
            "pathogen specificity, prognosis, causal recovery, age-adjusted normalization, or clinical outcomes.")
def req(ok,msg):
    if not ok:raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""):h.update(b)
    return h.hexdigest()
def verify(folder,name):
    seen=set()
    for l in (folder/name).read_text().splitlines():
        m=re.fullmatch(r"([a-f0-9]{64})  (.+)",l);req(m is not None,"Malformed manifest")
        h,r=m.groups();p=PurePosixPath(r);req(not p.is_absolute() and ".." not in p.parts and r not in seen,"Unsafe manifest")
        seen.add(r);v=folder/r;req(v.is_file() and not v.is_symlink() and sha(v)==h,"Checksum mismatch "+str(v))
    req(bool(seen),"Empty manifest")
def seal(folder,name):
    fs=sorted(p for p in folder.rglob("*") if p.is_file() and p!=folder/name)
    (folder/name).write_text("".join(f"{sha(p)}  {p.relative_to(folder)}\n" for p in fs))
def tab(p):return pd.read_csv(p,sep="\t",dtype=str,keep_default_na=False)
def save(df,p):df.to_csv(p,sep="\t",index=False,na_rep="NA",float_format="%.12g")
def stable(x):return "729230" if str(x)=="1231" else str(x)

def pairing(md,log):
    req(len(md)==md.gsm.nunique()==353 and md.title.is_unique,"GEO samples or titles not unique")
    req(set(md.char_disease)=={"RSV","Healthy person"},"Unexpected disease labels")
    r=md[md.char_disease.eq("RSV")].copy()
    h=md[md.char_disease.eq("Healthy person")].copy()
    req(len(r)==302 and len(h)==51 and h.char_day.eq("Day 1").all() and h.char_arm.eq("HC").all(),"Source disease/control metadata mismatch")
    req(r.char_day.value_counts().to_dict()=={"Day 1":147,"Day 30":86,"Day 180":69},"Unexpected RSV visit counts")
    req(set(r.char_arm)=={"IN","OUT"},"Unexpected RSV arm")
    codes=[];prefix=[];bad=[]
    for z in r.itertuples():
        m=TITLE.fullmatch(z.title)
        if not m:
            bad.append((z.gsm,z.title,"title did not match strict source pattern"));codes.append("");prefix.append("");continue
        a,num,d1,d2,a2=m.groups()
        if (d1 is not None and d1!=d2) or z.char_day!="Day "+d2 or z.char_arm!=a2:
            bad.append((z.gsm,z.title,"title vs metadata visit/arm discrepancy"))
        # Normalize the observed space/hyphen separator only; retain prefix and exact digits.
        # Never infer an ID from GSM order, a numeric token alone, or expression values.
        codes.append(a+"-"+num);prefix.append(a)
    if bad:
        log(f"UNRESOLVED_TITLE_COUNT={len(bad)}")
        log("UNRESOLVED_TITLE_EXAMPLES="+str(bad[:25]))
    req(not bad,"Source title parsing or metadata concordance failed; no expression analysis")
    r["subject_code"]=codes;r["title_prefix"]=prefix
    req(not r.duplicated(["subject_code","char_day"]).any(),"Duplicate subject-visit in source title")
    wide=r.pivot(index="subject_code",columns="char_day",values="gsm").reindex(columns=VISITS)
    if len(wide)!=147 or not wide["Day 1"].notna().all():
        unmatched=wide.index[wide["Day 1"].isna()].tolist()
        log(f"UNMATCHED_FOLLOWUP_CODES_N={len(unmatched)}; example={unmatched[:15]}; unique_codes={len(wide)}")
    req(len(wide)==149 and wide["Day 1"].notna().sum()==147,"Raw subject/acute count differs from audited metadata")
    base=r[r.char_day.eq("Day 1")]
    unmatched_codes=set(wide.index[wide["Day 1"].isna()])
    excluded=r[r.subject_code.isin(unmatched_codes)].copy()
    observed=set(excluded[["gsm","subject_code","char_day","char_arm","description"]].itertuples(index=False,name=None))
    req(len(excluded)==2 and observed==EXCLUDED_FOLLOWUPS,"Unexpected unmatched follow-up identities; no inference")
    # The two numbers are absent at baseline across BOTH prefixes, even ignoring zero padding.
    baseline_numbers=set(base.subject_code.str.split("-",n=1).str[1].astype(int))
    req(not (set(excluded.subject_code.str.split("-",n=1).str[1].astype(int)) & baseline_numbers),"Baseline numeric-ID contradiction; review metadata")
    excluded["exclusion_reason"]="No deposited baseline with matching full or numeric ID; patient pairing unresolved"
    log("UNMATCHED_FOLLOWUP_EXCLUSIONS=2; metadata-only; no reassignment or imputation")
    log(excluded[["gsm","subject_code","char_day","description","exclusion_reason"]].to_string(index=False))
    r=r[~r.gsm.isin(excluded.gsm)].copy()
    req(len(r)==300 and r.char_day.value_counts().to_dict()=={"Day 1":147,"Day 30":85,"Day 180":68},"Matched visit counts differ")
    wide=r.pivot(index="subject_code",columns="char_day",values="gsm").reindex(columns=VISITS)
    req(len(wide)==147 and wide["Day 1"].notna().all(),"Missing baseline-linked subject")
    n30=int(wide[["Day 1","Day 30"]].notna().all(axis=1).sum())
    n180=int(wide[["Day 1","Day 180"]].notna().all(axis=1).sum())
    nlate=int(wide[["Day 30","Day 180"]].notna().all(axis=1).sum())
    req((n30,n180,nlate)==EXPECTED_PAIRS,"Pair counts differ from metadata-amended denominators / published 63 complete triples")
    # Check numeric suffix collisions without merging distinct prefixed source codes.
    n=r.subject_code.str.split("-",n=1).str[1]
    collisions=int(r.assign(num=n).groupby("num").subject_code.nunique().gt(1).sum())
    log(f"DEPOSITED_TITLE_PAIRING=PASS; all RSV titles parsed; baseline unique={len(wide)}; D1-D30={n30}; D1-D180={n180}; D30-D180={nlate}")
    log(f"PATIENT_CODE_NUMERIC_SUFFIX_COLLISIONS={collisions}; full prefixed code retained; no inferred merge")
    log("DEPOSITED_ARM_BY_VISIT:\n"+pd.crosstab(r.char_day,r.char_arm).reindex(VISITS).to_string())
    log(f"TITLE_PREFIX_VS_ARM_DISCREPANCY_ROWS={int(r.title_prefix.ne(r.char_arm).sum())}; arm is not a modeled exposure")
    log("BASELINE_ARM_DISCREPANCY: deposited 113 IN/34 OUT vs series overview 110/37; preserve sample-level labels; no arm-specific contrasts.")
    log("PAIRING_TITLE_RULE=space or hyphen between prefix and digits; optional -D1/-D30/-D180 suffix at all visits; if present, suffix must match explicit title day; title day and trailing arm must match metadata; prefix and digit string retained")
    log("PAIRING_SOURCE_EXAMPLE=https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5682327; complete-triple count cross-check doi:10.1186/s12985-026-03400-1")
    return r,h,wide.reset_index(),excluded

def frozen_signs(root,a,q,log):
    program=tab(a/"evidence/protocol_frozen/frozen170_program.tsv")
    req(len(program)==170 and program.gene_symbol.is_unique and program.entrez_id.is_unique,"Frozen170 membership changed")
    shared=program[program.architecture_class.eq("Shared core")].copy()
    req(len(shared)==130,"Shared130 membership changed")
    ap=root/ARCH_PATH;sp=root/S11_PATH
    req(sha(ap)==ARCH_SHA and sha(sp)==S11_SHA,"Original Figure2C or Table S11 hash changed")
    arch=tab(ap)
    cols=["gene_symbol","architecture_class","flu_logFC","rsv6884_logFC"]
    req(set(cols)<=set(arch.columns) and len(arch)==170 and arch.gene_symbol.is_unique,"Original architecture table mismatch")
    ss=pd.read_excel(sp,sheet_name="Master_170",dtype={"gene_symbol":str})
    c2=["gene_symbol","discovery_rsv6884_logFC","discovery_rsv10558_logFC"]
    req(set(c2)<=set(ss.columns) and len(ss)==170 and ss.gene_symbol.is_unique,"Original S11 gene table mismatch")
    merged=shared[["gene_symbol","entrez_id","direction","architecture_class","flu_logFC"]].merge(arch[cols],on="gene_symbol",suffixes=("_frozen","_arch"),validate="one_to_one").merge(ss[c2],on="gene_symbol",validate="one_to_one")
    req(len(merged)==130 and merged.architecture_class_arch.eq("Shared core").all(),"Membership/class mismatch")
    dr=pd.to_numeric(merged.direction).to_numpy(int)
    req(set(dr)=={-1,1},"Invalid gene directions")
    for c in ["flu_logFC_frozen","flu_logFC_arch","rsv6884_logFC","discovery_rsv6884_logFC","discovery_rsv10558_logFC"]:
        v=pd.to_numeric(merged[c],errors="coerce").to_numpy(float)
        req(np.isfinite(v).all() and np.array_equal(np.sign(v),dr),"Inconsistent discovery direction: "+c)
    req(np.allclose(pd.to_numeric(merged.rsv6884_logFC),pd.to_numeric(merged.discovery_rsv6884_logFC),rtol=1e-8,atol=1e-9),"RSV6884 canonical and S11 effects differ")
    log("SHARED130_IAV_AND_BOTH_RSV_PLATFORM_SIGN_AGREEMENT=PASS")
    cov=tab(q/"frozen_shared130_entrez_coverage.tsv")
    req(len(cov)==130 and cov.gene_symbol.is_unique and set(cov.gene_symbol)==set(shared.gene_symbol),"Qualification target changed")
    p=merged.merge(cov[["gene_symbol","stable_entrez","feature_ids","coverage_status"]],on="gene_symbol",validate="one_to_one")
    req(p.stable_entrez.tolist()==[stable(x) for x in p.entrez_id],"Frozen stable IDs differ")
    req(set(p.coverage_status)<={"MEASURABLE","NOT_MEASURABLE"},"Ambiguous feature mappings")
    target=p[p.coverage_status.eq("MEASURABLE")].copy()
    req(len(target)==124 and target.feature_ids.is_unique,"Expected fixed measured 124-gene subset")
    req(pd.to_numeric(target.direction).value_counts().to_dict()=={1:118,-1:6},"Signed arm coverage differs")
    ids=set(tab(q/"GSE188427_feature_ids_only.tsv").feature_id)
    req(set(target.feature_ids)<=ids and len(ids)==18604,"Qualified feature registry differs")
    for t in target.itertuples():
        m=re.fullmatch(r"([1-9]\d*)_at",t.feature_ids)
        req(m is not None and stable(m.group(1))==t.stable_entrez,"Entrez feature mapping mismatch")
    log("FROZEN_SHARED_CORE_MEASURED=124/130; UP=118/123; DOWN=6/7")
    log("UNMEASURED="+",".join(p.loc[p.coverage_status.ne("MEASURABLE"),"gene_symbol"]))
    return p,target

def selected_matrix(path,gsms,features):
    seen=set();vals={};inside=False;end=False
    with gzip.open(path,"rt",encoding="utf-8",newline="") as f:
        for line in f:
            if not inside:
                if line.strip()=="!series_matrix_table_begin":
                    header=next(csv.reader([next(f)],delimiter="\t"))
                    req(header==["ID_REF"]+gsms,"Matrix header does not match frozen metadata")
                    inside=True
                continue
            if line.strip()=="!series_matrix_table_end":end=True;break
            row=next(csv.reader([line],delimiter="\t"));req(len(row)==354 and row[0] not in seen,"Malformed or duplicate matrix row")
            seen.add(row[0])
            if row[0] in features:
                try:vals[row[0]]=np.asarray(row[1:],dtype=float)
                except ValueError:raise ValueError("Nonnumeric frozen target feature "+row[0])
        for _ in f:pass
    req(end and len(seen)==18604 and set(vals)==features,"Target matrix incomplete")
    return vals

def score_fixed(values,target,md,r,out,log):
    X=np.vstack([values[g] for g in target.feature_ids])
    req(np.isfinite(X).all(),"Technical QC failure: nonfinite measured gene value")
    baseline=set(r.loc[r.char_day.eq("Day 1"),"gsm"])
    mask=md.gsm.isin(baseline).to_numpy()
    req(int(mask.sum())==147,"Baseline calibration mismatch")
    mu=X[:,mask].mean(axis=1);sd=X[:,mask].std(axis=1,ddof=1)
    req(np.isfinite(sd).all() and (sd>0).all(),"Technical QC failure: invariant baseline gene")
    z=(X-mu[:,None])/sd[:,None]
    directions=pd.to_numeric(target.direction).to_numpy(int)
    signed=(z*directions[:,None]).mean(axis=0)
    cm=signed[mask].mean();cs=signed[mask].std(ddof=1)
    req(np.isfinite(cs) and cs>0,"Technical QC failure: invariant baseline composite")
    score=(signed-cm)/cs
    np.testing.assert_allclose([score[mask].mean(),score[mask].std(ddof=1)],[0,1],atol=1e-10)
    q=target[["gene_symbol","stable_entrez","feature_ids","direction"]].copy()
    q["baseline_mean"]=mu;q["baseline_sd"]=sd;q["technical_status"]="PASS"
    save(q,out/"gene_baseline_standardization_audit.tsv")
    save(pd.DataFrame({"baseline_n":[int(mask.sum())],"composite_baseline_mean":[cm],"composite_baseline_sd":[cs]}),out/"composite_reference_parameters.tsv")
    scores=md[["gsm","title","char_disease","char_day","char_arm"]].copy()
    scores["shared124_score"]=score
    scores=scores.merge(r[["gsm","subject_code"]],on="gsm",how="left",validate="one_to_one")
    # No unmatched follow-up score contributes to any reported statistic or patient figure.
    scores=scores[scores.gsm.isin(r.gsm) | scores.char_disease.eq("Healthy person")].copy()
    req(len(scores)==351 and scores.loc[scores.char_disease.eq("RSV"),"subject_code"].notna().all(),"Analysis score membership differs")
    save(scores,out/"R1_patient_visit_scores.tsv")
    log("NUMERIC_QC=PASS; 124/124 genes across 353 submitted samples; 351 retained for reporting (300 linked RSV, 51 healthy); baseline reference held fixed")
    return scores

def paired(wide,x,y,name):
    a=wide[[x,y]].dropna()
    d=a[y].to_numpy(float)-a[x].to_numpy(float)
    n=len(d);req(n>=30 and np.isfinite(d).all(),"Paired denominator or missingness gate failure: "+name)
    sd=d.std(ddof=1);req(sd>0 and np.isfinite(sd),"Invariant paired difference")
    mean=d.mean();se=sd/np.sqrt(n);crit=stats.t.ppf(.975,n-1);p=2*stats.t.sf(abs(mean/se),n-1)
    # Independent library calculation for numerical QA of the same test (not a new hypothesis).
    alt=stats.ttest_rel(a[y],a[x]);np.testing.assert_allclose(p,alt.pvalue,rtol=1e-10,atol=1e-14)
    interval=alt.confidence_interval(.95);np.testing.assert_allclose([mean-crit*se,mean+crit*se],[interval.low,interval.high],rtol=1e-10,atol=1e-12)
    nonzero=d[d!=0]
    wp=float(stats.wilcoxon(nonzero,alternative="two-sided",method="auto").pvalue) if len(nonzero) else 1.
    return {"contrast":name,"n_pairs":n,"mean_first":a[x].mean(),"mean_second":a[y].mean(),"estimate":mean,"ci95_low":mean-crit*se,"ci95_high":mean+crit*se,"p_value":p,"negative_pairs":int((d<0).sum()),"median_change":np.median(d),"wilcoxon_sensitivity_p":wp,"status":"PASS"}

def holm(p):
    p=np.asarray(p,float);order=np.argsort(p);q=np.empty_like(p)
    q[order]=np.minimum(1,np.maximum.accumulate(p[order]*(len(p)-np.arange(len(p)))))
    return q

def outcomes(scores,out,log):
    r=scores[scores.char_disease.eq("RSV")]
    w=r.pivot(index="subject_code",columns="char_day",values="shared124_score").reindex(columns=VISITS)
    req(len(w)==147 and w["Day 1"].notna().all(),"Score pivot does not match baseline-linked membership")
    complete=w.dropna()
    req(len(complete)==63,"Complete-triple denominator changed")
    combos=[("Day 1","Day 30","PRIMARY_D30_minus_D1"),("Day 1","Day 180","SECONDARY_D180_minus_D1"),("Day 30","Day 180","SECONDARY_D180_minus_D30")]
    res=pd.DataFrame([paired(w,a,b,n) for a,b,n in combos])
    req(tuple(res.n_pairs)==EXPECTED_PAIRS,"Unexpected paired analysis denominators")
    res["secondary_Holm_q"]=np.nan
    res.loc[1:2,"secondary_Holm_q"]=holm(res.loc[1:2,"p_value"])
    res["family"]=["primary_single","secondary_Holm_2","secondary_Holm_2"]
    comp=pd.DataFrame([paired(complete,a,b,"COMPLETE_TRIPLE_"+n) for a,b,n in combos])
    save(res,out/"R1_primary_secondary_paired_models.tsv")
    save(comp,out/"R1_complete_triple_sensitivity.tsv")
    save(w.reset_index(),out/"R1_patient_wide_scores.tsv")
    desc=scores.groupby(["char_disease","char_day"]).shared124_score.agg(["count","mean","std","median","min","max"]).reset_index()
    save(desc,out/"R1_visit_descriptives.tsv")
    attr=[]
    for day in ["Day 30","Day 180"]:
        for available,v in w.groupby(w[day].notna()):
            attr.append({"followup":day,"followup_observed":available,"baseline_n":len(v),"baseline_mean":v["Day 1"].mean(),"baseline_sd":v["Day 1"].std(ddof=1)})
    save(pd.DataFrame(attr),out/"R1_attrition_descriptive_audit.tsv")
    log("\n=== R1 PAIRED SCORE CONTRASTS (FOLLOW-UP MINUS EARLIER VISIT) ===")
    log(res.to_string(index=False,float_format=lambda v:f"{v:.6g}"))
    log("\n=== COMPLETE-TRIPLE SENSITIVITY (DESCRIPTIVE P VALUES) ===")
    log(comp[["contrast","n_pairs","estimate","ci95_low","ci95_high","p_value"]].to_string(index=False,float_format=lambda v:f"{v:.6g}"))
    log("\n=== VISIT DESCRIPTIVES (BASELINE CALIBRATION; NOT AGE-ADJUSTED) ===")
    log(desc.to_string(index=False,float_format=lambda v:f"{v:.6g}"))
    log("\n=== ATTRITION DESCRIPTIVE AUDIT ===")
    log(pd.DataFrame(attr).to_string(index=False,float_format=lambda v:f"{v:.6g}"))
    primary=res.iloc[0]
    log("PRIMARY="+("SUPPORTIVE_PAIRED_DECLINE" if primary.estimate<0 and primary.p_value<.05 else "NO_SUPPORT_FOR_PRESPECIFIED_DECLINE"))
    log("INDEPENDENT_PAIRED_T_NUMERICAL_CHECKS=6/6; secondary Holm family=2; sensitivity P values descriptive")

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,required=True);ap.add_argument("--p1a-release",type=Path,required=True);ap.add_argument("--qualification",type=Path,required=True)
    ap.add_argument("--approve-qualified-trajectory",action="store_true")
    ap.add_argument("--approve-unmatched-exclusion",action="store_true",help="Approve metadata-only exclusion of the two specifically audited unmatched follow-ups")
    a=ap.parse_args()
    if not a.approve_qualified_trajectory or not a.approve_unmatched_exclusion:
        ap.error("Explicit qualified trajectory and unmatched-followup exclusion approvals required")
    root=a.root.resolve(strict=True);rel=(root/a.p1a_release).resolve(strict=True);q=(root/a.qualification).resolve(strict=True)
    out=root/"results/p1_additional_evidence/R1_RSV_paired_trajectory"/("R1_"+dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ"));out.mkdir(parents=True)
    report=out/"R1_trajectory_report.txt";rc=0;frozen=False;started=False
    with report.open("w",encoding="utf-8") as f:
        def log(msg):print(msg,flush=True);print(msg,file=f,flush=True)
        log("=== PAPER 1 R1 | QUALIFIED PAIRED SHARED-CORE TRAJECTORY v1.3 ===");log("OUT="+str(out))
        try:
            verify(rel,"RELEASE_SHA256.txt");verify(q,"QUALIFICATION_SHA256.txt")
            prov=tab(q/"matrix_provenance.tsv").iloc[0]
            mat=Path(prov.matrix_path);req(prov.sha256==MATRIX_SHA and sha(mat)==MATRIX_SHA,"Original matrix SHA differs")
            md=tab(q/"GSE188427_metadata_raw.tsv")
            req(set(md.platform_id)=={"GPL25336"} and set(md.organism_ch1)=={"Homo sapiens"},"Platform/species changed")
            req(md.data_processing.nunique()==1 and "RMA" in md.data_processing.iloc[0] and "ENTREZG" in md.data_processing.iloc[0],"Source processing mismatch")
            log("PREVIOUS_RELEASE_QUALIFICATION_AND_MATRIX_CHECKSUMS=PASS")
            r,h,wide,excluded=pairing(md,log)
            coverage,target=frozen_signs(root,rel,q,log)
            pf=out/"protocol_frozen";pf.mkdir()
            save(coverage,pf/"frozen_shared130_all_coverage_and_signs.tsv");save(target,pf/"measured_shared124_membership.tsv")
            save(r[["gsm","title","subject_code","char_day","char_arm"]],pf/"RSV_sample_membership.tsv");save(wide,pf/"patient_visit_pairing.tsv")
            save(h[["gsm","title","char_day","char_arm"]],pf/"healthy_descriptive_membership.tsv")
            save(excluded[["gsm","title","subject_code","char_day","char_arm","description","exclusion_reason"]],pf/"excluded_unmatched_followups.tsv")
            protocol=f"""R1 QUALIFIED TRAJECTORY v1.3, frozen before numeric matrix inspection.
Activation: user explicitly approves targeted, limited longitudinal analysis. GSE188427 / GPL25336,
processed log2 RMA alternative Entrez CDF v20. Source overview 147 RSV, 86 and 69 follow-ups,
51 healthy controls. Deposited title stem IN/OUT-number, accepting a single space or hyphen as separator.
The optional -D1/-D30/-D180 suffix must agree with the explicit title day when present;
the explicit title day and trailing arm must match deposited metadata for every sample.
Retain exact ID prefix and digit string, normalizing only the separator. Require unique
subject-visit, all 147 deposited baseline samples and 63 complete triples.
Metadata-only amendment before any expression inspection: exclude GSM5682342 (IN-08,
Day 30) and GSM5682463 (OUT-306, Day 180), because neither identifier has a deposited
baseline match even across prefixes after checking numeric IDs. Do not infer or impute
pairing. Retain 300 linked RSV samples (147, 85, 68) and 51 descriptive healthy samples.
Freeze the two exclusions with exact identifiers and reasons. No unmatched follow-up
contributes to any reported statistics or figures. Baseline IN/OUT counts in deposited
metadata differ from overview; no arm-stratified inference.
{LIMITATION}
Target: measured 124/130 frozen Shared core (118/123 up, 6/7 down); signs agree across original
IAV and both RSV platform effects. No redefinition or replacement. Require all measured
features finite across all 353 submitted samples and nonzero SD over all 147 acute RSV
baseline samples. Gene z=(expression - acute RSV mean)/sample SD, fixed for ALL visits
and healthy references. Composite = mean signed gene z, then standardized by acute RSV
composite mean and sample SD, fixed for ALL samples. No renormalization across visits.
Primary: paired mean score difference day30 minus day1, n=85, two-sided paired t test,
95% t CI, alpha .05, expected negative; one primary test. Secondary: day180 minus day1
(n=68) and day180 minus day30 (n=63), two-sided paired t tests with Holm family of two.
Sensitivity: paired Wilcoxon on nonzero differences for each contrast, and same paired
t estimates on all 63 complete triples; report all nominal sensitivity P values as
descriptive, no additional claims. Report pair counts, means, CIs, medians, attrition
baseline summaries and all negative findings. At least 30 pairs per contrast. Healthy
baseline controls are descriptive only, not age-matched across follow-up. No age or
cell-composition adjustment is supported by deposited fields. Changes include possible
maturation, cell-composition, other exposures and selective follow-up; no inference
about clinical recovery, immune-cell mechanisms or health normalization.
Published context: Jia et al. Virology Journal, 2026, doi:10.1186/s12985-026-03400-1 already
studied generic longitudinal recovery in GSE188427. This fixed-signature test is not
a claim to discovery of RSV recovery programs.
"""
            (pf/"R1_STATISTICAL_PROTOCOL_v1.3.txt").write_text(protocol,encoding="utf-8")
            (pf/"R1_PROVENANCE.json").write_text(json.dumps({"matrix_sha256":MATRIX_SHA,"qualification_manifest_sha256":sha(q/"QUALIFICATION_SHA256.txt"),"p1a_release_manifest_sha256":sha(rel/"RELEASE_SHA256.txt"),"original_architecture_sha256":ARCH_SHA,"S11_sha256":S11_SHA,"qualified_scope_approved":True,"unmatched_exclusion_approved":True,"metadata_only_amendment":True,"excluded_gsms":sorted(t[0] for t in EXCLUDED_FOLLOWUPS),"expected_pairs":list(EXPECTED_PAIRS),"independence_verified":False},indent=2)+"\n")
            shutil.copyfile(Path(__file__).resolve(),pf/Path(__file__).name)
            seal(pf,"PROTOCOL_SHA256.txt");verify(pf,"PROTOCOL_SHA256.txt");frozen=True
            log("G0=QUALIFIED_LIMITED_OVERLAP_UNRESOLVED; G1=PASS; G2=FROZEN")
            log("PROTOCOL_SHA256="+sha(pf/"R1_STATISTICAL_PROTOCOL_v1.3.txt"))
            log("BEGIN_NUMERIC_TECHNICAL_QC")
            started=True;values=selected_matrix(mat,md.gsm.tolist(),set(target.feature_ids))
            scores=score_fixed(values,target,md,r,out,log)
            outcomes(scores,out,log)
            log("G3=COMPLETE_REVIEW_REQUIRED; G4=NOT_RUN")
            log(LIMITATION)
        except (OSError,ValueError,KeyError,EOFError,AssertionError,pd.errors.ParserError,csv.Error) as e:
            rc=2;log("R1=HOLD "+type(e).__name__+": "+str(e))
            log(f"G2={'FROZEN' if frozen else 'NOT_FROZEN'}; NUMERIC_MATRIX_STARTED={'YES' if started else 'NO'}")
        log("REPORT="+str(report))
    seal(out,"RUN_SHA256.txt")
    return rc
if __name__=="__main__":sys.exit(main())
