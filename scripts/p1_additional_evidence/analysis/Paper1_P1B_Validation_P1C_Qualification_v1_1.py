#!/usr/bin/env python3
"""Prospectively qualify/run P1-B complementary mixed-influenza validation; audit P1-C metadata."""
import argparse, csv, datetime as dt, gzip, hashlib, importlib.util, io, json, types, os, re, shutil, subprocess, sys, zipfile
from pathlib import Path, PurePosixPath
import numpy as np
import pandas as pd

B_MATRIX_SHA="7985f32244f6b2b6ddbc63a61fdfbd987a8d182b12978a29c38506badbe561db"
PLATFORM_URL="https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL21nnn/GPL21185/soft/GPL21185_family.soft.gz"
SUPP_BASE="https://pmc.ncbi.nlm.nih.gov/articles/instance/6668409/bin/"
CDN_BASE="https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41467-019-11249-y/MediaObjects/"
STRICT=set("EIF2AK2 HERC6 MX1 PARP12 PRIC285 SAMD9L TIMD4 TRIM25 USP18 XAF1".split())
C_FILES=[
"data/neural_network/external/GSE42026/metadata/GSE42026_COMBINED_METADATA.tsv",
"data/neural_network/external/GSE42026/metadata/GSE42026_sample_metadata.tsv",
"runtime_test_logs/NN-02B/GSE42026_CLINICAL_METADATA.tsv"]

def req(v,msg):
    if not v:raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""):h.update(b)
    return h.hexdigest()
def read(p,strings=True):
    return pd.read_csv(p,sep="\t",dtype=str if strings else None,keep_default_na=not strings)
def tsv(d,p):
    d.to_csv(p,sep="\t",index=False,na_rep="NA",float_format="%.12g")
def verify(d,name):
    entries={}
    for line in (d/name).read_text().splitlines():
        m=re.fullmatch(r"([0-9a-f]{64})  (.+)",line)
        req(m is not None,"Malformed manifest")
        h,r=m.groups();p=PurePosixPath(r)
        req(not p.is_absolute() and ".." not in p.parts and r not in entries,"Unsafe manifest")
        req((d/r).is_file() and not (d/r).is_symlink() and sha(d/r)==h,"Manifest mismatch: "+r)
        entries[r]=h
    req(bool(entries),"Empty manifest")
    return entries
def seal(d,name):
    fs=sorted(p for p in d.rglob("*") if p.is_file() and p.name!=name)
    (d/name).write_text("".join(f"{sha(p)}  {p.relative_to(d)}\n" for p in fs))
def ident(s):
    s=str(s).strip()
    if not re.fullmatch(r"[1-9]\d*(?:\.0+)?",s):return ""
    n=str(int(s.split(".")[0])); return "729230" if n=="1231" else n
def download(url,path,max_time=80):
    partial=path.with_name(path.name+".part")
    subprocess.run(["curl","--fail","--location","--silent","--show-error","--connect-timeout","12","--max-time",str(max_time),"--output",str(partial),url],check=True)
    partial.replace(path)
def source_file(name,out,validator,log):
    p=out/name
    for base in [SUPP_BASE,CDN_BASE]:
        try:
            download(base+name,p,45)
            if validator(p):
                log(f"AUTHOR_SUPPLEMENT_ACQUIRED={name}; url={base+name}; SHA256={sha(p)}")
                return p
            log("SUPPLEMENT_RESPONSE_NOT_EXPECTED_FORMAT "+base+name)
        except (OSError,subprocess.SubprocessError) as exc:
            log(f"SUPPLEMENT_ACQUISITION_ATTEMPT_FAILED {base+name}: {type(exc).__name__}")
    return None

def supplement_audit(meta,out,log):
    """Search author supplements for explicit identifiers before mixed-cohort analysis.
    Do not infer subtype or ventilation from aggregate counts or figure values."""
    ids=set(meta.gsm.str.lower())|set(meta.title.str.lower())
    hits=[]; possible=False
    z=source_file("41467_2019_11249_MOESM3_ESM.zip",out,zipfile.is_zipfile,log)
    if z:
        with zipfile.ZipFile(z) as archive:
            total=sum(i.file_size for i in archive.infolist())
            req(total<100_000_000,"Unexpectedly large source-data archive")
            for member in archive.infolist():
                if member.is_dir():continue
                name=member.filename
                if name.lower().endswith((".xlsx",".xls")):
                    try:
                        xl=pd.ExcelFile(io.BytesIO(archive.read(member)))
                        for sheet in xl.sheet_names:
                            d=pd.read_excel(xl,sheet_name=sheet,header=None,dtype=str,keep_default_na=False)
                            found={str(v).strip().lower() for v in d.to_numpy().ravel() if str(v).strip().lower() in ids}
                            possible |= bool(found)
                            hits.append({"member":name,"sheet":sheet,"exact_identifier_matches":len(found)})
                    except (ImportError,ValueError,OSError) as exc:
                        hits.append({"member":name,"sheet":"UNREADABLE "+type(exc).__name__,"exact_identifier_matches":-1})
                elif name.lower().endswith((".tsv",".csv",".txt")):
                    text=archive.read(member).decode("utf-8",errors="replace").lower()
                    found={x for x in ids if re.search(r"(?<![\w])"+re.escape(x)+r"(?![\w])",text)}
                    possible |= bool(found)
                    hits.append({"member":name,"sheet":"","exact_identifier_matches":len(found)})
                else:
                    hits.append({"member":name,"sheet":"NOT_TABULAR","exact_identifier_matches":-1})
    pdf=source_file("41467_2019_11249_MOESM1_ESM.pdf",out,
                    lambda p:p.open("rb").read(5)==b"%PDF-",log)
    # PDF prefix check above is format validation, not proof of readable supplementary content.
    if pdf and not shutil.which("pdftotext"):log("SUPPLEMENT_PDF_TEXT_UNAVAILABLE: pdftotext not installed")
    if pdf and shutil.which("pdftotext"):
        try:
            r=subprocess.run(["pdftotext","-layout",str(pdf),"-"],check=True,capture_output=True,text=True,errors="replace",timeout=45)
            text=r.stdout.lower()
            found={x for x in ids if re.search(r"(?<![\w])"+re.escape(x)+r"(?![\w])",text)}
            possible |= bool(found)
            hits.append({"member":pdf.name,"sheet":"PDF exact ID text search","exact_identifier_matches":len(found)})
        except (OSError,subprocess.SubprocessError):log("SUPPLEMENT_PDF_TEXT_UNAVAILABLE")
    tsv(pd.DataFrame(hits,columns=["member","sheet","exact_identifier_matches"]),out/"author_supplement_identifier_audit.tsv")
    log(f"AUTHOR_SUPPLEMENT_SHEETS_OR_MEMBERS_INSPECTED={len(hits)}; ANY_EXACT_SAMPLE_IDENTIFIER_MATCH={possible}")
    if possible:
        log("P1B_HOLD: matching source identifiers found; review author files for exact subtype and respiratory-support labels before choosing mixed endpoint.")
        return False
    log("Exact sample-level subtype/ventilation mapping not recovered in bounded metadata/supplement audit; mixed validation explicitly authorized. Aggregate counts not converted into patient labels.")
    return True

def platform_map(path,probes):
    """Read vendor platform annotation only, using single-valued locus IDs."""
    rows=[]; header=None; end=False
    with gzip.open(path,"rt",encoding="utf-8-sig",errors="strict",newline="") as f:
        for line in f:
            if line.startswith("!platform_table_end"):
                end=True;break
            if header is None:
                if line.startswith(("!","#","^")):continue
                v=next(csv.reader([line],delimiter="\t"))
                if {"ID","LOCUSLINK_ID","GENE_SYMBOL"}.issubset(v):
                    header=v; pc=v.index("ID"); ec=v.index("LOCUSLINK_ID"); sc=v.index("GENE_SYMBOL")
                continue
            if not line.strip():continue
            v=next(csv.reader([line],delimiter="\t"))
            req(len(v)==len(header),"Platform row width mismatch")
            if v[pc] in probes:
                rows.append((v[pc],ident(v[ec]),v[sc].strip()))
    req(header is not None and end and len(rows)>0,"Unrecognized SOFT platform annotation")
    a=pd.DataFrame(rows,columns=["probe","entrez_id","platform_symbol"])
    bad=set(a.loc[a.entrez_id.eq("")|a.platform_symbol.str.contains(r"[|;,/]",regex=True),"probe"])
    a=a[~a.probe.isin(bad)].drop_duplicates()
    conflict=set(a.groupby("probe").entrez_id.nunique().loc[lambda x:x>1].index)
    syconflict=set(a.groupby("probe").platform_symbol.nunique().loc[lambda x:x>1].index)
    return a[~a.probe.isin(conflict|syconflict)].drop_duplicates("probe")

def audit_c(root,batch,out,log):
    d=out/"P1C_metadata_qualification";d.mkdir()
    met=read(batch/"P1BC_preflight/GSE42026/sample_metadata_raw.tsv")
    virus=met[met.char_infecting_pathogen.isin(["Influenza A H1N1/09","RSV"])]
    req(len(virus)==41 and virus.char_infecting_pathogen.value_counts().to_dict()=={"RSV":22,"Influenza A H1N1/09":19},"P1-C cohort counts differ")
    records=[]
    log("\n=== P1-C COVARIATE ELIGIBILITY (NO EXPRESSION) ===")
    for name in C_FILES:
        path=root/name
        if not path.is_file(): log("METADATA_MISSING "+name);continue
        x=read(path)
        log(f"METADATA_FILE={name}; shape={x.shape}; SHA256={sha(path)}; COLUMNS={list(x.columns)}")
        idcols=[c for c in x.columns if len(set(x[c].str.strip())&set(met.gsm))>=1]
        log("POTENTIAL_GSM_JOIN_COLUMNS="+str(idcols))
        fields=[c for c in x.columns if re.search("age|gender|sex|coinfect|bacterial|pathogen|diagnos|group|severity|composition",c,re.I)]
        if idcols:
            col=max(idcols,key=lambda c:len(set(x[c].str.strip())&set(virus.gsm)))
            matched=x[x[col].str.strip().isin(set(virus.gsm))].copy()
            log(f"VIRUS_GSM_MATCHED={matched[col].nunique()}/41; rows={len(matched)}; duplicate_GSM={matched[col].duplicated().sum()}")
            for c in fields:
                vals=matched[c].str.strip()
                missing=vals.str.lower().isin(["","na","n/a","none","nan","unknown","not available"])
                records.append({"file":name,"join_column":col,"field":c,"virus_rows":len(matched),"missing_like":int(missing.sum()),"distinct":int(vals.nunique())})
                log(f"FIELD {c}: missing_like={missing.sum()}/{len(matched)}; distinct={vals.nunique()}")
                if vals.nunique()<=12:log("  COUNTS "+str(vals.value_counts().to_dict()))
                if re.search("age",c,re.I):
                    num=pd.to_numeric(vals,errors="coerce")
                    log(f"  NUMERIC_AGE_N={num.notna().sum()}; range={num.min()}..{num.max()} (units require source verification)")
                    ages=pd.DataFrame({"_gsm":matched[col].str.strip(),"_num_age":num})
                    grp=ages.merge(virus[["gsm","char_infecting_pathogen"]].rename(columns={"char_infecting_pathogen":"_pathogen"}),left_on="_gsm",right_on="gsm",how="inner")
                    log(grp.groupby("_pathogen")["_num_age"].agg(["count","min","median","max"]).to_string())
        else:
            log("NO_EXACT_GSM_JOIN; do not infer order/subtitle labels")
    tsv(pd.DataFrame(records,columns=["file","join_column","field","virus_rows","missing_like","distinct"]),d/"metadata_field_audit.tsv")
    log("P1-C=HOLD until authoritative age units, covariate support and coinfection information are reviewed; prior-used cohort; no adjusted contrast attempted")

def audit_age(meta,out,log):
    """Use deposited numeric ages, with explicit discrepancy and source-criterion flags."""
    raw=meta.char_age.str.strip()
    missing=raw.str.lower().isin(["","na","n/a","nan","unknown","not available","not applicable","null","--"])
    parsed=pd.to_numeric(raw.where(~missing),errors="coerce")
    invalid=(~missing)&(~np.isfinite(parsed)|~parsed.between(17,90))
    audit=meta[["gsm","title","char_severity","char_age"]].copy()
    audit["age_years"]=parsed
    audit["age_status"]=np.where(missing,"MISSING",np.where(invalid,"REVIEW",np.where(parsed.le(18),"SOURCE_AGE_CRITERION_DISCREPANCY","VALID")))
    tsv(audit,out/"deposited_age_qualification.tsv")
    log("AGE_SOURCE=GEO deposited age in years; Tang et al. 2019 reported recruitment >18; published independent dataset inventory reports GSE101702 age range 17–90 (PMC10393163).")
    log(f"AGE_RANGE_ALL_INFLUENZA={parsed.min()}..{parsed.max()}; N_MISSING={int(missing.sum())}; N_AT_OR_BELOW_18={int(parsed.le(18).sum())}; N_INVALID={int(invalid.sum())}")
    log("AGE_CRITERION_DISCREPANCY_BY_SEVERITY:\n"+pd.crosstab(meta.char_severity,parsed.le(18)).to_string())
    if invalid.any():
        log("UNRESOLVED_AGE_TOKENS="+str(raw[invalid].value_counts().to_dict()))
    req(not invalid.any(),"Unexpected/unresolved patient age outside documented dataset range; inspect deposited_age_qualification.tsv")
    return parsed

def run_b(root,batch,out,log):
    b=out/"P1B_complementary_validation";b.mkdir()
    pre=batch/"P1BC_preflight/GSE101702"
    verify(pre,"PREFLIGHT_SHA256.txt")
    release=batch/"P1A_frozen_release"
    verify(release,"RELEASE_SHA256.txt")
    source=release/"evidence"
    frozen=source/"protocol_frozen"
    # Import only the validated, checksummed frozen producer's common score and HC3 routines.
    code_path=frozen/"Paper1_P1A_Clinical_Analysis_v1_0.py"
    pa=types.ModuleType("frozen_p1a");pa.__file__=str(code_path)
    exec(compile(code_path.read_text(encoding="utf-8"),str(code_path),"exec"),pa.__dict__)
    raw=read(pre/"sample_metadata_raw.tsv")
    meta=raw[raw.char_diagnosis.eq("influenza")].copy()
    req(len(meta)==meta.gsm.nunique()==meta.title.nunique()==107 and meta.char_severity.value_counts().to_dict()=={"flu_mod":63,"flu_svre":44},"GSE101702 per-sample labels differ")
    req(set(raw.char_diagnosis)=={"influenza","healthy"} and raw.loc[raw.char_diagnosis.eq("healthy"),"char_severity"].eq("hlty_ctrl").all(),"Diagnosis/severity label consistency failed")
    req(set(meta.char_sex)=={"m","f"},"Unexpected sex categories")
    log("\n=== P1-B MATCHED PLATFORM QUALIFICATION ===")
    log("GEO_SAMPLE_LEVEL_LABELS=PASS; mixed influenza 107, moderate 63, severe 44, healthy 52 excluded")
    known_age=audit_age(meta,b,log)
    meta["age_years"]=known_age
    log("AGE_COMPLETE_BY_SEVERITY:\n"+pd.crosstab(meta.char_severity,known_age.notna()).to_string())
    log("SEX_BY_SEVERITY:\n"+pd.crosstab(meta.char_severity,meta.char_sex).to_string())
    supp=b/"author_supplement_audit";supp.mkdir()
    if not supplement_audit(meta,supp,log):
        log("P1-B=HOLD; no expression values inspected");return 2
    matrix=Path(read(pre/"file_provenance.tsv").iloc[0].matrix_path)
    req(sha(matrix)==B_MATRIX_SHA,"GSE101702 matrix checksum mismatch")
    probes=set(read(pre/"probe_ids_only.tsv").probe_id)
    req(len(probes)==31032,"Unexpected matrix probe ID count")
    platform=b/"GPL21185_family.soft.gz"
    download(PLATFORM_URL,platform,180)
    log(f"PLATFORM_ANNOTATION_SHA256={sha(platform)}; SOURCE={PLATFORM_URL}")
    mapping=platform_map(platform,probes)
    program=read(frozen/"frozen170_program.tsv")
    ifn=read(frozen/"IFN220_nonoverlap_eligibility.tsv")
    ifn=ifn[ifn.status.eq("MEASURABLE")]
    req(len(program)==program.entrez_id.nunique()==170 and len(ifn)==ifn.entrez_id.nunique()==159,"Frozen target/reference membership differs")
    req(set(program.entrez_id).isdisjoint(set(ifn.entrez_id)),"Input programs overlap")
    tm=mapping[mapping.entrez_id.isin(set(program.entrez_id))].merge(program[["gene_symbol","entrez_id"]],on="entrez_id",validate="many_to_one").rename(columns={"gene_symbol":"gene"})
    im=mapping[mapping.entrez_id.isin(set(ifn.entrez_id))].copy()
    req(set(tm.probe).isdisjoint(set(im.probe)),"Overlapping target and control probes")
    measured=program.gene_symbol.isin(set(tm.gene))
    dirs=pd.to_numeric(program.direction).astype(int)
    up=int((measured&dirs.eq(1)).sum());down=int((measured&dirs.eq(-1)).sum())
    nf=im.entrez_id.nunique(); st=set(tm.gene)&STRICT
    log(f"TARGET_COVERAGE={int(measured.sum())}/170; UP={up}/163; DOWN={down}/7; STRICT10={len(st)}/10; SAME_P1A_IFN_REFERENCE_COVERAGE={nf}/159")
    log("UNMEASURED_TARGET="+",".join(program.loc[~measured,"gene_symbol"]))
    log("UNMEASURED_STRICT10="+",".join(sorted(STRICT-st)))
    # Prospective thresholds selected outcome-blind; no data-driven refitting.
    req(measured.sum()>=153 and up>=131 and down>=6,"Target coverage below 90% total / 80% each signed arm; HOLD rather than refit")
    req(nf>=128 and nf>=50,"Fixed P1A IFN reference coverage below 80%/50; HOLD")
    pf=b/"protocol_frozen";pf.mkdir()
    prog=program[measured].copy(); ifng=ifn[ifn.entrez_id.isin(set(im.entrez_id))].copy()
    tsv(prog,pf/"target_measurable_membership.tsv");tsv(ifng,pf/"IFN_measurable_membership.tsv")
    tsv(tm,pf/"target_probe_map.tsv");tsv(im,pf/"IFN_probe_map.tsv")
    tsv(meta,pf/"GSE101702_mixed_influenza_metadata.tsv")
    protocol=f"""P1-B COMPLEMENTARY VALIDATION v1.1 — frozen before numeric expression values.
Source: GSE101702 / Tang et al. 2019 doi:10.1038/s41467-019-11249-y. Author GEO sample-level labels: 63 flu_mod and 44 flu_svre, 52 healthy excluded. Published aggregate counts include 14 influenza B (10 moderate,4 severe); 42/44 severe mechanical ventilation, two noninvasive respiratory support. No exact subtype/ventilation mapping recovered by bounded supplement audit; user explicitly authorized mixed-influenza severity validation, not IAV-only mechanical-ventilation replication.
Use fixed measured subset of original signed frozen170 (coverage {len(prog)}/170; up {up}/163, down {down}/7), without outcome-based selection; if partial, call measured-subset score. Use measured subset of SAME P1-A nonoverlap IFN159 ({nf}/159), no replacement genes. Coverage gates >=90% total, >=80% each sign arm, IFN >=80% and >=50 genes. Unique stable ID platform mapping; historical CCR2 1231->729230 as in P1-A. Median finite probes per gene per patient; no imputation, nonzero variance, no further transformation of processed submitted matrix. Calculate z-scores using all 107 influenza patients and sample SD; signed mean then standardized composite, same convention as P1-A. IFN unsigned mean-z then standardize. Require all frozen-measurable genes finite for every influenza sample and nonzero variance or stop.
Age handling decision, prior to any numeric expression inspection: retain every author-labeled influenza patient for scoring and use deposited numeric ages within 17–90 in the complete-case adjusted primary model (the range is documented in the independent dataset inventory PMC10393163). Tang et al. reported a recruitment criterion of >18 years; explicitly flag each deposited age <=18 rather than silently recoding/excluding. Run an additional source-age-criterion sensitivity (>18 years, complete age) using identical full-cohort standardization and model; do not promote it to primary or use it to select genes. Treat only recognized missing tokens as missing; unresolved or out-of-range values trigger HOLD.
Primary endpoint: OLS score ~ severe_label + age/10 + sex (male) + IFN score, complete age/sex, two-sided HC3 with t-based 95% CI; positive coefficient with p<0.05 would support complementary severity association. Report unadjusted (all 107), age/sex adjusted (same complete cases); timing and bacterial covariates unavailable, no equivalent fully adjusted or prognosis claim. Same rank, VIF<=10, max leverage<0.95, residual df>=20, >=10/group gates as P1-A. All ten Strict10 genes reported (missing/limited NOT_EVALUABLE; fixed BH family of 10 with unavailable p=1 solely for adjustment). Individual gene outcomes use z-score and same primary design. Gene-level comparison with P1-A is descriptive because endpoint and covariates differ. All null evidence retained. No discovery, ROC model, or outcome-guided subgroup selection.
"""
    (pf/"P1B_mixed_influenza_protocol_v1.1.txt").write_text(protocol)
    (pf/"PROVENANCE.json").write_text(json.dumps({"mixed_scope_approved":True,"age_range_reference":"https://pmc.ncbi.nlm.nih.gov/articles/PMC10393163/","age_source_criterion_sensitivity":"age_years > 18","matrix_sha256":B_MATRIX_SHA,"platform_sha256":sha(platform),"source_release_sha256":sha(release/"RELEASE_SHA256.txt"),"source_article":"https://doi.org/10.1038/s41467-019-11249-y","preflight_sha256":sha(pre/"PREFLIGHT_SHA256.txt")},indent=2))
    shutil.copyfile(Path(__file__).resolve(),pf/Path(__file__).name)
    seal(pf,"PROTOCOL_SHA256.txt");verify(pf,"PROTOCOL_SHA256.txt")
    log("P1-B_G2=FROZEN; BEGIN_OUTCOME_BLIND_NUMERIC_QC")
    # Prior frozen producer provides identical tested numeric reading and HC3 routines.
    pa.MATRIX_ROWS=31032;pa.MATRIX_SAMPLES=159
    vv=pa.read_selected_matrix(matrix,meta.gsm.tolist(),set(tm.probe)|set(im.probe),raw.gsm.tolist())
    genes=prog.gene_symbol.tolist(); refs=ifng.entrez_id.tolist()
    ty,tqc=pa.collapse(vv,tm,"gene",genes);iy,iqc=pa.collapse(vv,im,"entrez_id",refs)
    tsv(tqc,b/"target_technical_QC.tsv");tsv(iqc,b/"IFN_technical_QC.tsv")
    req(tqc.status.eq("PASS").all() and iqc.status.eq("PASS").all(),"Numeric QC failed; no P1-B severity tests run")
    tz=pa.z_rows(ty); iz=pa.z_rows(iy)
    signed=pa.z_vector((tz*pd.to_numeric(prog.direction).to_numpy()[:,None]).mean(axis=0))
    iscore=pa.z_vector(iz.mean(axis=0))
    def matrix_tab(v,ids,key):
        d=pd.DataFrame(v,columns=meta.gsm.tolist());d.insert(0,key,ids);return d
    tsv(matrix_tab(ty,genes,"gene_symbol"),b/"target_collapsed_expression.tsv")
    tsv(matrix_tab(iy,refs,"entrez_id"),b/"IFN_collapsed_expression.tsv")
    tsv(matrix_tab(tz,genes,"gene_symbol"),b/"target_gene_zscores.tsv")
    tsv(matrix_tab(iz,refs,"entrez_id"),b/"IFN_gene_zscores.tsv")
    d=meta.copy();d["severity"]=d.char_severity.eq("flu_svre").astype(int);d["severe"]=d.severity
    d["age_per10"]=d["age_years"]/10
    d["male"]=d.char_sex.eq("m").astype(int)
    d["IFN_score"]=iscore;d["FROZEN170_score"]=signed
    for g in sorted(st):d["gene_"+g]=tz[genes.index(g)]
    tsv(d,b/"mixed_influenza_patient_scores.tsv")
    cc=d[d.age_per10.notna()].copy()
    core=["severe","age_per10","male"]; adj=[*core,"IFN_score"]
    adult=cc[cc.age_years.gt(18)].copy()
    log(f"SOURCE_AGE_CRITERION_SENSITIVITY_N={len(adult)}; severe={int(adult.severe.sum())}")
    models=pd.DataFrame([pa.model("FROZEN170_score",name,ds,features,"severe") for name,ds,features in [("unadjusted",d,["severe"]),("demographic_adjusted",cc,core),("PRIMARY_adjusted",cc,adj),("source_age_gt18_sensitivity",adult,adj)]])
    tsv(models,b/"mixed_severity_score_models.tsv")
    records=[]
    for g in sorted(STRICT):
        if g in st:
            for name,ds,feats in [("unadjusted",d,["severe"]),("PRIMARY_adjusted",cc,adj)]:
                row=pa.model("gene_"+g,name,ds,feats,"severe");row["gene_symbol"]=g;records.append(row)
        else:records.append({"gene_symbol":g,"model":"PRIMARY_adjusted","status":"NOT_EVALUABLE","reason":"Unavailable platform feature","p_value":np.nan,"estimate":np.nan,"ci95_low":np.nan,"ci95_high":np.nan,"robust_se":np.nan})
    results=pd.DataFrame(records);tsv(results,b/"Strict10_all_models.tsv")
    sg=results[results.model.eq("PRIMARY_adjusted")].copy().reset_index(drop=True)
    req(len(sg)==10 and sg.gene_symbol.is_unique,"Strict10 family mismatch")
    ok=sg.status.eq("PASS")&np.isfinite(pd.to_numeric(sg.p_value,errors="coerce"))
    sg["BH_q"]=np.where(ok,pa.adjust_bh(sg.p_value.where(ok,1.0).to_numpy(float)),np.nan)
    sg["BH_family_n"]=10;sg["FDR05"]=np.where(ok,np.where(sg.BH_q<.05,"YES","NO"),"NOT_EVALUABLE")
    tsv(sg,b/"Strict10_PRIMARY_BH10.tsv")
    prev=read(source/"Strict10_PRIMARY_BH10.tsv",False)
    cmp=prev[["gene_symbol","estimate","BH_q"]].merge(sg[["gene_symbol","estimate","BH_q","status"]],on="gene_symbol",how="left",suffixes=("_P1A","_P1B_mixed"))
    cmp["same_direction"]=np.where(cmp.status.eq("PASS"),np.sign(cmp.estimate_P1A)==np.sign(cmp.estimate_P1B_mixed),False)
    tsv(cmp,b/"Strict10_descriptive_cross_cohort_comparison.tsv")
    log("\n=== P1-B COMPLEMENTARY MIXED-INFLUENZA SEVERITY MODELS ===")
    log(models[["model","n","n_severe","estimate","ci95_low","ci95_high","p_value","status"]].to_string(index=False,float_format=lambda x:f"{x:.5g}"))
    log("\n=== P1-B STRICT10 PRIMARY BH10 ===")
    show=[c for c in ["gene_symbol","estimate","ci95_low","ci95_high","p_value","BH_q","FDR05","status"] if c in sg]
    log(sg[show].to_string(index=False,float_format=lambda x:f"{x:.5g}"))
    log(f"STRICT10_DIRECTION_AGREEMENT_DESCRIPTIVE={int(cmp.same_direction.sum())}/{int(cmp.status.eq('PASS').sum())}")
    mr=models[models.model.eq("PRIMARY_adjusted")].iloc[0]
    verdict="SUPPORTIVE_COMPLEMENTARY" if mr.status=="PASS" and mr.estimate>0 and mr.p_value<.05 else ("NOT_SIGNIFICANT_OR_OPPOSITE" if mr.status=="PASS" else "LIMITED")
    log(f"P1-B_PRIMARY={verdict}; mixed influenza, not exact IAV or ventilation replication")
    log("P1-B_G3=COMPLETE_REVIEW_REQUIRED; G4=NOT_RUN")
    return 0

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,required=True);ap.add_argument("--batch",type=Path,required=True)
    ap.add_argument("--approve-mixed-validation",action="store_true")
    args=ap.parse_args()
    if not args.approve_mixed_validation:ap.error("--approve-mixed-validation required following explicit scope approval")
    root=args.root.resolve(strict=True);batch=(root/args.batch).resolve(strict=True)
    verify(batch,"BATCH_SHA256.txt")
    out=root/"results/p1_additional_evidence/P1B_validation_P1C_qualification"/("BATCH_"+dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ"))
    out.mkdir(parents=True,exist_ok=False)
    report=out/"P1B_P1C_batch_report.txt"
    rc=0
    with report.open("w",encoding="utf-8") as f:
        def log(s):print(s,flush=True);print(s,file=f,flush=True)
        log("=== P1-B VALIDATION / P1-C QUALIFICATION v1.1 ===");log("OUT="+str(out))
        try:audit_c(root,batch,out,log)
        except (OSError,ValueError,KeyError,pd.errors.ParserError) as e:log("P1-C=HOLD "+str(e))
        try:rc=run_b(root,batch,out,log)
        except (OSError,ValueError,KeyError,EOFError,subprocess.SubprocessError,pd.errors.ParserError,zipfile.BadZipFile) as e:
            log("P1-B=HOLD "+type(e).__name__+": "+str(e));rc=2
        log("REPORT="+str(report))
    seal(out,"BATCH_SHA256.txt")
    return rc
if __name__=="__main__":
    sys.exit(main())
