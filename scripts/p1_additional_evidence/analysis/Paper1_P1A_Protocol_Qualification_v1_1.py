#!/usr/bin/env python3
"""P1-A: finalize IFN reference eligibility and write an outcome-blind protocol candidate."""
import argparse, csv, datetime as dt, gzip, hashlib, re, sys
from pathlib import Path
import pandas as pd

ARCH="results/figure2_influenza_centered/frozen_submission_v5/tables/Figure2C_v8_replicated_170_gene_architecture.tsv"
ANNOT="data/interim/DS001_GSE38900/annotation/GPL10558_annotation_clean.tsv"
STRICT="logs/session44/B2-C-FREEZE/BLOCK2C_FINAL_FREEZE_v1.0/evidence/B2-C-III/STRICT10_EXTERNAL_VALIDATION.tsv"
IFNDIR="logs/session44/B2-A-FREEZE/BLOCK2A_FINAL_FREEZE_v1.0/accepted_evidence/B2-A-06B-R02"
REG="runtime_test_logs/NN-04E-02A/PUBLISHED_DATASET_ACCESSION_REGISTRY.tsv"
HASHES={
 ARCH:"bb9ed8d81d086ed4373dee1b1169efe8f2a727cfa95e34bda938cd4800e21297",
 ANNOT:"4883c14626a1c76144f21585d001f20c4ba2eac1b82f8689f78d18316565256c",
 STRICT:"1495ef6d92dc9a623a49ad693cbecacb4bb6eb9a952f76e5fda9601482fb5b5f",
 IFNDIR+"/IFN220_FEATURE_STANDARDIZATION_AUDIT.tsv":"3172e3d9ae5f93cb5aaea15700dd23438d41b1f50835a33619f554549da16d5c",
 IFNDIR+"/IFN220_RECONSTRUCTION_CONCORDANCE.tsv":"39e6854df4cea9afbc31775a6738021d1ca7de55b764f3afc4704e29f6a61bf1",
 REG:"1e36a9b89c3317a1c1ca0fa531d922312609e6a29e0a00dc89d440a101c5468c",
}
MATRIX_SHA="6759320c70efdd0dc03a101e93f6c841ccdc0b661b2877d4e3a747fb58b5f33e"
# NCBI Gene: human CCR2 GeneID 1231 discontinued 2009-03-27; replaced by 729230.
# https://www.ncbi.nlm.nih.gov/gene/1231 ; https://www.ncbi.nlm.nih.gov/gene/729230
GENE_ID_REPLACEMENTS={"1231":"729230"}
STRICT_GENES=set("EIF2AK2 HERC6 MX1 PARP12 PRIC285 SAMD9L TIMD4 TRIM25 USP18 XAF1".split())

def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1048576),b""): h.update(b)
    return h.hexdigest()

def read(p):
    return pd.read_csv(p,sep="\t",dtype=str,keep_default_na=False)

def stable_id(x):
    x=str(x).strip()
    raw=str(int(x.split(".")[0])) if re.fullmatch(r"[1-9]\d*(?:\.0+)?",x) else ""
    return GENE_ID_REPLACEMENTS.get(raw,raw)

def matrix_ids(p):
    in_table=False; done=False; rows=[]; head=None
    with gzip.open(p,"rt",encoding="utf-8-sig",newline="") as f:
        for line in f:
            if line.rstrip("\r\n")=="!series_matrix_table_begin":
                in_table=True
                head=next(csv.reader([next(f)],delimiter="\t"))
                continue
            if not in_table: continue
            if line.rstrip("\r\n")=="!series_matrix_table_end":
                done=True; break
            rows.append(line.partition("\t")[0].strip('"\r\n'))
    if not done or not head or head[0]!="ID_REF" or len(rows)!=18974 or len(set(rows))!=len(rows):
        raise ValueError("Unexpected matrix probe identifiers")
    return head[1:],set(rows)

def require(ok,msg):
    if not ok: raise ValueError(msg)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",required=True,type=Path)
    ap.add_argument("--preflight",required=True,type=Path)
    ap.add_argument("--qualification",required=True,type=Path)
    args=ap.parse_args()
    root=args.root.resolve(strict=True)
    pf=(root/args.preflight).resolve(strict=True)
    qf=(root/args.qualification).resolve(strict=True)
    stamp=dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ")
    out=root/"results/p1_additional_evidence/protocol_qualification"/("P1A_"+stamp)
    out.mkdir(parents=True,exist_ok=False)
    report=out/"P1A_protocol_qualification_report.txt"
    with report.open("w",encoding="utf-8") as f:
        def log(s):
            print(s,flush=True); print(s,file=f,flush=True)
        try:
            log("=== P1-A PROTOCOL QUALIFICATION v1.1 ===")
            log("OUT="+str(out))
            for name,expected in HASHES.items(): require(sha(root/name)==expected,"Checksum conflict: "+name)
            matrix=pf/"GSE111368_series_matrix.txt.gz"
            require(sha(matrix)==MATRIX_SHA,"Matrix checksum differs")
            log("CANONICAL_INPUT_HASHES=PASS")
            meta=read(pf/"sample_metadata_raw.tsv")
            header,probes=matrix_ids(matrix)
            require(header==meta.gsm.tolist(),"Matrix metadata order mismatch")
            iav=meta[meta.char_timepoint.eq("T1")&meta.char_flu_type.isin(["A","H1N1","H3N2"])].copy()
            require(len(iav)==97 and iav.char_subject_id.nunique()==97 and iav.char_t1severity.value_counts().to_dict()=={"1":40,"2":30,"3":27},"IAV metadata differs")
            fields=["gsm","char_subject_id","char_flu_type","char_t1severity","char_age","char_sex","char_day_of_illness","char_bacterial_status"]
            require(iav[fields].reset_index(drop=True).equals(read(qf/"IAV_T1_metadata_candidate.tsv")[fields]),"Prior IAV metadata candidate mismatch")
            require(pd.to_numeric(iav.char_age,errors="coerce").notna().all() and pd.to_numeric(iav.char_day_of_illness,errors="coerce").gt(0).all() and set(iav.char_sex)=={"Male","Female"},"Missing or invalid fixed covariates")
            known=iav.char_bacterial_status.isin(["Yes","No"])
            require(int(known.sum())==63 and int((known & iav.char_t1severity.eq("3")).sum())==19,"Unexpected complete-case subgroup")
            iav[fields].to_csv(out/"IAV97_metadata.tsv",sep="\t",index=False)
            log("IAV_COHORT=97; severity_3=27; severity_1_2=70; bacterial_complete=63; complete_case_severe=19")
            a=read(root/ARCH)
            target=set(a.gene_symbol)
            require(len(a)==len(target)==170,"Frozen program cardinality mismatch")
            strict=read(root/STRICT)
            strict=strict[strict.strict_priority_candidate.str.lower().isin(["true","1","1.0","yes"])]
            sx=strict[["frozen_gene_symbol","current_gene_symbol","current_entrez_id"]].drop_duplicates()
            require(len(sx)==10 and set(sx.frozen_gene_symbol)==STRICT_GENES and STRICT_GENES.issubset(target),"Strict10 membership mismatch")
            pmap=read(qf/"frozen170_unambiguous_probe_map.tsv")
            require(set(pmap.gene)==target and set(pmap.probe).issubset(probes) and not pmap.probe.duplicated().any(),"Prior target coverage mismatch")
            ann=read(root/ANNOT)[["probe_id","gene_symbol","entrez_gene_id"]].copy()
            ann.columns=["probe","gene","entrez"]
            ann=ann.apply(lambda x:x.str.strip())
            raw_ccr2=ann.loc[ann.gene.eq("CCR2"),["probe","gene","entrez"]].copy()
            raw_ccr2["canonical_entrez"]=raw_ccr2.entrez.map(stable_id)
            raw_ccr2.to_csv(out/"CCR2_NCBI_GeneID_history_audit.tsv",sep="\t",index=False)
            log("GENE_ID_HISTORY=CCR2: 1231 discontinued 2009-03-27, replaced by 729230 (NCBI Gene https://www.ncbi.nlm.nih.gov/gene/1231)")
            log("CCR2_RAW_ANNOTATION_IDS="+str(sorted(set(raw_ccr2.entrez))))
            ann["entrez"]=ann.entrez.map(stable_id)
            # Use single-valued stable IDs from exact frozen symbols on the full platform;
            # never infer aliases from normalized expression or severity.
            target_ids={}
            for gene in sorted(target):
                ids=set(ann.loc[ann.gene.eq(gene),"entrez"])-{""}
                if len(ids)==1: target_ids[gene]=next(iter(ids))
                else: log(f"TARGET_ID_UNRESOLVED {gene}: {sorted(ids)}")
            require(len(target_ids)==170 and len(set(target_ids.values()))==170,"Frozen program stable ID resolution is incomplete or non-unique")
            for r in sx.itertuples(index=False):
                require(target_ids[r.frozen_gene_symbol]==stable_id(r.current_entrez_id),"Strict10 current Entrez mismatch: "+r.frozen_gene_symbol)
            # Recheck every frozen target probe against exact original annotation;
            # allow no alternate symbol or conflicting nonempty Entrez ID.
            observed=ann[ann.probe.isin(set(pmap.probe))]
            for r in pmap.itertuples(index=False):
                block=observed[observed.probe.eq(r.probe)]
                require(set(block.gene)=={r.gene} and (set(block.entrez)-{""})<={target_ids[r.gene]},"Target probe annotation conflict: "+r.probe)
            target_probe_df=pmap.copy()
            target_probe_df["entrez_id"]=target_probe_df.gene.map(target_ids)
            target_probe_df.to_csv(out/"frozen170_probe_map.tsv",sep="\t",index=False)
            af=a[["gene_symbol","architecture_class","flu_logFC"]].copy()
            af["entrez_id"]=af.gene_symbol.map(target_ids)
            fx=pd.to_numeric(af.flu_logFC,errors="raise")
            require(fx.ne(0).all() and fx.gt(0).sum()==163 and fx.lt(0).sum()==7,"Unexpected frozen score directions")
            af["direction"]=fx.map(lambda x:1 if x>0 else -1)
            af["strict10"]=af.gene_symbol.isin(STRICT_GENES)
            af.to_csv(out/"frozen170_program.tsv",sep="\t",index=False)
            log("TARGET170_STABLE_ID_AND_STRICT10_CROSSCHECK=PASS")
            audit=read(root/IFNDIR/"IFN220_FEATURE_STANDARDIZATION_AUDIT.tsv")
            audit["entrez_id"]=audit.entrez_id.map(stable_id)
            ids_by_platform={}
            for platform in ["GPL10558","GPL6884"]:
                b=audit[audit.platform.eq(platform)]
                require(len(b)==220 and b.entrez_id.nunique()==220 and b.entrez_id.ne("").all(),"IFN220 cardinality mismatch "+platform)
                ids_by_platform[platform]=set(b.entrez_id)
            require(ids_by_platform["GPL10558"]==ids_by_platform["GPL6884"],"Historical reference platform membership disagreement")
            concord=read(root/IFNDIR/"IFN220_RECONSTRUCTION_CONCORDANCE.tsv")
            require(set(concord.status)=={"PASS"} and set(concord.platform)=={"GPL10558","GPL6884"},"Historical reconstruction did not pass")
            ref=audit[audit.platform.eq("GPL10558")][["entrez_id","gene_symbol","probe_id","IFN_ALPHA","IFN_GAMMA"]].copy()
            ref=ref.rename(columns={"probe_id":"historical_probe"})
            # Build robust reference mapping by stable single-valued Entrez ID, then median
            # all unique compatible available probes. Exclude ANY overlapping 170 target ID,
            # approved gene symbol, or probe. Historical reference probe is not forced if
            # another unambiguous same-ID probe is available on the same platform.
            target_symbols={g.casefold() for g in target}
            frozen_ids=set(target_ids.values())
            target_probes=set(pmap.probe)
            ref["overlap"]=ref.entrez_id.isin(frozen_ids)|ref.gene_symbol.str.casefold().isin(target_symbols)|ref.historical_probe.isin(target_probes)
            available=ann[ann.probe.isin(probes)].copy()
            invalid=available.entrez.eq("")|available.gene.str.lower().isin({"","na","nan","n/a","---","unknown","null"})|available.gene.str.contains(r"[|;,/\s]",regex=True)
            bad=set(available.loc[invalid,"probe"])
            good=available[~available.probe.isin(bad)].drop_duplicates()
            multiple_ids=set(good.groupby("probe").entrez.nunique().loc[lambda x:x>1].index)
            multiple_symbols=set(good.groupby("probe").gene.nunique().loc[lambda x:x>1].index)
            good=good[~good.probe.isin(multiple_ids|multiple_symbols|target_probes)]
            good=good[~good.gene.str.casefold().isin(target_symbols)&~good.entrez.isin(frozen_ids)]
            rmap=good[good.entrez.isin(set(ref.loc[~ref.overlap,"entrez_id"]))].copy()
            counts=rmap.groupby("entrez").probe.nunique()
            ref["n_eligible_probes"]=ref.entrez_id.map(counts).fillna(0).astype(int)
            ref["status"]="MEASURABLE"
            ref.loc[ref.n_eligible_probes.eq(0),"status"]="NOT_MEASURABLE"
            ref.loc[ref.overlap,"status"]="EXCLUDED_TARGET_OVERLAP"
            ref.to_csv(out/"IFN220_nonoverlap_eligibility.tsv",sep="\t",index=False)
            rmap.rename(columns={"entrez":"entrez_id"}).to_csv(out/"IFN_nonoverlap_probe_map.tsv",sep="\t",index=False)
            nonoverlap=int((~ref.overlap).sum())
            measurable=int(ref.status.eq("MEASURABLE").sum())
            overlap=int(ref.overlap.sum())
            log(f"IFN220_HISTORICAL_ID_AGREEMENT=PASS; overlap_with_frozen170={overlap}; nonoverlap={nonoverlap}; measurable={measurable}; unavailable={nonoverlap-measurable}")
            log("IFN_OVERLAP_IDS="+",".join(ref.loc[ref.overlap,"entrez_id"]))
            log("IFN_UNMEASURABLE_IDS="+",".join(ref.loc[ref.status.eq("NOT_MEASURABLE"),"entrez_id"]))
            require(not(set(rmap.probe)&target_probes) and not(set(rmap.entrez)&frozen_ids),"Reference and target maps overlap")
            require(nonoverlap>0 and measurable>=50 and measurable/nonoverlap>=0.80,"Non-overlap IFN comparator failed predeclared 80% and 50-gene coverage gate")
            log(f"IFN_COVERAGE={measurable}/{nonoverlap} ({measurable/nonoverlap:.2%}); GATE=PASS")
            reg=read(root/REG)
            rr=reg[reg.accession.eq("GSE111368")]
            require(len(rr)>0 and set(rr.our_project_dataset.str.lower())=={"false"},"Unexpected prior project dataset flag")
            log(f"PRIOR_BENCHMARK_REGISTRY_MATCHES={len(rr)}; our_project_dataset=False; separate adult vs pediatric source cohorts; bounded audit, not proof of no prior exposure")
            protocol=f"""# P1-A clinical association protocol candidate v1.1

Created {stamp}; no expression values or outcome-association statistics examined.

## Fixed scope
GSE111368 adult whole-blood microarray, unique verified IAV T1 patients (n=97; severity 1/2 n=70, severity 3 n=27); exclude healthy, influenza B and repeat visits. No discovery-gene selection. Score direction inherited from frozen IAV-vs-control effect, not from severity. Strict10 membership and original directions are frozen. No prognostic, causal, or diagnostic-performance claim. GSE111368 was identified in published signature benchmark records but marked not a project dataset; separate collection from pediatric GSE38900. Prior text audit is bounded.

## Technical processing and eligibility
Use submitted processed series-matrix numeric values as deposited (already submitted with log2 processing/normalization); do not apply another log transform or renormalization. Inspect only global technical/probe QC before examining severity associations. Use exact frozen target probe mapping and ID-qualified non-overlap IFN map; within sample, median all finite uniquely mapped probes for each gene. No probe selection using outcome, and no imputation. Require all 97 eligible patient columns; every target and retained IFN gene must have at least one finite mapped value in every patient and nonzero variation; if a required gene/patient fails, stop for an outcome-blind amendment rather than silently dropping genes or subjects.

Frozen 170 coverage 170/170 and Strict10 coverage 10/10. Human CCR2 historical Entrez ID 1231 was replaced by 729230 on 2009-03-27 (NCBI Gene https://www.ncbi.nlm.nih.gov/gene/1231 and https://www.ncbi.nlm.nih.gov/gene/729230). Canonicalize only this documented replacement consistently across target and IFN maps; retain original probe IDs and frozen gene membership. Historical IFN220 exact stable-ID membership across platforms; remove any shared target Entrez ID, gene name or probe; remaining {nonoverlap} genes, {measurable} measured by unambiguous same-platform stable-ID probes and {nonoverlap-measurable} unavailable. Gate: >=80% of nonoverlap and >=50 measured; do not replace unavailable IFN members. Use the positive mean-z convention, distinct from reuse of historical sample scores. Reference gene membership/coverage is fixed in the output TSV.

## Score definition
Within fixed 97 IAV patients only, gene-standardize median-collapsed expression using mean and sample SD (ddof=1). For each target gene use sign of frozen IAV-vs-control logFC (163 positive, 7 negative); equal contribution per gene. Composite = average of signed z-scores, then standardize composite to mean 0 and sample SD 1 over the same 97. IFN reference = unweighted average of retained genes' z-scores using the same patient set, then standardize reference composite to SD 1. Both reference and target are calculated once in 97 and reused unchanged in sensitivity subsets. Strict10 endpoints = each gene's z-score, not a newly fitted classifier.

## Statistical design
Primary endpoint: continuous signed 170-gene score; main comparison severity 3 vs 1/2 (binary 1 vs 0). OLS score ~ severe + age/10 + sex (male vs female) + log2(day_of_illness) + IFN_nonoverlap_score; two-sided HC3 robust standard errors and 95% t-based confidence intervals, alpha=0.05. Report unadjusted and demographic/time-adjusted estimates to show adjustment, not competing primary endpoints. Direction is not prespecified because disease-response induction does not imply a severe-vs-mild sign. No data-driven covariate choice.

Sensitivity: replace binary severity with numeric 1/2/3 for ordinal trend, same covariates. For confirmed bacterial status (n=63, 19 severe, 44 nonsevere), fit the same adjusted model in that subset, then add binary bacterial status; compare both estimates to separate sample restriction from covariate adjustment. Unknown and Excluded are not treated as negative. Optional robustness limited to H1N1-only (94) with unchanged score/covariates; no new selection. Report sensitivities even if negative; they do not rescue a null primary endpoint.

Strict10: ten preselected single-gene standardized expression outcomes, same full-cohort adjusted model; report coefficient, HC3 95% CI, raw p and BH q across exactly ten tests. Also report unadjusted and coinfection-complete sensitivity effect estimates where estimable; do not claim independent significance from sensitivity p-values. All ten included, including null results; no reselection or optimization.

For each regression, require full-rank design, residual df >=20, at least 10 per binary comparison group and finite coefficient/SE; check leverage and VIF. If max leverage >=0.95 or any non-intercept VIF >10, the corresponding adjusted model is limited/not reliably estimable; report and do not silently omit covariates. Main coefficient is association conditional on covariates, not evidence of causal independence from IFN, and not a prediction model. Coinfection subset may have selection bias and lower precision.

## Reporting and release
G0/G1 mapping artifacts and this protocol are candidates until reviewed; no G3 execution is authorized by this script. Record actual effect sizes, intervals, n, QC, and material nulls; use only scientifically justified panels. Existing manuscript and freezes remain untouched. A successful qualification is not evidence of clinical association.
"""
            (out/"P1A_statistical_protocol_CANDIDATE_v1.1.md").write_text(protocol,encoding="utf-8")
            log("G0/G1=QUALIFIED_SUBJECT_TO_PROVENANCE_REVIEW; G2=CANDIDATE_READY_NOT_EXECUTED")
            log("G3=NOT_RUN; EXPRESSION_VALUES_INTERPRETED=NO")
            log("PROTOCOL="+str(out/"P1A_statistical_protocol_CANDIDATE_v1.1.md"))
        except (ValueError,KeyError,OSError,pd.errors.ParserError) as exc:
            log("QUALIFICATION=HOLD")
            log(type(exc).__name__+": "+str(exc))
            log("G2=NOT_FROZEN; G3=NOT_RUN")
            return 2
        finally:
            log("REPORT="+str(report))
    files=sorted(p for p in out.iterdir() if p.is_file())
    (out/"CANDIDATE_SHA256.txt").write_text("".join(f"{sha(p)}  {p.name}\n" for p in files),encoding="utf-8")
    return 0
if __name__=="__main__":
    sys.exit(main())
