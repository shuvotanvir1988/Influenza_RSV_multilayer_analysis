from pathlib import Path
import csv,gzip,hashlib,json,re,shutil,collections,sys,datetime,math,zipfile
import openpyxl
SRC=Path(sys.argv[1]); OUT=Path(sys.argv[2]); SPEC=Path(sys.argv[3])
for d in (OUT/'Tables',OUT/'Supplementary_Data',OUT/'Provenance',SPEC): d.mkdir(parents=True,exist_ok=True)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
 f=gzip.open(p,'rt',encoding='utf-8-sig',newline='') if p.suffix=='.gz' else p.open(encoding='utf-8-sig',newline='')
 with f: return list(csv.reader(f,delimiter='\t'))
def dicts(p):
 a=read(p);return [dict(zip(a[0],r)) for r in a[1:]]
def write(p,rows):
 p.parent.mkdir(parents=True,exist_ok=True)
 with p.open('w',newline='',encoding='utf-8') as f: csv.writer(f,delimiter='\t',lineterminator='\n').writerows(rows)
selection=json.loads((SRC/'SOURCE_SELECTION.json').read_text())
receipts=dicts(SRC/'COLLECTION_RECEIPT.tsv')
assert len(receipts)==len(selection['sources'])==161
assert len({r['archive_member'] for r in receipts})==161
sel={(x['group'],x['path']):x for x in selection['sources']}
for r in receipts:
 p=SRC/r['archive_member']; assert p.is_file() and p.stat().st_size==int(r['bytes'])==int(r['expected_bytes']) and sha(p)==r['sha256'] and r['status']=='PASS',p
 s=sel[(r['group'],r['path'])]
 if p.suffix=='.xlsx':
  assert len(openpyxl.load_workbook(p,read_only=True).sheetnames)==int(r['rows_or_sheets']),p
 else:
  a=read(p); assert len(a)-1==int(r['rows_or_sheets']),p
  if s.get('schema'): assert a[0]==json.loads(s['schema']),p
 if r['integrity']=='CANONICAL_MANIFEST_MATCH':
  assert any(r['sha256'] in (SRC/'Canonical_Manifests'/m).read_text(errors='replace') for m in r['manifest_paths'].split(';')),p
print('161 receipt bytes, sizes, schemas and 135 canonical manifest records verified',flush=True)
sources={Path(r['path']).name:r for r in receipts if r['role']=='scientific'}
assert len(sources)==144
def data(n): return dicts(SRC/sources[n]['archive_member'])
reg=data('FINAL_FROZEN170_INTEGRATED_REGISTRY.tsv'); assert len(reg)==170
assert collections.Counter(x['architecture_class'] for x in reg)=={'Shared core':130,'Influenza-amplified':37,'RSV-amplified':3}
assert sum(x['IFN224_member']=='False' for x in reg)==123
assert sum(x['IFN224_member']=='False' and x['common_background_eligible']=='True' for x in reg)==118
assert sum(x['strict_priority_candidate']=='True' for x in reg)==10 and sum(x['conditional_candidate']=='True' for x in reg)==12
assert all(x['independent_IFN_conditional_replication']=='False' and x['causal_functional_validation']=='False' for x in reg)
m3=data('M3_ARCHITECTURE_FUNCTIONAL_ENRICHMENT.tsv');m6=data('M6_DEGREE_MATCHED_REGULATORY_ENRICHMENT.tsv')
assert len(m3)==81 and sum(x['status']=='TESTED' for x in m3)==63 and not any(x['FDR05']=='True' for x in m3)
assert len(m6)==756 and all(x['status']=='TESTED' and x['FDR05']=='False' for x in m6)
func=data('GENOMEWIDE_FUNCTIONAL_ASSOCIATIONS.tsv'); sig=[x for x in func if float(x['FDR'])<.05]
assert len(func)==18 and len(sig)==6 and all(abs(float(x['spearman_rho']))<.05 and x['contrast']=='rsv6884' for x in sig)
tf=data('REGULATORY42_MEMBERSHIP.tsv');assert len(tf)==42 and sum(x['frozen37']=='True' for x in tf)==37 and sum(x['pathogen_biased13']=='True' for x in tf)==13 and sum(x['frozen37']==x['pathogen_biased13']=='True' for x in tf)==8
assert len(data('M6_REGULON_PAIRWISE_OVERLAP.tsv'))==861
rna={x['model']:x for x in data('HISTORICAL_MODEL_SENSITIVITY.tsv') if x['class']=='ALL_170'}
assert int(rna['M1_age']['direction_concordant'])==59 and int(rna['M3_full']['direction_concordant'])==39
assert abs(float(rna['M1_age']['spearman_rho'])-.281246)<1e-5 and abs(float(rna['M3_full']['spearman_rho'])+.082332)<1e-5
print('Central scientific acceptance PASS',flush=True)
# explicit worksheet selection (all collected current sources preserved in exact byte form)
groups={
'S1': [('Study_design','FIGURE1_SOURCE_DATA'),('Gene_construction','gene_level_construction_summary'),('Harmonization','cross_platform_harmonization_summary'),('Probe_collapse','probe_collapsing_inventory'),('Probe_agreement','probe_strategy_agreement'),('QC_summary','postcollapse_qc_summary'),('PCA_GPL6884','GPL6884_PCA_source'),('PCA_GPL10558','GPL10558_PCA_source')],
'S2': [('Primary_DE','primary_DE_summary'),('Model_diagnostics','primary_DE_diagnostic_summary'),('Eligibility','DE_eligibility_summary'),('Sensitivity_summary','panelD_global_sensitivity_summary')],
'S3': [('Frozen170','FIGURE2_FROZEN170_PLOTTING_DATA'),('Derivation','FigureS3_derivation_source'),('Frozen37','panelD_frozen37_influenza_amplification'),('Primary52','PRIMARY_52_STRICT_COMPARISONS'),('Descriptive208','ALL_208_DESCRIPTIVE_COMPARISONS'),('Benchmark_sensitivity','BENCHMARKING_SENSITIVITY_COMPARISON'),('Prior_reporting170','FROZEN170_PRIOR_REPORTING_REGISTRY'),('Reference_membership','REFERENCE_MEMBERSHIP_SUMMARY')],
'S4': [('Hallmark_display','FIGURE3C_HALLMARK_DATA'),('Leading_edge_display','FIGURE3D_LEADING_EDGE_DATA'),('Extended_leading_edge','panelC_recurrent_leading_edge_genes'),('Theme_robustness','panelD_theme_robustness')],
'S5': [('IFN_membership170','FROZEN170_IFN_GENE_LEVEL_REGISTRY'),('Reference_structure','IFN_REFERENCE_STRUCTURE'),('Reference_sensitivity','IFN_MEMBERSHIP_SENSITIVITY'),('Platform_sensitivity','PLATFORM_REFERENCE_SENSITIVITY'),('Membership_robustness','IFN_MEMBERSHIP_ROBUSTNESS_AUDIT'),('Joint_retention170','JOINT_ARCHITECTURE_RETENTION'),('Mapping_sensitivity','MAPPING_SENSITIVITY_SUMMARY'),('IFN_sensitivity','IFN_SENSITIVITY_SUMMARY'),('Self_exclusion_summary','SELF_EXCLUSION_SUMMARY'),('LOSO_summary','ARCHITECTURE_STABILITY_SUMMARY'),('Candidates12','FIGURE4C_ROBUST_CANDIDATES'),('Focused_evidence','FIGURE4D_COMPLETE_FOCUSED_EVIDENCE')],
'S6': [('MCP_cell_effects','FIGURE5A_COMPLETE_CELLULAR_EVIDENCE'),('MCP_groups','MCPcounter_group_summaries'),('MCP_cross_platform','MCPcounter_crossplatform_replication'),('Adjusted_domains','domain_MCPcounter_associations_adjusted'),('Covariate_retention','COVARIATE_RETENTION_SUMMARY'),('Architecture_marker_overlap','FROZEN170_MCP_MARKER_OVERLAP'),('IFN_marker_overlap','IFN220_MCP_MARKER_OVERLAP')],
'S7': [('Activity42','FIGURE5C_COMPLETE42_ACTIVITY_DATA'),('Membership42','REGULATORY42_MEMBERSHIP'),('Regulon_overlap','M6_REGULON_PAIRWISE_OVERLAP'),('Frozen37','REGULATORY_HIGH_CONFIDENCE_DRIVERS_v1.0'),('Pathogen_biased13','REGULATORY_HIGH_CONFIDENCE_PATHOGEN_BIASED_DRIVERS_v1.0'),('Single_cell_summary','GSE283746_frozen37_celltype_validation_summary'),('Protein_summary','FROZEN37_regulatory_program_summary'),('Historical_RSV_bulk','GSE155925_frozen37_validation_summary')],
'S8': [('External16','FIGURE6B_ALL16_CONTEXT_SUMMARY'),('Contrast_registry','VALIDATION_CONTRAST_REGISTRY'),('Model_audit','VALIDATION_MODEL_AUDIT'),('Expression_scale','EXPRESSION_SCALE_AUDIT'),('Longitudinal_coverage','LONGITUDINAL_TIME_COVERAGE'),('RSV_four_models','HISTORICAL_MODEL_SENSITIVITY'),('RSV_reconciliation','RNA_SEQ_NUMERICAL_RECONCILIATION'),('Seasonal_summary','SIG_four_season_frozen170_seasonal_summary'),('Seasonal_correlations','SIG_four_season_frozen170_effect_correlation'),('Strict10_external','STRICT10_EXTERNAL_VALIDATION')],
'S9': [('Genomewide_associations','GENOMEWIDE_FUNCTIONAL_ASSOCIATIONS'),('Endpoint_registry','FUNCTIONAL_ENDPOINT_REGISTRY'),('Architecture_matched','M3_ARCHITECTURE_FUNCTIONAL_ENRICHMENT'),('Regulon_matched','M6_DEGREE_MATCHED_REGULATORY_ENRICHMENT'),('Measured_background','MEASURED_BACKGROUND_AUDIT'),('Architecture_IFN_exclusion','M3_IFN_EXCLUSION_SENSITIVITY'),('Regulon_IFN_exclusion','M6_IFN_EXCLUSION_SENSITIVITY'),('Historical_direction_aware','CRISPR_FROZEN170_DIRECTION_AWARE_CLASSIFICATION'),('Historical_rank_family_FDR','CRISPR_RANK_ENRICHMENT_FAMILY_FDR'),('Historical_cross_screen','RSV_GENOMEWIDE_CROSS_SCREEN_CONCORDANCE')],
'S10': [('Protein_coverage','FIGURE7A_PROTEOMIC_COVERAGE'),('Protein_gene84','Influenza-P01_frozen84_gene_level_validation'),('Protein_assays','Influenza-P01_frozen84_assay_level_validation'),('Protein_summary','Influenza-P01_frozen84_validation_summary'),('Cellular_summary','GSE283746_frozen170_celltype_validation_summary'),('Cellular_gene_evidence','GSE283746_frozen170_celltype_validation_master'),('Regulator_cellular','GSE283746_frozen37_celltype_validation_master'),('Regulator_protein','FROZEN37_regulatory_program_validation')],
'S11': [('Integrated170','FINAL_FROZEN170_INTEGRATED_REGISTRY'),('Candidates12','FINAL_INTEGRATED_CANDIDATES'),('Strict10','FIGURE8C_STRICT_CANDIDATE_EVIDENCE'),('Molecular_matrix','FIGURE8A_MOLECULAR_EVIDENCE_MATRIX'),('Cross_season_stability','FIGURE8B_CROSSSEASON_STABILITY'),('Historical_CRISPR_signals','FIGURE8D_CRISPR_SIGNAL_COUNTS'),('Claim_registry','FINAL_MANUSCRIPT_CLAIM_REGISTRY'),('RNAseq_model_authority','FINAL_RNASEQ_MODEL_AUTHORITY')],
'S12': [('Dallas_nested_CV','NESTED_CV_MEAN_PERFORMANCE'),('London_external','LONDON_EXTERNAL_PERFORMANCE'),('AUROC_bootstrap','PAIRED_AUROC_BOOTSTRAP'),('Biological_sensitivity','BIOLOGICAL_SENSITIVITY_SUMMARY'),('Paired_sensitivity_CI','NN_Paired_Biological_Sensitivity_CI'),('Random_controls','MATCHED_RANDOM_MODEL_PERFORMANCE'),('Published_signatures','PUBLISHED_SIGNATURE_PERFORMANCE'),('Pathway_attribution','INTEGRATED_GRADIENTS_SUMMARY'),('Locked_weights','LOCKED_MLP_EDGE_WEIGHTS'),('Locked_nodes','LOCKED_MLP_NODE_ATTRIBUTION'),('Feature_order','FEATURE_ORDER_VERIFICATION'),('Limitations','FINAL_NN_LIMITATION_REGISTRY'),('Claim_registry','NN_FINAL_SCIENTIFIC_CLAIM_REGISTRY')]
}
notes={
'S1':'Public cohort metadata and discovery feature construction; original sample eligibility and QC are retained. Fields from earlier public-cohort workbooks are historical metadata.',
'S2':'Frozen differential-expression contrasts and sensitivity analyses; full three gene-level robustness tables are in Supplementary_Data/S2.',
'S3':'Architecture membership (130 shared, 37 IAV-amplified, 3 RSV-amplified) is unchanged. Published signature benchmarking includes same-cohort comparisons and does not establish novelty or independent replication.',
'S4':'Frozen GSEA NES, FDR and leading-edge evidence. Complete contrast-level Hallmark and Reactome tables are in Supplementary_Data/S4. The displayed pathways are a subset; recurrence is not causality.',
'S5':'IFN224 is a membership reference; IFN220 is a conditioning score reference. Outside IFN224 is not biological IFN independence. 123 outside IFN224, 118 strict common-background mapped; 12 conditional and 10 strict candidates. Leave-one-out ranges are not confidence intervals.',
'S6':'MCP-counter estimates relative abundance scores, not measured cell fractions. Model coefficients and primary/adjusted retention are model-specific. Historical composition models are distinct from IFN220 conditioning.',
'S7':'37 and 13 regulator sets overlap by 8 (42 unique); inferred TF activity is not causal activation. Matched regulon enrichment is in S9; no degree-matched test significant. Historical bulk RSV summary is not confirmatory and must be interpreted with S8 model sensitivity.',
'S8':'Original infection-associated effect comparisons, not independent IFN-conditional replication. GSE157240 remains exploratory because expression-scale qualification is unresolved. GSE155925 historical age model is reproduced; fully adjusted model does not support the correlation.',
'S9':'6/18 weak genome-wide correlations, all RSV GPL6884. New 0/63 architecture tests and 0/756 matched regulon tests significant (FDR < 0.05). Untested records retained. Historical rank/threshold classifications do not establish causal dependency.',
'S10':'84/170 measured in influenza plasma; 54/84 directionally concordant. RNA and plasma protein measure different compartments. RSV single-cell concordance is cross-model evidence, not independent IFN-conditional or causal validation. Historical localization analyses are distinct.',
'S11':'Current integrated registry and strict conditional candidates govern manuscript claims. TIMD4 is a conditional priority candidate, not independently significantly replicated. Historical prioritization and convergence analyses retained as descriptive support for supplementary figures; not the current strict candidate definition.',
'S12':'Dallas nested CV and London external testing distinguish predictive performance from mechanism. No nonlinear superiority, biological IFN independence, causal regulatory mechanism, or independence of published signature benchmarks established. Locked weights are model parameters; attributions are predictive not biological effects.'
}
# historic workbook disjoint selected sheets for still relevant figure support.
oldmap={
1:('S1',{'Discovery_Cohort':'Discovery_cohort','GSE155925_Eligibility':'RSV_RNAseq_cohort','SIG_Cohort':'Seasonal_cohort','GSE283746_Cohort':'Single_cell_cohort'}),
2:('S3',{}),3:('S4',{'Domain_Summary':'Hist_domain_summary','Antiviral_Programs':'Hist_antiviral_programs'}),
4:('S6',{'Pathway_Adjustment':'Hist_pathway_adjustment','Gene_Adjustment':'Hist_gene_adjustment','Signature_Adjustment':'Hist_signature_adjustment'}),
5:('S7',{}),6:('S8',{}),7:('S10',{'scRNA_ISG_State':'Hist_ISG_state'}),
8:('S9',{'Pathways':'Hist_pathways','Domains':'Hist_domains'}),
9:('S10',{'Assay_Mapping':'Hist_assay_mapping','Domain_Validation':'Hist_domain_validation'}),
10:('S11',{}),11:('S11',{'Summary':'Hist_priority_summary','Sensitivity_Corr':'Hist_priority_sensitivity'}),
12:('S11',{'Statistical_Tests':'Hist_convergence_tests','Class_Summary':'Hist_convergence_classes'}),
13:('S10',{'Architecture_Localization':'Hist_localization','Detection_Robustness':'Hist_detection_robustness','Priority5_Effects':'Hist_priority5_effects','Bridge5_Effects':'Hist_bridge5_effects'})
}
missing={'NA','N/A','NaN','nan','N/E','Inf','-Inf','inf','-inf','NULL','None'}
num=re.compile(r'^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$')
def typed(a):
 assert a and len(set(a[0]))==len(a[0]),a[0]
 assert all(len(r)==len(a[0]) for r in a),a[0]
 out=[a[0]]
 rules=[]
 for i,h in enumerate(a[0]):
  vs=[r[i] for r in a[1:] if r[i] and r[i] not in missing]
  # ID-like columns must remain text even when numeric. Numeric count columns with '_n' etc remain numeric.
  identifier=bool(re.search(r'(^|_)(id|entrez|entrezid|accession|symbol|gsm|gse|sample_index|probe|ensembl|gene_id)(_|$)',h,re.I)) and not bool(re.search(r'(^|_)(n|count|counts|fraction|percent|matched|matching|missing|total|eligible)(_|$)',h,re.I))
  numeric=bool(vs) and not identifier and all(num.fullmatch(v) and (not re.match(r'^0\d',v)) and len(v)<100 for v in vs)
  rules.append(numeric)
 for r in a[1:]:
  rr=[]
  for v,n in zip(r,rules):
   if v=='': rr.append(None)
   elif n and num.fullmatch(v):
    f=float(v)
    if math.isfinite(f) and (f!=0 or float(v)==0):
     rr.append(int(v) if re.fullmatch(r'[+-]?\d+',v) and abs(int(v))<10**15 else f)
    else: rr.append(v)
   else: rr.append(v)
  out.append(rr)
 return out
def clean(v):
 if isinstance(v,(datetime.date,datetime.datetime)): return v.isoformat()
 if isinstance(v,float) and not math.isfinite(v):return str(v)
 return v
specs={g:[] for g in groups}; registry=[['table','worksheet','source_path','source_sha256','integrity','rows','columns','role','data_file']]
placed={}
def add(g,tab,matrix,path,hashval,integrity,role,detail):
 assert len(tab)<=31 and tab not in {x['name'] for x in specs[g]}
 # long entries remain exact in TSV; don't allow silent Excel length truncation
 assert all(not isinstance(v,str) or len(v)<=32767 for r in matrix for v in r),(g,tab)
 specs[g].append({'name':tab,'matrix':matrix})
 registry.append([g,tab,path,hashval,integrity,len(matrix)-1,len(matrix[0]),role,detail])
for g,pairs in groups.items():
 for tab,substring in pairs:
  hits=[(n,r) for n,r in sources.items() if substring in n and r['group']==g]
  assert len(hits)==1,(g,substring,hits)
  n,r=hits[0];p=SRC/r['archive_member'];a=read(p)
  dst=f'Supplementary_Data/{g}/{n}'
  add(g,tab,typed(a),r['path'],r['sha256'],r['integrity'],'Current frozen source' if not tab.startswith('Historical') else 'Historical evidence; descriptive',dst)
  placed[n]=tab
# keep every scientific input as exact bytes, including full DE and complete model/null results
for n,r in sources.items():
 dst=OUT/'Supplementary_Data'/r['group']/n; dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(SRC/r['archive_member'],dst)
 assert sha(dst)==r['sha256']
 if n not in placed:
  a=read(dst); registry.append([r['group'],'(data file only)',r['path'],r['sha256'],r['integrity'],len(a)-1,len(a[0]),'Full supporting data',str(dst.relative_to(OUT))])
cross=[['previous_table','prior_worksheet','revised_table','revised_worksheet_or_data','disposition']]
for r in receipts:
 if not r['path'].endswith('.xlsx'): continue
 p=SRC/r['archive_member'];n=int(re.search(r'_S(\d+)',p.name).group(1));g,keep=oldmap[n]
 w=openpyxl.load_workbook(p,read_only=True,data_only=True)
 for s in w:
  if s.title in ('README','Column_Index'):
   cross.append([n,s.title,g,'Revised README / source registry','Replaced documentation']);continue
  dest=g
  if n==2 and s.title=='DE_Robustness':dest='S2'
  if n==7 and s.title.startswith('GSE155925'):dest='S8'
  if n==5 and s.title=='SingleCell_Validation':dest='S10'
  # Prioritization, convergence and localization support retained as separate historical detail.
  if s.title in keep or n in (11,12,13) or (n==8 and s.title in ('Gene_Evidence','Functional_Class')) or (n==10 and s.title in ('Integrated170','Selected_Genes','Architecture_Summary')):
   a=[[clean(v) for v in row] for row in s.values]
   while a and all(v is None for v in a[-1]):a.pop()
   width=max(len(row) for row in a);a=[row+[None]*(width-len(row)) for row in a]
   f=OUT/'Supplementary_Data'/dest/'Historical'/f'OldS{n}_{s.title}.tsv'
   write(f,a)
   if s.title in keep: add(dest,keep[s.title],a,r['path']+'#'+s.title,r['sha256'],'SOURCE_WORKBOOK_CANONICAL_MATCH','Historical supporting worksheet; earlier definitions (cohort metadata if S1)',str(f.relative_to(OUT)))
   else: registry.append([dest,'(data file only)',r['path']+'#'+s.title,r['sha256'],'SOURCE_WORKBOOK_CANONICAL_MATCH',len(a)-1,width,'Historical support; not authority for revised claims',str(f.relative_to(OUT))])
   cross.append([n,s.title,dest,keep.get(s.title,str(f.relative_to(OUT))),'Retained historical; descriptive' if n!=1 else 'Retained cohort metadata'])
  else: cross.append([n,s.title,dest,'See current source register for revised table','Superseded or consolidated in current evidence; prior workbook remains unchanged'])
write(OUT/'Provenance'/'SOURCE_TO_TABLE_REGISTRY.tsv',registry)
write(OUT/'Provenance'/'OLD_TO_REVISED_TABLE_CROSSWALK.tsv',cross)
for f in ['COLLECTION_RECEIPT.tsv','SOURCE_SELECTION.json','FINAL_SUMMARY.json']: shutil.copyfile(SRC/f,OUT/'Provenance'/f)
for g,sheets in specs.items():
 # first worksheet gives a concise interpretation boundary and exact destination for all data
 rows=[['Field','Value','Source / note'],['Table',g+' — '+selection['groups'][g],'Revised manuscript review'],['Interpretation',notes[g],'No scientific recomputation'],['Missing data','Blank / NA / N/E retained as supplied; not zero.','See exact TSV in Supplementary_Data.'],['Statistical values','Numeric values retained at source precision subject to Excel numeric precision.','FDR fields follow the frozen hypothesis families.'],['Historical material','Hist_* and Historical_* are previous definitions, not new confirmatory analyses.','See provenance crosswalk.'],['Worksheet / data file','Rows × columns','Source file / interpretation']]
 for rec in registry[1:]:
  if rec[0]==g:rows.append([rec[1] if rec[1]!='(data file only)' else Path(rec[-1]).name,f'{rec[5]} × {rec[6]}',rec[-1]+' | '+rec[7]])
 sheets.insert(0,{'name':'README','matrix':rows})
 fn=f'Supplementary_Table_{g}_Revised_v2.0.xlsx'
 (SPEC/f'{g}.json').write_text(json.dumps({'filename':fn,'sheets':sheets},ensure_ascii=False,allow_nan=False))
print('Prepared',sum(len(x) for x in specs.values()),'worksheets; historical crosswalk',len(cross)-1,flush=True)
(OUT/'Provenance'/'SCIENTIFIC_ACCEPTANCE.json').write_text(json.dumps({'source_receipts_verified':161,'canonical_manifest_matches':135,'inventory_size_schema_only':26,'frozen_architecture':{'Shared core':130,'Influenza-amplified':37,'RSV-amplified':3},'outside_IFN224':123,'strict_outside_IFN224':118,'conditional_candidates':12,'strict_candidates':10,'M3_tested':63,'M3_FDR05':0,'M6_tested':756,'M6_FDR05':0,'functional_associations':18,'functional_FDR05':6,'regulators':42,'regulon_pairs':861,'RSV_age_model_concordant':59,'RSV_full_model_concordant':39,'scientific_models_recomputed':0,'source_files_modified':0,'github_synchronized':False},indent=2)+'\n')
