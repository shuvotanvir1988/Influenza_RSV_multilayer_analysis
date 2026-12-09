"""Apply documentation-only v2.1 changes after prepare.py produces v2.0 matrices."""
from pathlib import Path
import csv, json, sys, hashlib
old,out,spec=map(Path,sys.argv[1:4])
spec.mkdir(parents=True,exist_ok=True)
P=out/'Provenance'
reg=P/'SOURCE_TO_TABLE_REGISTRY.tsv'
with reg.open() as f:
 reader=csv.DictReader(f,delimiter='\t'); cols=reader.fieldnames; records=list(reader)
moves=[('S11','Claim_registry'),('S12','Claim_registry')]
for r in records:
 if (r['table'],r['worksheet']) in moves:
  src=out/r['data_file']; dst=P/'Internal_Claim_Registries'/src.name
  dst.parent.mkdir(exist_ok=True)
  assert hashlib.sha256(src.read_bytes()).hexdigest()==r['source_sha256']
  src.rename(dst); r['data_file']=str(dst.relative_to(out))
  r['worksheet']='(provenance only)'; r['role']='Internal claim authority; not journal-facing'
with reg.open('w') as f:
 w=csv.DictWriter(f,fieldnames=cols,delimiter='\t',lineterminator='\n');w.writeheader();w.writerows(records)
notes={
1:[
 ('Cohort denominators','Discovery: 241 samples across GPL6884 (205) and GPL10558 (36). GSE155925: 64 records, 41 primary-eligible.','Single_cell_cohort: 370 sample-by-cell-type records, representing 36 unique Sample IDs, not 370 independent participants.'),
 ('QC and PCA','QC = quality control; PCA = principal component analysis; PC1/PC2 = first two principal components.','GPL = GEO platform accession; GSM = GEO sample accession; GSE = GEO series accession.'),
 ('Clinical metadata','Age and other clinical fields remain in their original cohort-specific units and definitions.','Do not infer missing age units or recode historical clinical field abbreviations without the originating dataset dictionary.')],
2:[
 ('DE and effect size','DE = differential expression; logFC = log2 fold change; positive values favor the first group in the contrast.','FDR = false discovery rate; BH = Benjamini–Hochberg adjustment.'),
 ('Threshold counts','Absolute logFC thresholds of 0.5 and 1 apply in addition to FDR < 0.05.','Up/down counts are separated by the sign of logFC. Pearson r = linear correlation; Spearman rho = rank correlation.'),
 ('Full primary results','Four full primary DE tables are not included in the supplied source collection.','See Provenance/PRIMARY_DE_AVAILABILITY.md and the local read-only verification/collection script. Three full robustness tables are available in Supplementary_Data/S2.')],
3:[
 ('Mapping modes','MAPPED, STRICT, STRICT_COMMON and STRICT_PROBE_SENSITIVITY are the frozen identifier-mapping sensitivity modes.','STRICT_COMMON additionally restricts to the common background; see the source mapping audit in Supplementary_Data/S3.'),
 ('Overlap statistics','Jaccard = intersection / union of identifier sets; BH_FDR = Benjamini–Hochberg adjusted Fisher-test P values.','Coverage denominators are explicitly distinguished in Primary52 and Descriptive208.'),
 ('Interpretation','Published matches describe overlap under specified mapping rules.','Absence from a recovered list does not establish individual gene novelty; same-cohort comparisons are not independent validation.')],
4:[
 ('GSEA and NES','GSEA = gene set enrichment analysis; NES = normalized enrichment score.','FDR = false discovery rate; leading edge = subset contributing to the enrichment signal.'),
 ('Recurrence','pathways_containing_gene counts pathways in the stated contrast/theme containing that leading-edge gene.','Display subsets are not the complete tested pathway families; consult the full frozen results.')],
5:[
 ('IFN reference vs conditioning','IFN = interferon; IFN224 = original 224-gene membership reference; IFN220 = 220-gene conditioning reference.','Outside IFN224 does not imply biological IFN independence; 118 is the strict mapped outside-reference subset.'),
 ('Sensitivity terminology','LOSO = leave-one-sample-out; VIF = variance inflation factor; MCP = MCP-counter marker overlap.','Refit minima/maxima describe sensitivity ranges, not statistical confidence intervals.'),
 ('Retention','Retention is evaluated using the frozen direction and FDR rules for each stated contrast/model.','Strict candidate membership is a sensitivity-based prioritization, not independent replication.')],
6:[
 ('MCP-counter','Microenvironment Cell Populations-counter estimates relative abundance scores.','These are not direct cell counts or estimated proportions.'),
 ('Model statistics','Hedges g = standardized mean difference with small-sample correction; beta = model coefficient; SE = standard error; CI = confidence interval.','PC3 refers to three composition principal components in the stated model; FDR families primary8/all10 are retained separately.'),
 ('Covariate sensitivity','Counts compare the primary IFN220 model with the specified adjusted model.','Adjustment does not demonstrate a biological mechanism or eliminate all confounding.')],
7:[
 ('TF and regulon','TF = transcription factor; regulon = its target-gene set in the frozen network.','Delta activity denotes a difference in inferred activity, not direct protein binding or measured activation.'),
 ('Overlap','Jaccard = shared targets / union targets; overlap coefficient = shared targets / smaller target set.','37 + 13 − 8 = 42 distinct regulators; their regulons are not independent.'),
 ('Matched enrichment','See S9 for 756 degree-matched tests; none reach FDR < 0.05.','Historical regulator evidence and activity inference are not causal validation.')],
8:[
 ('RNA-seq models','M0 = unadjusted; M1 = age; M2 = batch; M3 = fully adjusted.','GSE155925 M1 reproduced historical results; M3 does not support the correlation.'),
 ('Evaluability','N/E or denominator zero = not evaluable, not zero concordance or a negative replication result.','This includes HRV contexts without evaluable genes under the specified contrast/mapping.'),
 ('Statistical fields','Pearson r = linear correlation; Spearman rho = rank correlation. FDR05 counts significant genes where stored as counts.','Direction concordance and significant-plus-concordant are distinct; GSE157240 remains exploratory.')],
9:[
 ('Test denominators','Architecture_matched has 81 records: 63 TESTED and 18 not tested because of insufficient measured genes.','FDR05=False in an untested row is not a nonsignificant test; status governs evaluability.'),
 ('Matched statistic','Enrichment ratio = observed mean percentile / matched-null mean percentile; empirical P is permutation-based.','10,000 permutations per tested record; regulon analysis uses degree matching. Scope ALL vs EXCLUDE_IFN224 is sensitivity, not independent replication.'),
 ('Functional interpretation','0/63 architecture and 0/756 regulon tests significant; 6/18 genome-wide associations significant, all in RSV GPL6884, with weak effects.','Historical rank and threshold signals have different statistical definitions; they are not causal validation.')],
10:[
 ('Proteomic evidence','84/170 frozen genes were measured; 54/84 directionally concordant.','all_assays_FDR05 is an assay-level aggregation flag, not a single gene-level adjusted P value.'),
 ('Cellular evidence','Cellular concordance with both RSV microarray platforms requires direction agreement with both.','FDR05_and_both_microarray_direction is a count in Cellular_summary; denominator is evaluable genes.'),
 ('Molecular measurements','RNA and plasma protein measure different molecular compartments; single-cell comparisons are RSV versus healthy.','N/E or missing values indicate non-evaluability, not absence of biological expression.')],
11:[
 ('Cross-season stability','154/157 genes matched original effect direction in every season among genes evaluable in all four.','The frozen total is 170; 13 were not evaluable in all four. Stability is not IFN-conditional replication.'),
 ('Strict10 candidate evidence','Ten strict candidates are a subset of 12 conditional candidates. TIMD4 remains a conditional priority candidate.','Protein/cellular concordance is not independent significant replication of the conditional pathogen contrast.'),
 ('Audit-only registry','Internal manuscript claim authorization is preserved in Provenance/Internal_Claim_Registries.','It is not a publication-facing supplementary worksheet. The RNA-seq model authority and scientific limitation evidence remain available.')],
12:[
 ('Model abbreviations','LR = logistic regression; EN = elastic-net regression; MLP = multilayer perceptron; CV = cross-validation.','Dallas nested CV is distinct from London locked external testing.'),
 ('Performance measures','AUROC = area under receiver operating characteristic curve; AUPRC = area under precision–recall curve; MCC = Matthews correlation coefficient.','CI95 = 95% confidence interval; Brier score measures squared probability error; uncalibrated values stay as supplied.'),
 ('Attribution and weights','IG = integrated gradients; signed weights are fitted model parameters, and absolute IG describes predictive attribution.','Neither establishes causal pathway mechanism or biological IFN independence.'),
 ('Audit-only registry','Internal neural-network claim authorization is preserved in Provenance/Internal_Claim_Registries.','Scientific limitations remain in the publication-facing Limitations sheet.')]}
for i in range(1,13):
 d=json.loads((old/f'S{i}.json').read_text()); d['filename']=d['filename'].replace('v2.0','v2.1')
 d['sheets']=[s for s in d['sheets'] if (f'S{i}',s['name']) not in moves]
 m=d['sheets'][0]['matrix']
 m[1][2]='Revised manuscript review v2.1'
 m[:]=[r for r in m if (f'S{i}',r[0]) not in moves]
 if i==2:m[2][1]='Frozen differential-expression contrasts and sensitivity analyses; full three gene-level robustness tables in Supplementary_Data/S2. Full primary results require separate local verification and collection.'
 m.append(['Definitions and interpretation','Meaning','Scope / caution'])
 m.extend([list(row) for row in notes[i]])
 (spec/f'S{i}.json').write_text(json.dumps(d,ensure_ascii=False))
print('Revised specs: 12; audit-only sheets moved: 2')
