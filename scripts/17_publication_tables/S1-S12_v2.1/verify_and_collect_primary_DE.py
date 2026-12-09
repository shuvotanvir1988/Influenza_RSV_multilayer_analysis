"""Read-only source audit, optionally collect four exact primary DE tables. No GitHub writes."""
from pathlib import Path
import argparse,csv,hashlib,re,json,zipfile,io,math
a=argparse.ArgumentParser()
a.add_argument('--root',type=Path,default=Path.cwd(),help='Influenza_RSV_Project root')
a.add_argument('--zip',type=Path,help='Optional new ZIP path (must not exist)')
args=a.parse_args()
root=args.root.resolve()
base=root/'results/DS001_GSE38900/differential_expression/tables'
reg=root/'results/session45_publication_revision/frozen/Figure2_SUBMISSION_v9/provenance/SOURCE_SHA256.tsv'
assert reg.is_file(),f'Missing frozen Figure 2 source registry: {reg}'
registry=list(csv.reader(reg.open(),delimiter='\t'))
# Frozen per-contrast counts from Primary_DE, not newly fitted.
expected={
 'GPL10558_RSV_acute_vs_control_full_DE.tsv':(31426,378,304,74),
 'GPL6884_RSV_acute_vs_control_full_DE.tsv':(25440,7673,4976,2697),
 'GPL6884_InfluenzaA_vs_control_full_DE.tsv':(25440,3501,2305,1196),
 'GPL6884_InfluenzaA_vs_RSVacute_full_DE.tsv':(25440,4698,2407,2291)}
report=[]
for name,counts in expected.items():
 p=base/name
 assert p.is_file(),p
 refs={v.lower() for row in registry if any(Path(v).name==name for v in row) for v in row if re.fullmatch('[0-9a-fA-F]{64}',v)}
 assert len(refs)==1,f'No unique frozen checksum: {name}'
 sha=hashlib.sha256(p.read_bytes()).hexdigest()
 assert sha in refs,f'Frozen checksum mismatch: {name}'
 with p.open(newline='') as f:
  rd=csv.DictReader(f,delimiter='\t')
  headers=rd.fieldnames
  aliases=lambda options:next((c for c in options if c in headers),None)
  fdr=aliases(['adj.P.Val','FDR','fdr','padj','adj_p_val','adj_p_value'])
  fc=aliases(['logFC','log2FC','log2FoldChange','logfc'])
  assert fdr and fc,f'Unrecognized schema: {headers}'
  n=sig=up=down=0
  for row in rd:
   n+=1
   try: q=float(row[fdr]); effect=float(row[fc])
   except (ValueError,TypeError):continue
   if math.isfinite(q) and q<.05:
    sig+=1;up+=effect>0;down+=effect<0
 assert (n,sig,up,down)==counts,(name,(n,sig,up,down),counts)
 report.append({'source':str(p.relative_to(root)),'sha256':sha,'genes_tested':n,'FDR05':sig,'up':up,'down':down,'verified':'PASS'})
 print('VERIFIED',name,n,sig,sha)
if args.zip:
 with zipfile.ZipFile(args.zip,'x',zipfile.ZIP_DEFLATED) as z:
  for r in report:
   p=root/r['source'];z.write(p,arcname=p.name)
  z.writestr('PRIMARY_DE_VERIFICATION.json',json.dumps(report,indent=2)+'\n')
 with zipfile.ZipFile(args.zip) as z:
  assert z.testzip() is None
  for r in report:assert hashlib.sha256(z.read(Path(r['source']).name)).hexdigest()==r['sha256']
 print('Exact source ZIP verified:',args.zip)
print('PRIMARY_DE_LOCAL_VERIFICATION_PASS; no repository changes')
