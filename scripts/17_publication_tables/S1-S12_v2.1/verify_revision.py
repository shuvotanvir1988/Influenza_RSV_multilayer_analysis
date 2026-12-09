"""Compare revised matrices and workbooks to v2.0, and verify every source receipt."""
from pathlib import Path
from itertools import zip_longest
import csv,hashlib,json,sys,math
import openpyxl
old,new=map(Path,sys.argv[1:3])
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
with (old/'Provenance/SOURCE_TO_TABLE_REGISTRY.tsv').open() as f:
 prior=list(csv.DictReader(f,delimiter='\t'))
with (new/'Provenance/SOURCE_TO_TABLE_REGISTRY.tsv').open() as f:
 curr=list(csv.DictReader(f,delimiter='\t'))
assert len(prior)==len(curr)
moved={('S11','Claim_registry'),('S12','Claim_registry')}
sources=0; historical=0
for a,b in zip(prior,curr):
 for k in ('table','source_path','source_sha256','integrity','rows','columns'):assert a[k]==b[k]
 p=old/a['data_file'];q=new/b['data_file']
 assert p.is_file() and q.is_file(),(p,q)
 assert sha(p)==sha(q),(p,q)
 if sha(q)==a['source_sha256']:sources+=1
 else:
  assert a['role'].startswith('Historical'),q
  historical+=1
 if (a['table'],a['worksheet']) in moved:assert b['worksheet']=='(provenance only)' and q.parent.name=='Internal_Claim_Registries'
 else: assert a==b
# xlsx values unchanged exactly from v2.0 (including Excel representation).
sheet_count=cell_count=long_count=0
for i in range(1,13):
 f=old/'Tables'/f'Supplementary_Table_S{i}_Revised_v2.0.xlsx'
 g=new/'Tables'/f'Supplementary_Table_S{i}_Revised_v2.1.xlsx'
 a=openpyxl.load_workbook(f);b=openpyxl.load_workbook(g)
 assert b.sheetnames==[n for n in a.sheetnames if (f'S{i}',n) not in moved]
 for ws in b:
  # README is intentionally revised, but check wrapping there too.
  if ws.title!='README':
   orig=a[ws.title]
   for ar,br in zip_longest(orig.iter_rows(values_only=True),ws.iter_rows(values_only=True)):
    assert ar==br,(i,ws.title,ar,br)
    cell_count+=len(ar)
   sheet_count+=1
  for row in ws.iter_rows():
   for c in row:
    if isinstance(c.value,str) and len(c.value)>55:
     assert c.alignment.wrap_text, (i,ws.title,c.coordinate,'no wrapping')
     width=ws.column_dimensions[c.column_letter].width
     lines=sum(max(1,math.ceil(len(s)/max(8,math.floor(width*.76)))) for s in c.value.split('\n'))
     height=ws.row_dimensions[c.row].height or 15
     assert height>=min(409,13*(lines+1)),(i,ws.title,c.coordinate,width,lines,height)
     long_count+=1
 print('VERIFIED S'+str(i),len(b.sheetnames),flush=True)
a=openpyxl.load_workbook(new/'Tables/Supplementary_Table_S1_Revised_v2.1.xlsx',read_only=True)
sc=list(a['Single_cell_cohort'].values);idx=sc[0].index('Sample');ann=sc[0].index('GroupedAnnotation')
assert len(sc)-1==370 and len({r[idx] for r in sc[1:]})==36 and len({(r[idx],r[ann]) for r in sc[1:]})==370
rs=list(a['RSV_RNAseq_cohort'].values)
assert len(rs)-1==64 and sum(r[rs[0].index('primary_eligible')]==True for r in rs[1:])==41
report={'status':'PASS','scientific_sheets_unchanged':sheet_count,'scientific_cells_exactly_unchanged':cell_count,'audit_only_sheets_moved':len(moved),'long_text_cells_wrap_and_row_height_verified':long_count,'source_registry_records_verified':len(curr),'source_byte_matches':sources,'historical_extract_byte_matches':historical,'single_cell_records':370,'single_cell_unique_sample_ids':36,'primary_DE_full_files_collected':0,'primary_DE_availability_check':'PENDING_LOCAL_VERIFICATION','github_synchronized':False}
(new/'Provenance/REVISION_VERIFICATION.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
