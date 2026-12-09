"""Verify all combined workbook cells against the individual review workbooks."""
from pathlib import Path
import json,sys,hashlib,openpyxl,math
p=Path(sys.argv[1]); reports=[]
def same(a,b):
 if a is None or a=='':return b is None or b==''
 if isinstance(a,(int,float)) and not isinstance(a,bool):
  return isinstance(b,(int,float)) and not isinstance(b,bool) and math.isclose(a,b,rel_tol=2e-14,abs_tol=0)
 return type(a)==type(b) and a==b
for lo,hi in [(1,4),(5,8),(9,12)]:
 f=p/'Submission_Tables'/f'Supplementary_Tables_S{lo}-S{hi}_Submission_v2.1.xlsx'
 assert f.stat().st_size<15_000_000
 w=openpyxl.load_workbook(f,read_only=True,data_only=False);ix=list(w['Table_Index'].values);count=0;ns=0
 for i in range(lo,hi+1):
  original=openpyxl.load_workbook(p/'Tables'/f'Supplementary_Table_S{i}_Revised_v2.1.xlsx',read_only=True,data_only=False)
  for s in original:
   bn=f'S{i}_{s.title}'[:31]; assert (f'S{i}',bn,s.title) in ix
   other=w[bn]; ns+=1
   from itertools import zip_longest
   for ar,br in zip_longest(s.iter_rows(values_only=True),other.iter_rows(values_only=True)):
    assert ar is not None and br is not None and len(ar)==len(br),(f,bn)
    assert all(same(a,b) for a,b in zip(ar,br)),(f,bn,ar,br)
    count+=len(ar)
 assert ns+1==len(w.sheetnames)
 reports.append({'file':f.name,'worksheets':ns,'cells_verified':count,'bytes':f.stat().st_size,'sha256':hashlib.sha256(f.read_bytes()).hexdigest(),'status':'PASS'})
 print(f.name, ns, count, f.stat().st_size)
(p/'Provenance'/'SUBMISSION_WORKBOOK_VERIFICATION.json').write_text(json.dumps(reports,indent=2)+'\n')
