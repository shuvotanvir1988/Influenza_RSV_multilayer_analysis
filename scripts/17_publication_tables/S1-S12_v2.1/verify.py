from pathlib import Path
import openpyxl,json,sys,math,hashlib,csv,collections
specdir=Path(sys.argv[1]); out=Path(sys.argv[2]); reports=[]
for f in sorted(specdir.glob('S*.json'),key=lambda p:int(p.stem[1:])):
 d=json.loads(f.read_text()); p=out/'Tables'/d['filename']
 w=openpyxl.load_workbook(p,read_only=True,data_only=False)
 assert w.sheetnames==[s['name'] for s in d['sheets']],p
 n=0; count=0; error=[]
 for sheet in d['sheets']:
  mat=sheet['matrix']; ws=w[sheet['name']];nr=len(mat);nc=len(mat[0])
  for i,row in enumerate(ws.iter_rows(min_row=1,max_row=nr,min_col=1,max_col=nc),1):
   for j,c in enumerate(row):
    a=mat[i-1][j];b=c.value
    if c.data_type in ('f','e'): error.append((ws.title,i,j+1,a,b,c.data_type))
    elif isinstance(a,(int,float)) and not isinstance(a,bool):
     if not isinstance(b,(int,float)) or isinstance(b,bool) or not math.isclose(a,b,rel_tol=2e-14,abs_tol=0):error.append((ws.title,i,j+1,a,b,'numeric'))
    elif a in (None,'') and b in (None,''):pass
    elif type(a)!=type(b) or a!=b:error.append((ws.title,i,j+1,a,b,'exact'))
    n+=1
  count+=len(mat)-1
  if error: print('MISMATCH',p.name,error[:10],flush=True);break
 if error: raise ValueError(f'{p.name}: {len(error)} mismatches')
 reports.append({'file':p.name,'worksheets':len(w.sheetnames),'rows_including_index':count,'cells_verified':n,'values_verified':'PASS','formula_or_error_cells':0,'sha256':hashlib.sha256(p.read_bytes()).hexdigest()})
 print('VERIFIED',p.name,len(w.sheetnames),n,flush=True)
(out/'Provenance'/'WORKBOOK_VERIFICATION.json').write_text(json.dumps(reports,indent=2)+'\n')
print('TOTAL',len(reports),sum(r['worksheets'] for r in reports),sum(r['cells_verified'] for r in reports))
