"""Build combined submission specification from individually verified matrices."""
import json, pathlib, sys
spec=pathlib.Path(sys.argv[1]); out=pathlib.Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
for lo,hi in [(1,4),(5,8),(9,12)]:
 sheets=[];index=[['Supplementary table','Worksheet in this file','Original worksheet']]
 for i in range(lo,hi+1):
  data=json.loads((spec/f'S{i}.json').read_text())
  for s in data['sheets']:
   old=s['name'];new=f'S{i}_{old}'[:31]
   index.append([f'S{i}',new,old]);s['name']=new;sheets.append(s)
 assert len({s['name'] for s in sheets})==len(sheets)
 sheets.insert(0,{'name':'Table_Index','matrix':index})
 (out/f'S{lo}.json').write_text(json.dumps({'filename':f'Supplementary_Tables_S{lo}-S{hi}_Submission_v2.1.xlsx','sheets':sheets},ensure_ascii=False))
