import argparse, subprocess
from pathlib import Path
from lxml import etree as E
import fitz
p=argparse.ArgumentParser();p.add_argument('source',type=Path);p.add_argument('out',type=Path);a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
r=E.parse(str(a.source)); ns={'s':'http://www.w3.org/2000/svg'}; texts=r.xpath('//s:text',namespaces=ns); before=[''.join(t.itertext()) for t in texts]; paths=[E.tostring(t) for t in r.xpath('//s:path',namespaces=ns)]; changed=0
for t in texts:
 s=float(t.get('font-size')); label=''.join(t.itertext()); new=14 if label in ('A','B','C','D') else max(8,s)
 if new==s: continue
 for sp in t.xpath('./s:tspan',namespaces=ns):
  xs=list(map(float,sp.get('x').split())); anchor=xs[-1] if ('cases' in label or 'Primary' in label or 'mixed influenza' in label) else (xs[0]+xs[-1])/2
  sp.set('x',' '.join(f'{anchor+(x-anchor)*new/s:.5f}' for x in xs))
 t.set('font-size',str(new));changed+=1
assert before==[''.join(t.itertext()) for t in texts];assert paths==[E.tostring(t) for t in r.xpath('//s:path',namespaces=ns)]
svg=a.out/'Figure10.svg';r.getroot().set('width','504pt');r.getroot().set('height','415.2pt');r.write(str(svg),encoding='utf-8');pdf=a.out/'Figure10.pdf';subprocess.run(['inkscape',str(svg),'--export-type=pdf',f'--export-filename={pdf}'],check=True);d=fitz.open(pdf);d[0].get_pixmap(dpi=600,alpha=False).save(a.out/'Figure10.png');d[0].get_pixmap(dpi=180,alpha=False).save(a.out/'preview.png');print(f'{len(texts)} text elements preserved; {changed} resized; {len(paths)} paths unchanged; {d[0].rect}')
