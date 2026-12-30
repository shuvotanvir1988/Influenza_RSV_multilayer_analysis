from lxml import etree as E
from pathlib import Path
import argparse, subprocess
p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(exist_ok=True,parents=True)
t=E.parse(str(a.source));r=t.getroot();n={'s':'http://www.w3.org/2000/svg'}
get=lambda i:r.xpath(f'//*[@id="{i}"]')[0]
texts=lambda:[x.text for x in r.xpath('//s:text',namespaces=n)]
geom=lambda:[E.tostring(x,method='c14n') for x in r.xpath('//s:path|//s:use|//s:image',namespaces=n)]
old=texts();g=geom()
for i,dx,dy in [(49,-65,0),(50,55,0),(51,-40,0),(52,100,0),(53,-195,35),(54,-65,35)]:
 get(f'text_{i}').set('transform',f'translate({dx} {dy})');get(f'line2d_{i+55}').set('transform',f'translate({dx} {dy})')
for x in get('axes_3').xpath('.//s:text',namespaces=n):
 if x.text in ('IAV','logit'):
  x.attrib.pop('transform',None);x.set('x','790');x.set('y','924' if x.text=='IAV' else '950');x.set('style',"font: 23px 'Liberation Sans'; text-anchor: start")
 if x.text.startswith('Edge width:'):x.set('y','1250')
 if x.text=='Oxidative':x.set('transform','translate(307.925197 1052)')
 if x.text=='phosphorylation':x.set('transform','translate(250.515041 1075)')
for x in get('axes_4').xpath('.//s:text',namespaces=n):
 if x.text.startswith('Published signatures:'):
  x.set('x','870');x.set('y','1340')
assert texts()==old and geom()==g
svg=a.out/'Figure9.svg';t.write(str(svg),encoding='UTF-8',xml_declaration=True)
for ext,opts in [('pdf',[]),('png',['--export-dpi=600'])]:subprocess.run(['inkscape',str(svg),f'--export-filename={a.out / ("Figure9."+ext)}',*opts],check=True)
subprocess.run(['inkscape',str(svg),f'--export-filename={a.out / "preview.png"}','--export-width=1200'],check=True)
print('TEXT_AND_GRAPHIC_ELEMENTS_UNCHANGED',len(old),len(g))
