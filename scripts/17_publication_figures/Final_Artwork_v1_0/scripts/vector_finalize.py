"""Final artwork-only SVG postprocessing. No plot values are changed."""
from pathlib import Path
from lxml import etree as E
import argparse, subprocess, re
import fitz
from PIL import Image

def raster(pdf,stem):
    with fitz.open(pdf) as d:
        p=d[0]; pix=p.get_pixmap(matrix=fitz.Matrix(600/72,600/72),colorspace=fitz.csRGB,alpha=False)
        im=Image.frombytes('RGB',(pix.width,pix.height),pix.samples)
        im.save(stem.with_suffix('.png'),dpi=(600,600),compress_level=4)
        im.save(stem.with_suffix('.tiff'),dpi=(600,600),compression='tiff_lzw')

def finish(name,source=None,out=None):
    base=Path(__file__).resolve().parents[1]
    source=Path(source) if source else base/'sources'/f'{name}.svg'
    out=Path(out) if out else base/'figures'/name
    out.mkdir(parents=True,exist_ok=True)
    path=out/name
    t=E.parse(str(source));r=t.getroot();ns={'s':'http://www.w3.org/2000/svg'}
    def texts():return [''.join(v.itertext()).strip() for v in r.xpath('//s:text',namespaces=ns)]
    orig=texts()
    if name in ['Figure_07','Figure_11']:
        for a in ['width','height']:
            if re.fullmatch(r'[\d.]+',r.get(a)):r.set(a,r.get(a)+'pt')
        for x in r.xpath('//s:text',namespaces=ns):
            family=x.get('font-family','')
            if family=='LiberationSans':x.set('font-family','Liberation Sans')
            elif family=='LiberationSans-Bold':x.set('font-family','Liberation Sans');x.set('font-weight','bold')
    if name=='Figure_06':
        for x in r.xpath('//s:text',namespaces=ns):
            v=''.join(x.itertext()).strip();y=float(x.get('y','0'))
            if (v in ['170 genes','Strict 118'] and y<100) or (v in ['Model','Concordant','Spearman ρ','P'] and 440<y<450):
                style=x.get('style','')
                style=re.sub(r'font-weight:\s*[^;]+;?','',style)
                x.set('style','font-weight: 700; '+style)
    if name=='Figure_09':
        get=lambda i:r.xpath(f'//*[@id="{i}"]')[0]
        # Same left and right header columns throughout, with separate label and title.
        for i,x,y in [(13,17.5,23.916562),(29,814,23.916562),(48,110,666.131018),(83,838,662.131018)]:
            g=get(f'text_{i}');v=g[0]; letter,title=v.text.split(maxsplit=1);v.text=letter
            v.set('x',str(x));v.set('y',str(y));v.attrib.pop('transform',None)
            v.set('style',"font: 700 48px 'Liberation Sans'; text-anchor: start")
            z=E.SubElement(g,'{http://www.w3.org/2000/svg}text',x=str(x+70),y=str(y))
            z.set('style',"font: 700 36px 'Liberation Sans'; text-anchor: start");z.text=title
        get('legend_2').set('transform','translate(-40 0)')
        for v,y in zip(get('text_42'),[1052,1075]):
            v.attrib.pop('transform',None);v.set('x','375');v.set('y',str(y))
            v.set('style',"font: 23px 'Liberation Sans'; text-anchor: end")
        # Relocate heading-only nodes; all original data geometry remains intact.
    if name!='Figure_09':assert texts()==orig
    else:
        assert ' '.join(' '.join(texts()).split())==' '.join(' '.join(orig).split())
    svg=path.with_suffix('.svg');pdf=path.with_suffix('.pdf')
    t.write(str(svg),encoding='utf-8',xml_declaration=True)
    subprocess.run(['inkscape',str(svg),'--export-filename='+str(pdf)],check=True)
    raster(pdf,path)

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('name');p.add_argument('--source');p.add_argument('--out');a=p.parse_args();finish(a.name,a.source,a.out)
