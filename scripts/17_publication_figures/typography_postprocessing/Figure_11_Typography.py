#!/usr/bin/env python3
"""Figure 11: reproduce recovered PDF typography edit, not scientific plotting."""
import argparse, collections, os, re
from pathlib import Path
import fitz

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', required=True, type=Path, help='Original 10-page Uniform Typography Review PDF, or its single figure page')
    parser.add_argument('--outdir', type=Path, default=Path('figures'))
    parser.add_argument('--font-dir', type=Path, default=Path('/usr/share/fonts/truetype/liberation'))
    args = parser.parse_args()
    src = fitz.open(args.input)
    i = 9
    if len(src) not in (1, 10):
        parser.error('Expected one page or ten pages (Figures 2–11 in order)')
    page_index = 0 if len(src) == 1 else i
    out = args.outdir
    out.mkdir(parents=True, exist_ok=True)
    font_dir = args.font_dir
    d=fitz.open();d.insert_pdf(src,from_page=page_index,to_page=page_index);q=d[0];before=q.get_text(); spans=[s for b in q.get_text('dict')['blocks'] if 'lines'in b for l in b['lines'] for s in l['spans']]; letters=[s for s in spans if s['text'] in 'ABCD' and s['size']>14]; keep=[]
    for s in spans:
     if (s['text'] in 'ABCD' and s['size']>14) or (10.9<=s['size']<=11.1 and any(abs(s['origin'][1]-a['origin'][1])<5 and 0<=s['origin'][0]-a['origin'][0]<40 for a in letters)):keep.append(s)
    for x in q.get_contents():
     st=d.xref_stream(x);m=re.search(rb'/TypeBold ([\d.]+) Tf',st)
     if not m:continue
     if i in (1,2) and float(m[1])==11:continue
     sz=float(m[1]);tm=re.search(rb'1 0 0 1 ([\d.\-]+) ([\d.\-]+) Tm',st)
     if tm and any(abs(float(tm[1])-s['origin'][0])<.1 and abs(q.rect.height-float(tm[2])-s['origin'][1])<.1 and abs(sz-s['size'])<.1 for s in keep):continue
     d.update_stream(x,st.replace(b'/TypeBold ',b'/TypeReg '))
    if i==7:
     for x in q.get_contents():
      st=d.xref_stream(x);d.update_stream(x,re.sub(rb'\bBT\b.*?\bET\b',b'',st,flags=re.S))
     q=d.reload_page(q)
     for k,v in [('Reg','Regular'),('Bold','Bold')]:q.insert_font(fontname=k,fontfile=str(font_dir / f'LiberationSans-{v}.ttf'))
     for s in spans:
      t=s['text'];o=fitz.Point(s['origin']);size=s['size'];k='Bold' if s in keep else 'Reg';c=s['color'];color=((c>>16&255)/255,(c>>8&255)/255,(c&255)/255)
      q.insert_text(o,t,fontsize=size,fontname=k,color=color)
    q=d.reload_page(q);after=q.get_text(); norm=lambda t:collections.Counter(''.join(t.split())); assert norm(before)==norm(after),(i,norm(before)-norm(after),norm(after)-norm(before))
    name=f'{out}/Figure_{i+2:02d}';d.save(name+'.pdf',garbage=4,deflate=True);q.get_pixmap(dpi=600,alpha=False).save(name+'.png');open(name+'.svg','w').write(q.get_svg_image(text_as_path=False));print(i+2,'PASS',flush=True)

if __name__ == "__main__":
    main()
