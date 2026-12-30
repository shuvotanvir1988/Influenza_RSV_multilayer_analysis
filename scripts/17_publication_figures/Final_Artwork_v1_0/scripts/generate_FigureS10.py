"""Stack the two original, checksum-verified single-cell plots at full width."""
from pathlib import Path
import argparse
import fitz
from vector_finalize import raster
base=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--source',type=Path,default=base/'sources'/'supplementary'/'S10_historical.pdf');p.add_argument('--out',type=Path,default=base/'figures'/'FigureS10');a=p.parse_args()
a.out.mkdir(exist_ok=True,parents=True);stem=a.out/'FigureS10'
src=fitz.open(a.source)
# Remove only the two tightly specified historical legend objects from the PDF content
# stream. All scientific marker paths, bars, axes and text remain untouched.
assert len(src[0].get_contents())==1
xref=src[0].get_contents()[0]
raw=src.xref_stream(xref)
first=raw.index(b'1013.33327 765.214404 m')
start=raw.rindex(b'0.1411764706 0.4078431373 0.7058823529 rg',0,first)
start=raw.rindex(b'0.1411764706 0.4078431373 0.7058823529 rg',0,start)
end=raw.index(b'/A1 gs 1 g 0 j 0 w 0 G 1 g',first)
assert b'1035.0832695652 766.7700569741 cm' in raw[start:end]
assert b'1035.0832695652 745.7450569741 cm' in raw[start:end]
src.update_stream(xref,raw[:start]+raw[end:])
assert 'Primary' not in src[0].get_text() and 'Detection-filtered' not in src[0].get_text()
d=fitz.open();pg=d.new_page(width=504,height=710)
font='/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf'
bold='/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf'
pg.insert_font(fontname='LS',fontfile=font);pg.insert_font(fontname='LSB',fontfile=bold)
def head(y,l,t):
 pg.insert_text((15,y),l,fontsize=14,fontname='LSB');pg.insert_text((38,y),t,fontsize=10.5,fontname='LSB')
head(22,'A','Influenza single-cell correspondence')
head(345,'B','Detection-filtering sensitivity')
pg.show_pdf_page(fitz.Rect(12,33,492,333),src,0,clip=fitz.Rect(0,65,777,552),keep_proportion=True)
pg.show_pdf_page(fitz.Rect(12,356,492,656),src,0,clip=fitz.Rect(798,65,1575,552),keep_proportion=True)
pg.draw_circle(fitz.Point(155,668),3.0,color=(.14117647,.40784314,.70588235),fill=(.14117647,.40784314,.70588235))
pg.insert_text((163,671),'Primary',fontsize=9,fontname='LS')
pg.draw_circle(fitz.Point(225,668),3.0,color=(.94901961,.54901961,.15686275),fill=(.94901961,.54901961,.15686275))
pg.insert_text((233,671),'Detection-filtered',fontsize=9,fontname='LS')
pg.insert_text((17,697),'Historical IAV effect comparisons; not independent IFN-conditional replication.',fontsize=8,fontname='LS',color=(.32,.38,.42))
d.save(stem.with_suffix('.pdf'),garbage=4,deflate=True);d.close();src.close()
with fitz.open(stem.with_suffix('.pdf')) as d:
 svg=d[0].get_svg_image(text_as_path=True).replace('width="504"','width="504pt"').replace('height="710"','height="710pt"')
 stem.with_suffix('.svg').write_text(svg)
raster(stem.with_suffix('.pdf'),stem)
