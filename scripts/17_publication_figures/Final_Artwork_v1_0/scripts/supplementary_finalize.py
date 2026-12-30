"""Preserve historical PDF artwork, normalize nominal print width; no data refitting."""
from pathlib import Path
import fitz,argparse
from lxml import etree as E
from vector_finalize import raster
base=Path(__file__).resolve().parents[1]
def finish(name,source=None,out=None):
    source=Path(source) if source else base/'sources'/'supplementary'/f'{name}.pdf'
    out=Path(out) if out else base/'figures'/name;out.mkdir(parents=True,exist_ok=True)
    stem=out/name
    src=fitz.open(source);page=src[0]
    width=720 if name in ['FigureS08','FigureS09'] else 504
    height=width*page.rect.height/page.rect.width
    doc=fitz.open();dst=doc.new_page(width=width,height=height)
    dst.show_pdf_page(dst.rect,src,0)
    doc.save(stem.with_suffix('.pdf'),garbage=4,deflate=True);doc.close();src.close()
    with fitz.open(stem.with_suffix('.pdf')) as d:
        # Outlined text preserves the historical vector glyph shapes without substituting fonts.
        svg=d[0].get_svg_image(text_as_path=True)
        root=E.fromstring(svg.encode()); root.set('width',str(d[0].rect.width)+'pt');root.set('height',str(d[0].rect.height)+'pt');stem.with_suffix('.svg').write_bytes(E.tostring(root,encoding='utf-8',xml_declaration=True))
    raster(stem.with_suffix('.pdf'),stem)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('name');p.add_argument('--source');p.add_argument('--out');a=p.parse_args();finish(a.name,a.source,a.out)
