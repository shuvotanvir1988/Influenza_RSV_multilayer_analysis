"""Re-layout S7 from checksum-identical historical vector artwork and frozen tables.
Heatmap cell colors are recovered losslessly from the supplied PDF embedded images,
never digitized to numeric data; row labels follow the exact historical order.
"""
from pathlib import Path
import argparse,io
import fitz
from PIL import Image
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from vector_finalize import raster
b=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--data',type=Path,default=b/'sources'/'supplementary');p.add_argument('--out',type=Path,default=b/'figures'/'FigureS07');a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
doc=fitz.open(a.data/'FigureS6_v11_extended_regulatory_architecture.pdf');pg=doc[0]
info=pg.get_image_info(xrefs=True)
imgs={round(v['bbox'][0],1):v for v in info}
def extract(key):
 v=imgs[key]; return np.array(Image.open(io.BytesIO(doc.extract_image(v['xref'])['image'])).convert('RGB')),v['bbox']
A,ab=extract(171.4);B,bb=extract(938.9);ca,cab=extract(697.7);cb,cbb=extract(1465.2)
spans=[s for block in pg.get_text('dict')['blocks'] if 'lines' in block for line in block['lines'] for s in line['spans']]
rows=sorted([s for s in spans if 64<=s['bbox'][1]<=494 and 85<=s['bbox'][0] and s['bbox'][2]<170 and abs(s['size']-14)<.1],key=lambda s:s['bbox'][1])
labels=[s['text'].strip() for s in rows]
assert len(labels)==37 and sum(x.startswith('●') for x in labels)==8 and len(set(labels))==37
over=pd.read_csv(a.data/'M6_REGULON_PAIRWISE_OVERLAP.tsv',sep='\t')
cell=pd.read_csv(a.data/'GSE283746_frozen37_celltype_validation_summary_v1.0.tsv',sep='\t')
assert len(over)==861 and len(cell)==11 and (cell.evaluable==37).all()
assert np.allclose(over.Jaccard,over.shared_targets/over.union_targets)
plt.rcParams.update({'font.family':'Liberation Sans','font.size':8,'axes.labelsize':9,'axes.labelweight':'bold','xtick.labelsize':8,'ytick.labelsize':8,'pdf.fonttype':42,'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
f=plt.figure(figsize=(7,11.4),facecolor='white')
navy='#1b5170';orange='#bd612d';gray='#52616b'
def head(x,y,l,title):
 f.text(x,y,l,size=14,weight='bold',va='top');f.text(x+.045,y,title,size=10.5,weight='bold',va='top')
head(.025,.982,'A','Extended regulator activity');head(.535,.982,'B','Target coverage')
# Both heatmaps share identical vertical grid and preserve original row/column order.
y0=.51;h=.422
ax=f.add_axes([.125,y0,.265,h]);bx=f.add_axes([.57,y0,.265,h])
for q,im in [(ax,A),(bx,B)]:
 q.imshow(im,extent=(-.5,2.5,36.5,-.5),aspect='auto',interpolation='nearest')
 q.set_ylim(36.5,-.5);q.set_xlim(-.5,2.5);q.set_xticks(range(3));q.set_yticks(range(37));q.tick_params(length=0,pad=3)
 for s in q.spines.values():s.set_visible(False)
ax.set_yticklabels(labels,fontsize=7.8)
ax.set_xticklabels(['Influenza vs\ncontrol','RSV vs\ncontrol','Influenza\nvs RSV'],fontsize=7.6)
bx.set_yticklabels([]);bx.set_xticklabels(['Shared\ncore','Influenza-\nenhanced','Frozen 170-\ngene response'],fontsize=7.6)
# The exact historical colorbar pixels and tick positions are retained.
def bar(im,rect,x,title,xlo,xhi):
 cc=f.add_axes([x,y0,.015,h]); cc.imshow(im,extent=(0,1,1,0),aspect='auto',interpolation='nearest');cc.set_xticks([])
 ticks=[s for s in spans if xlo<=s['bbox'][0]<=xhi and abs(s['size']-17)<.1 and s['bbox'][1]<510 and len(s['text'])<8]
 pos=[((s['bbox'][1]+s['bbox'][3])/2-rect[1])/(rect[3]-rect[1]) for s in ticks]
 cc.set_yticks(pos,[s['text'] for s in ticks],fontsize=7.4);cc.set_ylim(1,0);cc.yaxis.tick_right();cc.tick_params(length=2,pad=2)
 cc.yaxis.set_label_position('right');cc.set_ylabel(title,fontsize=8,weight='normal',labelpad=3)
bar(ca,cab,.408,'Differential TF activity',726,727)
bar(cb,cbb,.853,'Target coverage fraction',1494,1495)
f.text(.045,.462,'●  Focused pathogen-biased driver (8 of 37 regulators).',fontsize=8,color=gray)
f.text(.535,.462,'TF order as in Panel A.',fontsize=8,color=gray)
head(.025,.432,'C','Regulon overlap');head(.535,.432,'D','Cell-type regulatory support')
ax=f.add_axes([.23,.18,.235,.21]);q=over.nlargest(12,'Jaccard').iloc[::-1];y=np.arange(len(q))
ax.barh(y,q.Jaccard,color=navy,height=.58);ax.set_yticks(y,q.TF1+' / '+q.TF2,fontsize=7.8);ax.set_xlim(0,.63);ax.set_xlabel('Jaccard index');ax.grid(axis='x',alpha=.18);ax.set_axisbelow(True)
ax=f.add_axes([.715,.18,.25,.21]);q=cell.sort_values('cell_type',ascending=False);y=np.arange(len(q))
ax.scatter(q.direction_concordant,y,marker='o',color=navy,s=18,label='Direction concordant');ax.scatter(q.FDR_support,y,marker='s',color=orange,s=18,label='FDR support');ax.set_yticks(y,q.cell_type,fontsize=7.6);ax.set_xlim(0,38);ax.set_xticks([0,10,20,30,37]);ax.set_xlabel('Regulators (37 evaluable)');ax.grid(axis='x',alpha=.18);ax.set_axisbelow(True);ax.legend(loc='upper center',bbox_to_anchor=(.4,-.16),frameon=False,fontsize=7.7)
f.text(.025,.112,'42 unique regulators: 29 frozen-only, 8 shared, 5 pathogen-biased-only.',fontsize=8.5,weight='bold',color=navy)
f.text(.025,.089,'861 pairwise comparisons; top 12 shown by Jaccard index.',fontsize=8)
f.text(.025,.065,'Cell-type concordance and FDR support are separate counts; neither establishes causation.',fontsize=7.8,color=gray)
f.text(.025,.041,'Historical bulk RNA-seq: 10/37 directionally concordant; 0/37 FDR-supported.',fontsize=7.8,color=gray)
f.canvas.draw()
stem=a.out/'FigureS07'
f.savefig(stem.with_suffix('.pdf'));f.savefig(stem.with_suffix('.svg'));plt.close(f)
raster(stem.with_suffix('.pdf'),stem)
