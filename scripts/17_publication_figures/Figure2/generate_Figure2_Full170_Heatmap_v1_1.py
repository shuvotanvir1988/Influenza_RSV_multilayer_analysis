from pathlib import Path
import argparse, hashlib, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator, FixedLocator
from matplotlib.text import Text
from PIL import Image
parser=argparse.ArgumentParser()
parser.add_argument('--data',type=Path,default=Path(__file__).parent)
parser.add_argument('--output',type=Path,default=Path(__file__).parent/'artwork')
args=parser.parse_args()
OUT=args.output; OUT.mkdir(parents=True,exist_ok=True)
FIG=TAB=PROV=OUT
sha=lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
source=args.data/'FIGURE2_FROZEN170_PLOTTING_DATA.tsv'
assert sha(source)=='3bbe0295362761d480b74a9a602fbea6bfb5fc944ba9a7de64e009e1ea9a0244'
plot=pd.read_csv(source,sep='\t')
flu=pd.read_csv(args.data/'FIGURE2A_VOLCANO_PLOTTING_DATA.tsv.gz',sep='\t')
expected_counts={'Shared core':130,'Influenza-amplified':37,'RSV-amplified':3}
classes=list(expected_counts)
assert len(plot)==170 and plot.gene_symbol.is_unique
assert plot.architecture_class.value_counts().to_dict()==expected_counts
assert np.array_equal(plot.heatmap_row,np.arange(1,171))
assert plot.sort_values(['class_order','IAV_logFC','gene_symbol'],ascending=[True,False,True]).gene_symbol.tolist()==plot.gene_symbol.tolist()
assert len(flu)==25440 and (flu['adj.P.Val']<.05).sum()==3501
for name in ['arial.ttf','arialbd.ttf','ariali.ttf','arialbi.ttf']:
    p=Path('/mnt/c/Windows/Fonts')/name
    if p.exists(): fm.fontManager.addfont(str(p))
font='Arial' if any(f.name=='Arial' for f in fm.fontManager.ttflist) else 'Liberation Sans'

plt.rcParams.update({'font.family':font,'font.size':8,'pdf.fonttype':42,'svg.fonttype':'none'})
cols=['IAV_logFC','RSV_GPL6884_logFC','RSV_GPL10558_logFC','IAV_vs_RSV_logFC']
matrix=plot[cols].to_numpy(); assert np.isfinite(matrix).all()
vmax=np.abs(matrix).max()
cmap=LinearSegmentedColormap.from_list('publication_diverging',['#073B75','#0072B2','#FFFFFF','#D44B43','#8B1424'],N=256)
fig=plt.figure(figsize=(10,10.5)); fig.suptitle('Complete 170-gene expression architecture',fontweight='bold',fontsize=14,y=.955)
for k,(start,end) in enumerate([(0,57),(57,114),(114,170)]):
    ax=fig.add_axes([.055+k*.325,.13,.19,.77]); sub=plot.iloc[start:end]
    im=ax.imshow(matrix[start:end],aspect='auto',interpolation='nearest',cmap=cmap,norm=TwoSlopeNorm(vmin=-vmax,vcenter=0,vmax=vmax))
    ax.set_xticks(range(4),['IAV','RSV\n6884','RSV\n10558','IAV vs\nRSV'],fontsize=9)
    ax.set_yticks(range(len(sub)),sub.gene_symbol,fontsize=8); ax.yaxis.tick_right(); ax.tick_params(length=0,pad=3)
    strip=fig.add_axes([.04+k*.325,.13,.009,.77]); strip.imshow(sub.class_order.to_numpy()[:,None],aspect='auto',interpolation='nearest',cmap=matplotlib.colors.ListedColormap(['#007D73','#B83E3E','#0072B2']),vmin=0,vmax=2); strip.axis('off')
    ax.set_title(f'Rows {start+1}–{end}',fontsize=10)
    for b in [130,167]:
        if start<b<end: ax.axhline(b-start-.5,color='white',lw=1)
fig.legend(handles=[Line2D([],[],marker='s',ls='',color=c,label=f'{n} ({expected_counts[n]})') for n,c in zip(classes,['#007D73','#B83E3E','#0072B2'])],loc='lower center',bbox_to_anchor=(.5,.075),ncol=3,frameon=False)
cax=fig.add_axes([.37,.055,.26,.012]); fig.colorbar(im,cax=cax,orientation='horizontal',ticks=[-vmax,0,vmax],format='%.2f').set_label('log₂FC')
for ext in ['pdf','svg','png','eps','tiff']:
    fig.savefig(OUT/f'Figure2_Full170_Heatmap_v1_1.{ext}',dpi=150 if ext=='eps' else 600,**({'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}))
