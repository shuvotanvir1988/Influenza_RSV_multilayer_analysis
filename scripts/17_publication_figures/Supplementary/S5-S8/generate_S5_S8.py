#!/usr/bin/env python3
"""Redraw supplementary S5–S8 from the verified review archive; no model fitting.
Usage: python generate_S5_S8.py REVIEW_ZIP OUTPUT_DIR
"""
import sys, io, json, hashlib, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.font_manager import fontManager
import fitz
from PIL import Image

src, out = map(Path, sys.argv[1:3]); out.mkdir(parents=True, exist_ok=True)
z=zipfile.ZipFile(src); assert z.testzip() is None
sha=lambda b:hashlib.sha256(b).hexdigest()
reg=pd.read_csv(io.BytesIO(z.read('UPDATED_EVIDENCE_REGISTRY.tsv')),sep='\t').set_index('file')
figreg=pd.read_csv(io.BytesIO(z.read('SUPPLEMENTARY_FIGURE_REGISTRY.tsv')),sep='\t').set_index('figure')
source_records={}
def read(name):
    n=name+'.tsv'; b=z.read('Updated_Evidence/'+n); r=reg.loc[n]
    assert sha(b)==r.sha256,n
    d=pd.read_csv(io.BytesIO(b),sep='\t')
    assert d.shape==(r.rows,r['columns']),n
    source_records[n]={'source':r.source,'sha256':r.sha256,'rows':len(d)}
    return d
def old(sid):
    r=figreg.loc[sid]; b=z.read('Figures/'+Path(r.source).name)
    assert sha(b)==r.sha256
    source_records[Path(r.source).name]={'source':r.source,'sha256':r.sha256}
    return b
bench=read('BENCHMARKING_SENSITIVITY_COMPARISON'); mem=read('IFN_MEMBERSHIP_SENSITIVITY')
ref=read('PLATFORM_REFERENCE_SENSITIVITY'); audit=read('IFN_MEMBERSHIP_ROBUSTNESS_AUDIT')
sen=read('IFN_SENSITIVITY_SUMMARY'); maps=read('MAPPING_SENSITIVITY_SUMMARY')
joint=read('JOINT_ARCHITECTURE_RETENTION'); focus=read('FOCUSED_CANDIDATE_SENSITIVITY')
cov=read('COVARIATE_RETENTION_SUMMARY')
m3=read('M3_ARCHITECTURE_FUNCTIONAL_ENRICHMENT'); m6=read('M6_DEGREE_MATCHED_REGULATORY_ENRICHMENT')
over=read('M6_REGULON_PAIRWISE_OVERLAP'); cell=read('GSE283746_frozen37_celltype_validation_summary_v1.0')
tests=read('FINAL_FUNCTIONAL_REGULATORY_TEST_SUMMARY'); claims=read('FINAL_MANUSCRIPT_CLAIM_REGISTRY')
limits=read('HISTORICAL_EVIDENCE_LIMITATIONS')
b5,b6,b7=[old(x) for x in ('S5','S6','S7')]
assert len(joint)==170 and joint.frozen_gene_symbol.is_unique
assert joint.IFN224_member.sum()==47 and (~joint.IFN224_member & joint.common_background_eligible).sum()==118
assert (mem.IFN224_member+mem.outside_IFN224==mem.evaluated_genes).all()
assert len(focus)==24
assert set(m3.status)=={'TESTED','INSUFFICIENT_COVERAGE'}
assert (m3.status=='TESTED').sum()==63 and len(m3)==81 and m3.FDR05.sum()==0
assert len(m6)==756 and (m6.status=='TESTED').all() and m6.FDR05.sum()==0
assert (m3.loc[m3.status=='TESTED','permutations']==10000).all() and (m6.permutations==10000).all()
assert len(over)==861 and np.allclose(over.Jaccard,over.shared_targets/over.union_targets)
assert np.allclose(over.overlap_coefficient,over.shared_targets/over[['TF1_targets','TF2_targets']].min(axis=1))
memtf=m6[['TF','frozen37','pathogen_biased13']].drop_duplicates()
assert len(memtf)==42 and memtf.frozen37.sum()==37 and memtf.pathogen_biased13.sum()==13 and (memtf.frozen37 & memtf.pathogen_biased13).sum()==8
assert len(cell)==11 and (cell.evaluable==37).all()
font='Arial' if any(f.name=='Arial' for f in fontManager.ttflist) else 'Liberation Sans'
plt.rcParams.update({'font.family':font,'font.size':8,'axes.labelsize':8,'axes.labelweight':'bold','xtick.labelsize':7,'ytick.labelsize':7.2,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'pdf.fonttype':42,'figure.facecolor':'white'})
navy='#1b5170'; blue='#80aeca'; orange='#bd612d'; gray='#697781'; light='#e3e8eb'; teal='#277e80'
def head(f,x,y,l,t):
    f.text(x,y,l,fontsize=12,fontweight='bold',va='top')
    f.text(x+.043,y,t,fontsize=9,fontweight='bold',va='top')
def style(ax,axis='x'):
    ax.grid(axis=axis,color='#e0e6e9',lw=.5);ax.set_axisbelow(True);ax.tick_params(length=2.5,pad=2)
def save(f,p): f.savefig(p);plt.close(f)
def compose(p,base,clips):
    d=fitz.open(base);page=d[0]
    for pdf,clip,target in clips:
        orig=fitz.open(stream=pdf,filetype='pdf')
        page.show_pdf_page(fitz.Rect(*target),orig,0,clip=fitz.Rect(*clip),keep_proportion=True)
        orig.close()
    d.save(p,garbage=4,deflate=True);d.close();Path(base).unlink()
def s5(p):
    f=plt.figure(figsize=(7,8.5))
    head(f,.025,.975,'A','Published-signature mapping sensitivity')
    ax=f.add_axes([.295,.58,.65,.335])
    q=bench[bench.architecture=='ALL_170'].copy()
    assert len(q)==13 and (q.STRICT==q.STRICT_COMMON).all() and (q.STRICT==q.STRICT_PROBE_SENSITIVITY).all()
    q=q.iloc[::-1]
    y=np.arange(len(q)); ax.hlines(y,q.STRICT,q.MAPPED,color=gray,lw=1)
    ax.scatter(q.MAPPED,y,marker='o',facecolors='white',edgecolors=orange,s=23,label='Mapped',zorder=3)
    ax.scatter(q.STRICT,y,marker='o',color=navy,s=12,label='Strict',zorder=4)
    ax.set_yticks(y,q.signature_id.str.replace('_',' ',regex=False));ax.set_xlim(-2,54);ax.set_xlabel('Overlapping frozen genes');style(ax)
    ax.legend(loc='lower right',frameon=False,fontsize=7)
    f.text(.295,.502,'Strict-common and strict-probe counts equal strict counts for all 13 signatures.',fontsize=7,color=gray)
    head(f,.025,.473,'B','IFN reference membership')
    ax=f.add_axes([.195,.285,.30,.157]);m=mem[mem.architecture=='ALL_170']
    yy=np.arange(len(m));ax.barh(yy,m.IFN224_member,color=navy,height=.62,label='IFN224 member');ax.barh(yy,m.outside_IFN224,left=m.IFN224_member,color=blue,height=.62,label='Outside IFN224')
    ax.set_yticks(yy,['Full 170','Common','Probe','Common + probe']);ax.invert_yaxis();ax.set_xlim(0,174);ax.set_xticks([0,50,100,150]);ax.set_xlabel('Genes')
    for i,(_,r) in enumerate(m.iterrows()):
        ax.text(23.5,i,'47',ha='center',va='center',color='white',fontsize=7)
        ax.text(47+r.outside_IFN224/2,i,str(r.outside_IFN224),ha='center',va='center',fontsize=7)
    ax.legend(loc='lower center',bbox_to_anchor=(.45,-.47),ncol=2,frameon=False,fontsize=6.5,columnspacing=.8,handlelength=1)
    head(f,.53,.473,'C','IFN model sensitivity')
    ax=f.add_axes([.72,.285,.25,.157]);models=['IFN_alpha96','IFN_gamma196','IFN_PLATFORM_SPECIFIC'];cons=['flu','rsv6884','rsv10558','flu_vs_rsv']
    q=sen[sen.stratum=='ALL_170'].set_index(['model','contrast'])
    vals=np.array([[q.loc[(m,c),'retention_percent'] for c in cons] for m in models])
    nums=np.array([[q.loc[(m,c),'original_direction_and_FDR_retained'] for c in cons] for m in models])
    den=np.array([[q.loc[(m,c),'original_FDR05'] for c in cons] for m in models])
    ax.imshow(vals,vmin=0,vmax=100,cmap='Blues',aspect='auto')
    ax.set_yticks(range(3),['IFN-α 96','IFN-γ 196','Platform IFN'])
    ax.set_xticks(range(4),['IAV','RSV\n6884','RSV\n10558','IAV vs\nRSV'],fontsize=6.2)
    for i,j in np.ndindex(vals.shape):
        ax.text(j,i,f'{nums[i,j]}/{den[i,j]}',va='center',ha='center',fontsize=6.3,color='white' if vals[i,j]>52 else 'black')
    ax.tick_params(length=0);[sp.set_visible(False) for sp in ax.spines.values()]
    f.text(.56,.235,'Same direction + FDR < 0.05 / originally significant',fontsize=6.7,color=gray)
    head(f,.025,.19,'D','Focused self-exclusion sensitivity')
    ax=f.add_axes([.20,.065,.75,.085])
    ff=focus.copy(); corder=['flu','rsv6884','rsv10558','flu_vs_rsv'];names=['IAV','RSV 6884','RSV 10558','IAV vs RSV']
    for i,c in enumerate(corder):
        a=ff[ff.contrast==c]
        for j,(_,r) in enumerate(a.iterrows()):
            ax.scatter(r.self_exclusion_logFC_change,i+(j-2.5)*.10,s=15,color=orange if r.reference_feature_excluded else navy,zorder=3)
    ax.axvline(0,color=gray,lw=.7);ax.set_yticks(range(4),names);ax.invert_yaxis();ax.set_xlabel('Self-exclusion − primary logFC');style(ax)
    f.text(.2,.012,'Orange: reference feature excluded; blue: not in reference score.',fontsize=6.8,color=gray)
    save(f,p)

def s7(p):
    f=plt.figure(figsize=(7,8.5))
    head(f,.025,.975,'A','Extended regulator activity')
    head(f,.515,.975,'B','Target coverage')
    f.text(.025,.607,'Historical frozen 37-regulator analysis; • denotes the eight shared with the 13-regulator set.',fontsize=7,color=gray)
    head(f,.025,.565,'C','Regulon overlap')
    ax=f.add_axes([.21,.305,.26,.218]);q=over.nlargest(12,'Jaccard').iloc[::-1];y=np.arange(len(q))
    ax.barh(y,q.Jaccard,color=navy,height=.58)
    ax.set_yticks(y,q.TF1+' / '+q.TF2,fontsize=6.8);ax.set_xlim(0,.63);ax.set_xlabel('Jaccard index');style(ax)
    head(f,.515,.565,'D','Cell-type regulatory support')
    ax=f.add_axes([.70,.305,.27,.218]);q=cell.sort_values('cell_type',ascending=False);y=np.arange(len(q))
    ax.scatter(q.direction_concordant,y,marker='o',color=navy,s=18,label='Direction concordant')
    ax.scatter(q.FDR_support,y,marker='s',color=orange,s=18,label='FDR support')
    ax.set_yticks(y,q.cell_type,fontsize=6.4);ax.set_xlim(0,38);ax.set_xticks([0,10,20,30,37]);ax.set_xlabel('Regulators (37 evaluable)');style(ax)
    ax.legend(loc='upper center',bbox_to_anchor=(.5,-.22),frameon=False,fontsize=6.6)
    f.text(.025,.215,'42 unique regulators: 29 frozen-only, 8 shared, 5 pathogen-biased-only.',fontsize=8,fontweight='bold',color=navy)
    f.text(.025,.185,'861 pairwise comparisons; top 12 displayed by Jaccard index.',fontsize=7.5)
    f.text(.025,.147,'Cell-type concordance and FDR support are separate counts; neither establishes causation.',fontsize=7.2,color=gray)
    f.text(.025,.115,'Historical bulk RNA-seq: 10/37 directionally concordant; 0/37 FDR-supported.',fontsize=7.2,color=gray)
    base=p.with_suffix('.base.pdf');save(f,base)
    # Crop the two top historical plots as vector artwork, not values digitized from a plot.
    compose(p,base,[(b6,(85,48,1559,600),(15,33,492,234))])

contexts=[('IAV_LI2020','Secondary screen','screen p','flu')]
for c in ['rsv6884','rsv10558']:
 for sh in ['early_infection_screen_MAGeCK','viability_screen_MAGeCK']:
  for score in ['neg|p-value','pos|p-value']:contexts.append(('RSV_SUNSHINE2025',sh,score,c))
def ctxname(t):
    return 'IAV' if t[0]=='IAV_LI2020' else ('Early' if t[1].startswith('early') else 'Viability')+' '+('−' if t[2].startswith('neg') else '+')+' '+t[3][3:]
def s8(p):
    f=plt.figure(figsize=(7,8.5))
    head(f,.025,.975,'A','Historical IAV pathway enrichment')
    f.text(.07,.942,'32/56 pathways FDR < 0.05 (historical rank-enrichment method)',fontsize=7.5,color=gray)
    head(f,.025,.585,'B','Historical domain enrichment')
    f.text(.075,.555,'6/7 domains FDR < 0.05',fontsize=7.5,color=gray)
    head(f,.515,.585,'C','Matched architecture enrichment')
    ax=f.add_axes([.65,.33,.31,.195])
    q=m3[m3.status=='TESTED']
    cats=['ALL170','Shared core','Influenza-amplified','STRICT118_OUTSIDE_IFN224'];labels=['All 170','Shared core','IAV amplified','Strict 118']
    for i,cat in enumerate(cats):
        for j,scope in enumerate(['ALL','EXCLUDE_IFN224']):
            r=q[(q.gene_set==cat)&(q.scope==scope)]
            if not len(r):continue
            ax.scatter(r.enrichment_ratio,np.repeat(i+(-.12 if j==0 else .12),len(r)),s=15,marker='o' if j==0 else '^',color=navy if j==0 else orange,alpha=.85)
    ax.axvline(1,color=gray,lw=.7);ax.set_yticks(range(4),labels,fontsize=6.6);ax.invert_yaxis();ax.set_xlabel('Enrichment ratio');style(ax);assert q.enrichment_ratio.between(.45,1.32).all();ax.set_xlim(.45,1.32)
    f.text(.54,.265,'0/63 tested significant; 18 insufficient coverage\n(RSV-amplified group).',fontsize=7,color=gray)
    head(f,.025,.235,'D','Degree-matched regulon enrichment')
    ax=f.add_axes([.19,.055,.77,.144])
    for i,ctx in enumerate(contexts):
        for j,scope in enumerate(['ALL','EXCLUDE_IFN224']):
            d=m6[(m6.source==ctx[0])&(m6.sheet==ctx[1])&(m6.score==ctx[2])&(m6.contrast==ctx[3])&(m6.scope==scope)]
            assert len(d)==42
            x=d.enrichment_ratio.to_numpy();y=i*2+j*.63
            # Box = 25th–75th percentile; line = median; whiskers are observed min/max.
            lo,med,hi=np.percentile(x,[25,50,75]); cc=navy if j==0 else orange
            ax.hlines(y,x.min(),x.max(),color=cc,lw=.6); ax.plot([lo,hi],[y,y],color=cc,lw=2.1,solid_capstyle='butt');ax.scatter(med,y,marker='|',s=22,color='white',zorder=3)
    ax.set_yticks([2*i+.315 for i in range(9)],[ctxname(c) for c in contexts],fontsize=6.7);ax.invert_yaxis();ax.axvline(1,color=gray,lw=.7);ax.set_xlabel('Enrichment ratio');style(ax);assert m6.enrichment_ratio.between(.73,1.27).all();ax.set_xlim(.73,1.27)
    f.text(.54,.207,'0/756 FDR < 0.05; 10,000 permutations/test',fontsize=7,color=gray)
    f.text(.06,.012,'Blue: all eligible genes; orange: exclude IFN224. Historical and matched tests use different nulls.',fontsize=6.7,color=gray)
    base=p.with_suffix('.base.pdf');save(f,base)
    compose(p,base,[(b7,(715,72,1958,631),(12,51,492,246)),(b7,(0,919,775,1452),(5,291,246,440))])

names={'S5':'FigureS5_SUBMISSION_IFN_benchmarking_sensitivity','S6':'FigureS6_SUBMISSION_composition_robustness','S7':'FigureS7_SUBMISSION_extended_regulatory_architecture','S8':'FigureS8_SUBMISSION_CRISPR_matched_enrichment'}
rec=[]
for sid,name in names.items():
    folder=out/sid;folder.mkdir(exist_ok=True);p=folder/(name+'.pdf')
    if sid=='S5':s5(p)
    elif sid=='S6':p.write_bytes(b5)
    elif sid=='S7':s7(p)
    else:s8(p)
    doc=fitz.open(p);assert len(doc)==1;p0=doc[0]
    (folder/(name+'.svg')).write_text(p0.get_svg_image(text_as_path=True))
    scale=4200/p0.rect.width; pix=p0.get_pixmap(matrix=fitz.Matrix(scale,scale),colorspace=fitz.csRGB,alpha=False)
    im=Image.frombytes('RGB',(pix.width,pix.height),pix.samples)
    im.save(folder/(name+'.png'),dpi=(600,600),optimize=True)
    im.save(folder/(name+'.tiff'),dpi=(600,600),compression='tiff_lzw')
    for e in ('png','tiff'):
        with Image.open(folder/(name+'.'+e)) as im2:
            assert im2.mode=='RGB' and im2.size==im.size and all(abs(v-600)<.01 for v in im2.info['dpi'])
            if e=='tiff':assert im2.tag_v2[259]==5
    entries={i.suffix[1:]:{'file':i.name,'bytes':i.stat().st_size,'sha256':sha(i.read_bytes())} for i in folder.glob(name+'.*')}
    assert len(entries)==4 and all(x['bytes']<15000000 for x in entries.values())
    rec.append({'figure':sid,'panels':4,'raster_pixels':list(im.size),'exports':entries,'retained_original_pdf':sid=='S6'})
    doc.close()
    print(sid,im.size,'PASS')
tables=out/'Source_evidence';tables.mkdir(exist_ok=True)
for n in source_records:
    if n.endswith('.tsv'): (tables/n).write_bytes(z.read('Updated_Evidence/'+n))
    elif n.endswith('.pdf'): (tables/n).write_bytes(z.read('Figures/'+n))
(out/'AUDIT_AND_ARTWORK_REGISTRY.json').write_text(json.dumps({'status':'TECHNICAL_PASS_VISUAL_REVIEW_PENDING','source_registry_records_verified':len(source_records),'source_records':source_records,'rendering_font':font,'new_statistical_models':0,'M3_tested':63,'M3_insufficient_coverage':18,'M3_FDR05':0,'M6_tested':756,'M6_FDR05':0,'overlap_pairs':861,'regulators':[37,13,8,42],'historical_pdf_panels':'S6 original PDF; S7 A/B and S8 A/B vector crops with historical plot geometry; historical numerical data not independently reconstructed','github_synchronized':False,'artwork':rec},indent=2)+'\n')
