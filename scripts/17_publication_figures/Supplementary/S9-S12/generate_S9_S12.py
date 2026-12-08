#!/usr/bin/env python3
"""Build revised supplementary artwork only; no statistical fitting or model retraining.
Usage: python generate_S9_S12.py inputs Artwork
"""
import sys, csv, io, json, hashlib, zipfile
from pathlib import Path
import fitz
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager
from PIL import Image

inp,out=map(Path,sys.argv[1:3]);out.mkdir(parents=True,exist_ok=True)
z=zipfile.ZipFile(inp/'Influenza_Paper1_Supplementary_Review.zip')
assert z.testzip() is None
sha=lambda b:hashlib.sha256(b).hexdigest()
figreg={r['figure']:r for r in csv.DictReader(io.StringIO(z.read('SUPPLEMENTARY_FIGURE_REGISTRY.tsv').decode()),delimiter='\t')}
tabreg={r['file']:r for r in csv.DictReader(io.StringIO(z.read('UPDATED_EVIDENCE_REGISTRY.tsv').decode()),delimiter='\t')}
records={}
def historical(sid):
    r=figreg[sid]; n=Path(r['source']).name; b=z.read('Figures/'+n)
    assert sha(b)==r['sha256']
    records[n]={'source':r['source'],'sha256':sha(b),'verification':'historical registry match'}
    return b
def table(n):
    r=tabreg[n]; b=z.read('Updated_Evidence/'+n)
    assert sha(b)==r['sha256']
    records[n]={'source':r['source'],'sha256':sha(b),'verification':'evidence registry match'}
    return list(csv.DictReader(io.StringIO(b.decode()),delimiter='\t'))
def neural(n,h,size):
    b=(inp/n).read_bytes()
    assert sha(b)==h and len(b)==size
    records[n]={'source':'results/neural_network/final_release/NN_FIGURE_PACKAGE_v1.3/figures/'+n,
                'sha256':h,'verification':'uploaded PDF identity and recovered file size; local frozen manifest verification required before release'}
    return b
p8,p10,p11=[historical(sid) for sid in ('S8','S10','S11')]
nn11=neural('NN_Supplementary_Figure_Candidate_v1.3.pdf','5f0b5f08d63d37cf3bddda79e6f1f112ed8f426793fd8ca0c9c50c35196479f1',32270)
nn12=neural('NN_Supplementary_Attribution_v1.3.pdf','a278d6d006543dd8f8e68f58e9facb15b745c308172ca7dcd2aa8d0b59128970',26596)
protein=table('Influenza-P01_frozen84_validation_summary_v1.0.tsv')
q=next(r for r in protein if r['group']=='ALL_84')
assert [int(q[k]) for k in ['n_genes','n_direction_concordant','concordant_FDR','discordant_FDR']]==[84,54,22,6]
exact=next(r for r in protein if r['group']=='EXACT_SYMBOL_ONLY')
assert [int(exact[k]) for k in ['n_genes','n_direction_concordant']]==[79,53]
# Historical layer counts are explicitly printed in source PDF (not digitized positions).
with fitz.open(stream=p8,filetype='pdf') as doc:
    t=doc[0].get_text()
    for x in ('54/84 (64.3%)','39/52 (75.0%)','36/37 (97.3%)','FDR: 22 concordant / 6 discordant','FDR: 13 concordant / 3 discordant','FDR: 8 concordant / 0 discordant'):
        assert x in t,x
with fitz.open(stream=p10,filetype='pdf') as doc:
    t=doc[0].get_text();assert 'No test survived FDR correction' in t
with fitz.open(stream=p11,filetype='pdf') as doc:
    t=doc[0].get_text();assert 'Robustness to gene-detection filtering' in t
font='Arial' if any(f.name=='Arial' for f in fontManager.ttflist) else 'Liberation Sans'
plt.rcParams.update({'font.family':font,'font.size':8,'axes.labelsize':8,'axes.labelweight':'bold','xtick.labelsize':7,'ytick.labelsize':7,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'pdf.fonttype':42,'figure.facecolor':'white'})
navy='#1b5170';blue='#80aeca';orange='#bd612d';gray='#697781'
def head(f,x,y,l,t):
    f.text(x,y,l,fontsize=12,fontweight='bold',va='top')
    f.text(x+.04,y,t,fontsize=9,fontweight='bold',va='top')
def compose(f,p,clips):
    base=p.with_suffix('.base.pdf');f.savefig(base);plt.close(f)
    d=fitz.open(base);page=d[0]
    for pdf,clip,target in clips:
        orig=fitz.open(stream=pdf,filetype='pdf')
        page.show_pdf_page(fitz.Rect(*target),orig,0,clip=fitz.Rect(*clip),keep_proportion=True)
        orig.close()
    d.save(p,garbage=4,deflate=True);d.close();base.unlink()
def s9(p):
    f=plt.figure(figsize=(7,8.5))
    head(f,.02,.975,'A','Proteomic support across domains')
    head(f,.52,.975,'B','Concordance across layers')
    ax=f.add_axes([.633,.66,.32,.24])
    counts=np.array([54,39,36]);den=np.array([84,52,37]);confirmed=np.array([22,13,8])
    yy=np.arange(3)
    ax.barh(yy,counts/den,color=blue,height=.55)
    ax.barh(yy,confirmed/den,color=navy,height=.55)
    ax.set_yticks(yy,['Genes','Pathways','Regulatory\nprograms']);ax.invert_yaxis();ax.set_xlim(0,1.04)
    ax.set_xticks([0,.5,1],['0','50','100']);ax.set_xlabel('Direction concordant (%)')
    for i,(n,d) in enumerate(zip(counts,den)):
        ax.text(n/d-.025,i,f'{n}/{d}',ha='right',va='center',fontsize=7,color='black',fontweight='bold')
    ax.legend(['Direction concordant','Concordant and FDR < 0.05'],loc='upper center',bbox_to_anchor=(.4,-.22),frameon=False,fontsize=6.7)
    f.text(.52,.50,'FDR-supported discordant: 6, 3, 0, respectively.\nExact-symbol gene subset: 53/79 concordant.',fontsize=6.8,color=gray)
    head(f,.02,.45,'C','External RNA–protein correspondence')
    head(f,.52,.45,'D','Molecular magnitude and dependency')
    f.text(.03,.025,'Historical cross-model comparisons; concordance and dependency are distinct. No causal mechanism established.',fontsize=6.6,color=gray)
    compose(f,p,[(p8,(0,735,705,1322),(5,44,250,270)),
                 (p10,(825,64,1480,565),(8,355,250,570)),
                 (p10,(0,697,685,1178),(256,355,499,570))])
def s10(p):
    # Keep all five cell contexts, including negative and non-significant findings.
    f=plt.figure(figsize=(7,3.8))
    head(f,.02,.96,'A','Influenza single-cell correspondence')
    head(f,.52,.96,'B','Detection-filtering sensitivity')
    f.text(.04,.035,'Historical IAV effect comparisons; not independent IFN-conditional replication.',fontsize=7,color=gray)
    compose(f,p,[(p11,(0,65,777,552),(5,30,252,242)),
                 (p11,(798,65,1575,552),(254,30,499,242))])
names={
'S9':'FigureS9_SUBMISSION_extended_molecular_proteomic_evidence',
'S10':'FigureS10_SUBMISSION_influenza_single_cell_localization',
'S11':'FigureS11_SUBMISSION_neural_network_robustness',
'S12':'FigureS12_SUBMISSION_neural_network_pathway_attribution'}
art=[]
for sid,n in names.items():
    folder=out/sid;folder.mkdir(exist_ok=True);p=folder/(n+'.pdf')
    if sid=='S9':s9(p)
    elif sid=='S10':s10(p)
    elif sid=='S11':p.write_bytes(nn11)
    else:p.write_bytes(nn12)
    with fitz.open(p) as d:
        assert len(d)==1
        page=d[0];(folder/(n+'.svg')).write_text(page.get_svg_image(text_as_path=True))
        sc=4200/page.rect.width;pix=page.get_pixmap(matrix=fitz.Matrix(sc,sc),colorspace=fitz.csRGB,alpha=False)
        im=Image.frombytes('RGB',(pix.width,pix.height),pix.samples)
        im.save(folder/(n+'.png'),dpi=(600,600),optimize=True)
        im.save(folder/(n+'.tiff'),dpi=(600,600),compression='tiff_lzw')
        for ext in ('png','tiff'):
            with Image.open(folder/(n+'.'+ext)) as r:
                assert r.mode=='RGB' and r.size==im.size and all(abs(v-600)<.01 for v in r.info['dpi'])
                if ext=='tiff':assert r.tag_v2[259]==5
        entries={i.suffix[1:]:{'file':i.name,'bytes':i.stat().st_size,'sha256':sha(i.read_bytes())} for i in folder.glob(n+'.*')}
        assert len(entries)==4 and all(v['bytes']<15000000 for v in entries.values())
        art.append({'figure':sid,'panels':{'S9':4,'S10':2,'S11':4,'S12':1}[sid],'raster_pixels':list(im.size),'source_pdf_byte_identical':sid in ['S11','S12'],'exports':entries})
        print(sid,im.size,'PASS')
(out/'AUDIT_AND_ARTWORK_REGISTRY.json').write_text(json.dumps({
'status':'TECHNICAL_PASS_VISUAL_REVIEW_PENDING','sources':records,'source_registry_records_verified':4,
'neural_pdf_uploaded_identity_verified':2,'neural_frozen_manifest_verification_pending':True,
'new_statistical_models':0,'new_model_training':0,'rendering_font':font,
'historical_numerical_plotting_tables_not_independently_recovered':True,
'superseded_historical_priority_ranking_excluded':True,'artwork':art},indent=2)+'\n')
