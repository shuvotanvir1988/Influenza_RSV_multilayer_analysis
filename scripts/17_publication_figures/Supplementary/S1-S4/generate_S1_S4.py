#!/usr/bin/env python3
"""Prepare four supplementary figures from frozen, checksum-verified sources.
Usage: python generate_S1_S4.py ORIGINAL_REVIEW_ZIP SOURCE_AUDIT_ZIP OUTPUT
No model fitting, gene selection changes or statistical refitting.
"""
import hashlib, io, json, csv, sys, zipfile, shutil
from pathlib import Path
import numpy as np
import pandas as pd
import fitz
from PIL import Image
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
from matplotlib.font_manager import fontManager

review, audit, output = map(Path, sys.argv[1:4])
output.mkdir(parents=True, exist_ok=True)
sha = lambda b: hashlib.sha256(b).hexdigest()
z=zipfile.ZipFile(review); a=zipfile.ZipFile(audit)
assert z.testzip() is None and a.testzip() is None
registry={r['figure']:r for r in csv.DictReader(io.StringIO(z.read('SUPPLEMENTARY_FIGURE_REGISTRY.tsv').decode()),delimiter='\t')}
available=set(a.namelist())
verified=[]; omitted=[]
for manifest in sorted(n for n in available if n.endswith('SHA256SUMS.txt') or n.endswith('/OUTPUT_SHA256.txt')):
    parent=Path(manifest).parent
    if parent.name=='provenance': parent=parent.parent
    for line in a.read(manifest).decode().splitlines():
        digest,rel=line.split(maxsplit=1)
        name=str(parent/rel)
        if name in available: data=a.read(name)
        elif rel.startswith('figures/') and rel.endswith('.pdf'):
            data=z.read('Figures/'+Path(rel).name)
        else:
            omitted.append(name); continue
        assert sha(data)==digest, name
        verified.append(dict(path=name,sha256=digest))
def file(suffix):
    matches=[n for n in available if n.endswith('/'+suffix)]
    assert len(matches)==1,(suffix,matches)
    return matches[0]
def tab(suffix):
    return pd.read_csv(io.BytesIO(a.read(file(suffix))),sep='\t',compression='gzip' if suffix.endswith('.gz') else None)
def put_sources(sid, folder):
    for name in sorted(available):
        if '/Figure'+sid+'_' in name and '/tables/' in name:
            target=folder/'tables'/Path(name).name
            target.parent.mkdir(exist_ok=True); target.write_bytes(a.read(name))
        if '/Figure'+sid+'_' in name and '/scripts/' in name:
            target=folder/'historical_producer'/Path(name).name
            target.parent.mkdir(exist_ok=True); target.write_bytes(a.read(name))
# Scientific checks (no new models).
counts={}
for p,n in [('GPL6884',205),('GPL10558',36)]:
    pc=tab('FigureS1_'+p+'_PCA_source.tsv')
    qc=tab('FigureS1_'+p+'_sample_statistics_source.tsv')
    assert len(pc)==len(qc)==n
    assert pc['sample'].is_unique and qc['sample'].is_unique
    assert pc.set_index('sample').harmonized_group.sort_index().equals(qc.set_index('sample').harmonized_group.sort_index())
    counts[p]=pc.harmonized_group.value_counts().to_dict()
s2summary=tab('FigureS2_panelD_global_sensitivity_summary.tsv')
correlations={}
for f,x,y,label in [
 ('FigureS2_panelA_Influenza_adjusted_vs_unadjusted.tsv','adjusted_logFC','unadjusted_logFC','GPL6884 Influenza adjusted vs unadjusted'),
 ('FigureS2_panelB_Influenza_vs_RSV_adjusted_vs_unadjusted.tsv','adjusted_logFC','unadjusted_logFC','GPL6884 Influenza-vs-RSV adjusted vs unadjusted'),
 ('FigureS2_panelC_Influenza_vs_RSV_age_sensitivity.tsv','primary_logFC','age_restricted_logFC','GPL6884 Influenza-vs-RSV primary vs age-restricted')]:
    q=tab(f); assert len(q)==25440
    calc=[q[x].corr(q[y],method=m) for m in ('pearson','spearman')]
    old=s2summary.set_index('analysis').loc[label,['pearson_logFC','spearman_logFC']].astype(float).to_numpy()
    assert np.allclose(calc,old,atol=1e-10,rtol=0)
    correlations[label]=calc
der=tab('FigureS3_derivation_source.tsv').set_index('metric').value
arch=tab('FigureS3_frozen170_source.tsv')
amp=tab('FigureS3_panelD_frozen37_influenza_amplification.tsv').sort_values('amplification_logFC')
assert len(arch)==170 and arch.gene_symbol.is_unique
assert arch.architecture_class.value_counts().to_dict()=={'Shared core':130,'Influenza-amplified':37,'RSV-amplified':3}
assert len(amp)==37 and set(amp.gene_symbol)==set(arch.loc[arch.architecture_class=='Influenza-amplified','gene_symbol'])
assert np.allclose(amp.amplification_logFC,amp.flu_logFC-amp.rsv6884_logFC,atol=1e-12)
assert [der[k] for k in ['shared_GPL6884_total','shared_GPL6884_crossplatform_evaluable','shared_GPL6884_RSV_replicated','shared_replicated_direct_not_significant','shared_replicated_direct_significant']]==[1735,1544,170,130,40]
h=tab('FigureS4_panelA_significant_Hallmark.tsv')
r=tab('FigureS4_panelB_representative_Reactome.tsv')
c=tab('FigureS4_panelC_recurrent_leading_edge_genes.tsv')
d=tab('FigureS4_panelD_theme_robustness.tsv')
g=tab('VERIFIED_COMPLETE_GSEA_RESULTS.tsv.gz')
for df,col,n in [(h,'Hallmark',25),(r,'Reactome',10)]:
    ref=g[(g.contrast=='IAV_vs_Healthy')&(g.collection==col)].set_index('pathway')
    assert len(df)==n and df.pathway.is_unique and (df.padj<.05).all()
    if col=='Hallmark': assert set(df.pathway)==set(ref[ref.padj<.05].index)
    q=ref.loc[df.pathway]
    for k in ['NES','padj','pval','ES','size']:
        assert np.array_equal(df[k].to_numpy(),q[k].to_numpy()),(col,k)
    assert np.array_equal(df.leadingEdge.to_numpy(),q.leadingEdge.to_numpy())
historical=tab('RECOVERED_Figure3_SUBMISSION_v4_leading_edge_recurrence.tsv').set_index('leading_edge_gene')
ci=c[c.theme=='Interferon']
assert len(c)==15 and len(d)==5
assert (c.contrast=='Influenza_GPL6884').all() and (d.contrast=='Influenza_GPL6884').all()
assert np.array_equal(ci.pathways_containing_gene.to_numpy(),historical.loc[ci.leading_edge_gene].pathways_containing_gene.to_numpy())
assert np.allclose(ci.median_pathway_NES,historical.loc[ci.leading_edge_gene].median_pathway_NES,atol=1e-12)
assert np.allclose(d.significant_fraction,d.significant_FDR05/d.pathways,atol=1e-12)
# Style at final physical dimensions.
font='Arial' if any(f.name=='Arial' for f in fontManager.ttflist) else 'Liberation Sans'
plt.rcParams.update({'font.family':font,'font.size':8,'axes.labelsize':8,'axes.labelweight':'bold','xtick.labelsize':7.5,'ytick.labelsize':7.5,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'pdf.fonttype':42,'svg.fonttype':'none','figure.facecolor':'white','savefig.facecolor':'white'})
navy='#1b5170'; orange='#bd612d'; gray='#697781'
def title(fig,x,y,letter,heading):
    fig.text(x,y,letter,fontweight='bold',fontsize=12,va='top')
    fig.text(x+.042,y,heading,fontweight='bold',fontsize=9,va='top')
def style(ax):
    ax.tick_params(axis='both',length=2.5,width=.6,pad=2)
    ax.grid(axis='x',color='#e4e8eb',linewidth=.5)
    ax.set_axisbelow(True)
def export_fig(fig,pdf):
    fig.savefig(pdf)
    plt.close(fig)
# New plot of original A/D data, no additional candidate selection.
def figure3(pdf):
    fig=plt.figure(figsize=(7,5.35))
    title(fig,.025,.975,'A','Derivation of the replicated architecture')
    title(fig,.50,.975,'B','Influenza amplification')
    ax=fig.add_axes([.04,.12,.43,.78]);ax.axis('off')
    items=[(.77,'1,735','Shared on GPL6884'),(.53,'1,544','Cross-platform evaluable'),(.29,'170','Cross-platform replicated')]
    for y,num,lbl in items:
        ax.add_patch(FancyBboxPatch((.08,y),.84,.16,boxstyle='round,pad=0.012',ec=navy,fc='#eef5f8',lw=.9))
        ax.text(.5,y+.106,num,ha='center',va='center',fontsize=13,fontweight='bold',color=navy)
        ax.text(.5,y+.039,lbl,ha='center',va='center',fontsize=7.5)
    for y in [.77,.53]:
        ax.annotate('',xy=(.5,y-.08),xytext=(.5,y),arrowprops=dict(arrowstyle='->',lw=.8,color=gray))
    for x,num,lbl in [(.04,'130','Shared core'),(.53,'40','Directly divergent')]:
        ax.add_patch(FancyBboxPatch((x,.02),.43,.16,boxstyle='round,pad=.012',ec=navy,fc='white',lw=.8))
        ax.text(x+.215,.125,num,ha='center',va='center',fontsize=12,fontweight='bold',color=navy)
        ax.text(x+.215,.052,lbl,ha='center',va='center',fontsize=7.5)
        ax.annotate('',xy=(x+.215,.18),xytext=(.5,.29),arrowprops=dict(arrowstyle='->',lw=.8,color=gray))
    b=fig.add_axes([.51,.15,.30,.75]); vals=amp.amplification_logFC.to_numpy();y=np.arange(37)
    b.hlines(y,0,vals,color='#e1a078',lw=.65);b.scatter(vals,y,s=10,color=orange,zorder=3)
    b.set_xlim(0,2.3);b.set_ylim(-1,37);b.set_yticks([]);b.set_xlabel('Comparative ΔlogFC')
    style(b); b.spines['left'].set_visible(False)
    for idx,(_, row) in enumerate(amp.tail(12).iterrows(),start=25):
        b.annotate(row.gene_symbol,xy=(row.amplification_logFC,idx),xytext=(2.4,idx),ha='left',va='center',fontsize=7.5,annotation_clip=False,arrowprops=dict(arrowstyle='-',color='#9ba1a4',lw=.45,shrinkA=2,shrinkB=2))
    fig.text(.51,.045,'All 37 genes; 12 largest effects labeled.\nΔlogFC = IAV vs control − RSV vs control.',fontsize=7.2,va='bottom')
    export_fig(fig,pdf)
def figure4(pdf):
    fig=plt.figure(figsize=(7,8.5))
    title(fig,.025,.975,'A','Significant Hallmark programs')
    title(fig,.53,.975,'B','Representative Reactome programs')
    title(fig,.53,.635,'C','Recurrent leading-edge genes')
    title(fig,.025,.255,'D','Biological-theme robustness')
    A=fig.add_axes([.254,.325,.244,.607])
    B=fig.add_axes([.76,.697,.217,.235])
    C=fig.add_axes([.72,.325,.257,.268])
    D=fig.add_axes([.255,.067,.65,.145])
    # A/B retain original ordering, values, and positive/negative direction.
    for ax,df,isbar in [(A,h,False),(B,r,True)]:
        df=df.sort_values('NES')
        y=np.arange(len(df));col=[orange if v>0 else gray for v in df.NES]
        if isbar: ax.barh(y,df.NES,color=col,height=.68)
        else:
            ax.hlines(y,0,df.NES,color=col,lw=.8);ax.scatter(df.NES,y,color=col,s=13,zorder=3)
        labels=df.display.str.replace('Signaling','signaling',regex=False)
        ax.set_yticks(y,labels);ax.set_xlabel('NES');ax.axvline(0,color='#b6bcc0',lw=.7)
        ax.set_xlim(-4,4) if isbar else ax.set_xlim(-2,3.7)
        ax.set_xticks([-4,-2,0,2,4] if isbar else [-2,0,2])
        style(ax)
        if isbar:
            for k,v in enumerate(df.NES):
                ax.text(v+(.09 if v<0 else -.09),k,f'{v:.2f}',va='center',ha='left' if v<0 else 'right',color='white',fontsize=7,fontweight='bold')
    colors={'Interferon':orange,'Antigen_Presentation':'#7469a3','Translation':gray,'Neutrophil_Myeloid':'#278575','Metabolism':'#ad8235'}
    cc=c.sort_values(['theme','pathways_containing_gene','leading_edge_gene'])
    y=np.arange(len(cc));cols=[colors[t] for t in cc.theme]
    C.hlines(y,0,cc.pathways_containing_gene,color=cols,lw=.75);C.scatter(cc.pathways_containing_gene,y,c=cols,s=13,zorder=3)
    C.set_yticks(y,cc.leading_edge_gene);C.set_xlim(0,12);C.set_xticks([0,4,8,12]);C.set_xlabel('Pathways containing gene');style(C)
    handles=[Line2D([0],[0],marker='o',ls='',color=colors[t],markersize=4,label=l) for t,l in [('Interferon','IFN'),('Antigen_Presentation','Antigen presentation'),('Translation','Translation')]]
    C.legend(handles=handles,loc='lower center',bbox_to_anchor=(.44,1.025),ncol=3,fontsize=6.6,frameon=False,handletextpad=.35,columnspacing=.65,borderaxespad=0)
    dd=d.iloc[::-1]; y=np.arange(len(dd))
    D.barh(y,dd.significant_fraction,color=[colors[t] for t in dd.theme],height=.6)
    D.set_yticks(y,[t.replace('_',' ').replace('Neutrophil Myeloid','Neutrophil / myeloid') for t in dd.theme])
    D.set_xlim(0,1.08);D.set_xticks([0,.25,.5,.75,1]);D.set_xlabel('Fraction of pathways significant (FDR < 0.05)');style(D)
    for i,(_,row) in enumerate(dd.iterrows()):
        D.text(row.significant_fraction+.018,i,f'{row.significant_FDR05}/{row.pathways}; max recurrence {row.maximum_pathway_recurrence}×',ha='left',va='center',fontsize=7)
    D.set_xlim(0,1.35)
    export_fig(fig,pdf)
names={'S1':'FigureS1_SUBMISSION_discovery_QC','S2':'FigureS2_SUBMISSION_DE_robustness','S3':'FigureS3_SUBMISSION_extended_gene_architecture','S4':'FigureS4_SUBMISSION_extended_pathways'}
records=[]
for sid,name in names.items():
    folder=output/sid
    folder.mkdir(exist_ok=True)
    pdf=folder/(name+'.pdf'); orig=z.read('Figures/'+Path(registry[sid]['source']).name)
    assert sha(orig)==registry[sid]['sha256']
    if sid=='S3': figure3(pdf)
    elif sid=='S4': figure4(pdf)
    else: pdf.write_bytes(orig)
    doc=fitz.open(pdf); page=doc[0]
    svg=folder/(name+'.svg');svg.write_text(page.get_svg_image(text_as_path=True))
    ratio=4200/page.rect.width
    pix=page.get_pixmap(matrix=fitz.Matrix(ratio,ratio),colorspace=fitz.csRGB,alpha=False)
    im=Image.frombytes('RGB',(pix.width,pix.height),pix.samples)
    im.save(folder/(name+'.png'),dpi=(600,600),optimize=True)
    im.save(folder/(name+'.tiff'),dpi=(600,600),compression='tiff_lzw')
    for ext in ['png','tiff']:
        with Image.open(folder/(name+'.'+ext)) as img:
            assert img.mode=='RGB' and img.size==im.size
            assert all(abs(v-600)<.01 for v in img.info['dpi'])
            if ext=='tiff': assert img.tag_v2[259]==5
            img.load()
    record=dict(figure=sid,source_pdf_sha256=registry[sid]['sha256'],source_pdf_original_preserved=sid in ('S1','S2'),panels=2 if sid=='S3' else 4,width_inches=7,raster_pixels=list(im.size),dpi=600,exports={p.suffix[1:]:dict(file=p.name,sha256=sha(p.read_bytes()),bytes=p.stat().st_size) for p in sorted(folder.glob(name+'.*'))})
    assert all(x['bytes']<15000000 for x in record['exports'].values())
    records.append(record); put_sources(sid,folder)
    print(sid,im.size,'PASS')
    doc.close()
report=dict(status='SOURCE_AND_TECHNICAL_VERIFICATION_PASS',source_manifest_records_verified=len(verified),source_manifest_records_not_supplied=omitted,verified_source_records=verified,QC_group_counts=counts,DE_sensitivity_correlations=correlations,architecture_counts=arch.architecture_class.value_counts().to_dict(),S4_Hallmark_exact=25,S4_Reactome_exact=10,S4_IFN_recurrence_crosschecked=5,S4_other_recurrence_and_theme_summary='Preserved checksum-verified historical tables; full theme-membership sources not independently recomputed',new_models=0,artwork=records,visual_acceptance='PENDING_USER_REVIEW',github_synchronized=False,rendering_font=font)
(output/'AUDIT_AND_ARTWORK_REGISTRY.json').write_text(json.dumps(report,indent=2)+'\n')
