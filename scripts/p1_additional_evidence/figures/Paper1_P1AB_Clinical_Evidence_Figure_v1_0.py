#!/usr/bin/env python3
"""Render P1-N1 candidate clinical evidence figure from the immutable P1-A/B G4 release.
No regression, hypothesis test, gene selection or alteration of input evidence.
Exports editable SVG, vector PDF, 600 dpi PNG, and a smaller QA preview.
"""
import argparse, datetime as dt, hashlib, json, re, shutil, sys
from pathlib import Path, PurePosixPath
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

BLUE="#2357A5"; TEAL="#007F78"; DARK="#17212C"; MUTED="#4E5B66"; GRID="#DFE5EA"
GENES="EIF2AK2 HERC6 MX1 PARP12 PRIC285 SAMD9L TIMD4 TRIM25 USP18 XAF1".split()
A_MODELS=[
    ("unadjusted","Unadjusted"),("demographic_time_adjusted","Age, sex, illness day"),
    ("PRIMARY_adjusted","Primary + IFN"),("bacterial_complete_same_model","Complete cases, same model"),
    ("bacterial_adjusted","Complete cases + bacteria"),("H1N1_only","H1N1 only")]
B_MODELS=[
    ("unadjusted","Unadjusted"),("demographic_adjusted","Age, sex"),
    ("PRIMARY_adjusted","Primary + IFN"),("source_age_gt18_sensitivity","Age >18 years")]

def require(x,msg):
    if not x:raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for v in iter(lambda:f.read(1048576),b""):h.update(v)
    return h.hexdigest()
def verify(folder,name):
    n=0; seen=set()
    for line in (folder/name).read_text().splitlines():
        match=re.fullmatch(r"([a-f0-9]{64})  (.+)",line)
        require(match is not None,"Malformed checksum line")
        h,r=match.groups();pp=PurePosixPath(r)
        require(not pp.is_absolute() and ".." not in pp.parts and r not in seen,"Unsafe or duplicate entry")
        seen.add(r);p=folder/r
        require(p.is_file() and not p.is_symlink() and sha(p)==h,"Checksum mismatch "+str(p));n+=1
    require(n>0,"Empty checksum manifest");return n
def seal(folder):
    files=sorted(p for p in folder.rglob("*") if p.is_file() and p.name!="FIGURE_SHA256.txt")
    (folder/"FIGURE_SHA256.txt").write_text("".join(f"{sha(p)}  {p.relative_to(folder)}\n" for p in files))
def tab(p):return pd.read_csv(p,sep="\t")
def save(df,p):df.to_csv(p,sep="\t",index=False,na_rep="NA",float_format="%.12g")
def locate_a_scores(source):
    matches=[]
    for p in sorted(source.glob("*.tsv")):
        cols=pd.read_csv(p,sep="\t",nrows=0).columns
        if {"gsm","severity","FROZEN170_score"}.issubset(cols):
            x=tab(p)
            if len(x)==97 and x.gsm.nunique()==97 and pd.to_numeric(x.severity,errors="coerce").value_counts().to_dict()=={1:40,2:30,3:27}:matches.append((p,x))
    require(bool(matches),"Could not locate exact P1-A frozen patient score table (97 unique GSMs; severity 1/2/3).")
    p,x=matches[0]
    for p2,y in matches[1:]:
        y=y.set_index("gsm").loc[x.gsm]
        require(np.allclose(x.FROZEN170_score,y.FROZEN170_score) and np.array_equal(x.severity,y.severity),"Ambiguous P1-A patient score sources")
    return p,x
def get_model_rows(x,registry,cohort):
    rows=[]
    for key,label in registry:
        z=x[x.model.eq(key)]
        require(len(z)==1 and z.iloc[0].status=="PASS","Missing/nonpassing frozen model: "+cohort+" "+key)
        row=z.iloc[0].to_dict();row.update(cohort=cohort,display_label=label);rows.append(row)
    return pd.DataFrame(rows)

def mplstyle():
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":18,"axes.labelsize":21,
        "axes.labelweight":"bold","axes.titlesize":23,"xtick.labelsize":18,"ytick.labelsize":18,
        "axes.edgecolor":DARK,"axes.linewidth":1.25,"text.color":DARK,"axes.labelcolor":DARK,
        "xtick.color":DARK,"ytick.color":DARK,"svg.fonttype":"none","pdf.fonttype":42,
        "savefig.facecolor":"white","figure.facecolor":"white","axes.facecolor":"white",
        "mathtext.default":"regular","legend.fontsize":16})
def header(fig,x,y,letter,title,sub=None):
    fig.text(x,y,letter,fontsize=27,fontweight="bold",va="top")
    fig.text(x+.037,y,title,fontsize=23,fontweight="bold",va="top")
    if sub:fig.text(x+.037,y-.030,sub,fontsize=16,color=MUTED,va="top")
def axes_clean(ax,axis):
    for sp in ["top","right"]:ax.spines[sp].set_visible(False)
    ax.grid(axis=axis,color=GRID,lw=.85,zorder=0)
    ax.set_axisbelow(True)
def distribution(ax,df,group,levels,labels,color,ylim):
    data=[]
    for lv in levels:
        vals=df.loc[df[group].eq(lv),["gsm","FROZEN170_score"]].sort_values("gsm")
        require(len(vals)>0 and np.isfinite(vals.FROZEN170_score).all(),"Empty or invalid distribution group")
        data.append(vals.FROZEN170_score.to_numpy())
    # Deterministic horizontal jitter is drawing-only. No random sampling or new inference.
    rng=np.random.default_rng(157)
    for i,vals in enumerate(data,1):
        ax.scatter(i+rng.uniform(-.18,.18,len(vals)),vals,s=38,color=color,alpha=.62,
                   edgecolor="white",linewidth=.35,zorder=3)
    bp=ax.boxplot(data,positions=np.arange(1,len(data)+1),widths=.40,patch_artist=True,
        showfliers=False,whis=1.5,
        boxprops=dict(facecolor="white",edgecolor=color,alpha=.83,linewidth=1.8),
        medianprops=dict(color=color,linewidth=2.7),whiskerprops=dict(color=color,linewidth=1.6),
        capprops=dict(color=color,linewidth=1.6),zorder=2)
    for i,vals in enumerate(data,1):
        # Open diamond denotes arithmetic mean, shown descriptively.
        ax.scatter(i,np.mean(vals),marker="D",s=83,facecolor="white",edgecolor=DARK,linewidth=1.5,zorder=4)
    ax.axhline(0,color="#95A1AA",lw=1.1,ls="--",zorder=1)
    ax.set_xticks(range(1,len(data)+1),[f"{label}\n(n = {len(v)})" for label,v in zip(labels,data)])
    ax.set_ylabel("Frozen program score (SD)")
    ax.set_ylim(*ylim);ax.set_xlim(.55,len(data)+.45)
    ax.yaxis.set_major_locator(MaxNLocator(6));axes_clean(ax,"y")
def forest_c(ax,models):
    records=[]; labels=[]; ypos=[]
    cursor=0
    for cohort,color,header_text in [("P1-A",BLUE,"GSE111368 • IAV"),("P1-B",TEAL,"GSE101702 • mixed influenza")]:
        sub=models[models.cohort.eq(cohort)]
        labels.append(header_text);ypos.append(cursor);cursor+=1
        for r in sub.itertuples(index=False):
            primary=r.model=="PRIMARY_adjusted";lab=r.display_label
            if primary:lab+=f" (β = {r.estimate:.3f})"
            records.append((cursor,r,color,primary));labels.append(lab);ypos.append(cursor);cursor+=1
        cursor+=.45
    for y,r,color,primary in records:
        if primary:ax.axhspan(y-.43,y+.43,color="#EDF5F5",zorder=0)
        ax.errorbar(r.estimate,y,xerr=[[r.estimate-r.ci95_low],[r.ci95_high-r.estimate]],fmt="o",
            color=color,elinewidth=2.5 if primary else 1.8,markersize=10 if primary else 7.5,
            markeredgecolor=color,markerfacecolor=color,capsize=3.2,zorder=4)
    ax.set_yticks(ypos,labels)
    for label in ax.get_yticklabels():
        if "GSE" in label.get_text() or "Primary" in label.get_text():label.set_fontweight("bold")
        if "GSE111368" in label.get_text():label.set_color(BLUE)
        if "GSE101702" in label.get_text():label.set_color(TEAL)
    ax.tick_params(axis="y",length=0,pad=9,labelsize=15.7)
    ax.set_ylim(cursor-.7,-.65)
    lo=min(-.22,models.ci95_low.min()-.1);hi=max(1.35,models.ci95_high.max()+.11)
    ax.set_xlim(lo,hi);ax.axvline(0,color="#7F8B94",lw=1.2,ls="--")
    ax.xaxis.set_major_locator(MaxNLocator(5));ax.set_xlabel("Severity coefficient (score SD)",fontsize=18)
    ax.spines["left"].set_visible(False);axes_clean(ax,"x")
def forest_d(ax,cmp):
    cmp=cmp.set_index("gene_symbol").loc[GENES].reset_index()
    yy=np.arange(len(cmp))
    for i,r in enumerate(cmp.itertuples(index=False)):
        if r.gene_symbol=="TRIM25":ax.axhspan(i-.47,i+.47,color="#E7F3F1",zorder=0)
        for suffix,color,mark,offset in [("A",BLUE,"o",-.16),("B",TEAL,"D",.16)]:
            est=getattr(r,"estimate_"+suffix);lo=getattr(r,"ci95_low_"+suffix);hi=getattr(r,"ci95_high_"+suffix)
            q=getattr(r,"BH_q_"+suffix)
            require(np.isfinite([est,lo,hi,q]).all() and lo<=est<=hi,"Invalid frozen gene interval")
            ax.errorbar(est,i+offset,xerr=[[est-lo],[hi-est]],fmt=mark,color=color,
                        markerfacecolor=color if q<.05 else "white",markeredgecolor=color,markeredgewidth=1.65,
                        elinewidth=1.65,markersize=7.4,capsize=2.4,zorder=3)
    ax.set_yticks(yy,cmp.gene_symbol);ax.tick_params(axis="y",length=0,pad=9,labelsize=17)
    for lab in ax.get_yticklabels():
        if lab.get_text()=="TRIM25":lab.set_fontweight("bold")
    lo=min(cmp.ci95_low_A.min(),cmp.ci95_low_B.min(),-.4)-.08
    hi=max(cmp.ci95_high_A.max(),cmp.ci95_high_B.max(),.4)+.09
    ax.set_xlim(lo,hi);ax.set_ylim(len(yy)-.55,-.55)
    ax.axvline(0,color="#7F8B94",lw=1.2,ls="--");ax.xaxis.set_major_locator(MaxNLocator(5))
    ax.set_xlabel("Severity coefficient (gene SD)",fontsize=18);ax.spines["left"].set_visible(False);axes_clean(ax,"x")

def render(a,b,models,cmp,output,dpi=600):
    mplstyle()
    # Deliberately separate top/bottom margins to allow long model labels and editable text.
    fig=plt.figure(figsize=(20,16),facecolor="white")
    axa=fig.add_axes([.075,.615,.398,.282]);axb=fig.add_axes([.570,.615,.392,.282])
    axc=fig.add_axes([.235,.095,.245,.377]);axd=fig.add_axes([.626,.095,.336,.377])
    header(fig,.028,.976,"A","IAV severity cohort","GSE111368 · full frozen 170-gene score")
    header(fig,.525,.976,"B","Complementary influenza cohort","GSE101702 · mixed A/B, measured 167-gene score")
    header(fig,.028,.552,"C","Severity association and robustness","Binary severity estimates · 95% CI; no pooled estimate")
    header(fig,.525,.552,"D","Prioritized gene associations","Strict10 · adjusted effects with 95% confidence intervals")
    both=np.r_[a.FROZEN170_score,b.FROZEN170_score];lim=(np.floor(both.min()-.15),np.ceil(both.max()+.15))
    distribution(axa,a,"severity",[1,2,3],["Severity 1","Severity 2","Severity 3"],BLUE,lim)
    distribution(axb,b,"char_severity",["flu_mod","flu_svre"],["Moderate","Severe"],TEAL,lim)
    forest_c(axc,models);forest_d(axd,cmp)
    handles=[Line2D([0],[0],marker="o",lw=0,color=BLUE,markerfacecolor=BLUE,markersize=9,label="P1-A (IAV)"),
             Line2D([0],[0],marker="D",lw=0,color=TEAL,markerfacecolor=TEAL,markersize=9,label="P1-B (mixed A/B)")]
    fig.legend(handles=handles,loc="upper left",bbox_to_anchor=(.563,.500),ncol=2,
               frameon=False,borderaxespad=0,fontsize=15.5,handletextpad=.5,columnspacing=1.5)
    fig.text(.563,.046,"Filled: BH q < 0.05    Open: BH q ≥ 0.05",fontsize=15.5,va="top",color=MUTED)
    # No overall figure title; manuscript legend carries model definitions.
    output.mkdir(parents=True,exist_ok=True)
    stem=output/"P1_N1_Clinical_Evidence_v1.0"
    fig.savefig(str(stem)+".pdf")
    fig.savefig(str(stem)+".svg",format="svg")
    fig.savefig(str(stem)+".png",dpi=dpi)
    fig.savefig(str(stem)+"_PREVIEW.png",dpi=150)
    plt.close(fig)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,required=True)
    ap.add_argument("--release",type=Path,required=True)
    ar=ap.parse_args();root=ar.root.resolve(strict=True);release=(root/ar.release).resolve(strict=True)
    out=root/"results/p1_additional_evidence/figures/P1_N1_clinical_evidence"/("RUN_"+dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ"))
    out.mkdir(parents=True,exist_ok=False)
    verify(release,"RELEASE_SHA256.txt")
    a_ref=json.loads((release/"P1A_RELEASE_REFERENCE.json").read_text());a_release=root/a_ref["path"]
    require(sha(a_release/"RELEASE_SHA256.txt")==a_ref["manifest_sha256"],"P1-A manifest changed");verify(a_release,"RELEASE_SHA256.txt")
    a_model_path=root/a_ref["primary_model_table"];require(sha(a_model_path)==a_ref["primary_model_table_sha256"],"P1-A model file changed")
    a_path,a=locate_a_scores(a_release/"evidence")
    b_path=release/"P1B_evidence/mixed_influenza_patient_scores.tsv";b=tab(b_path)
    require(len(b)==b.gsm.nunique()==107 and b.char_severity.value_counts().to_dict()=={"flu_mod":63,"flu_svre":44},"P1-B score cohort mismatch")
    a["severity"]=pd.to_numeric(a.severity).astype(int)
    a_models=tab(a_model_path);a_models=a_models[a_models.endpoint.eq("FROZEN170_score")]
    b_model_path=release/"P1B_evidence/mixed_severity_score_models.tsv";b_models=tab(b_model_path)
    models=pd.concat([get_model_rows(a_models,A_MODELS,"P1-A"),get_model_rows(b_models,B_MODELS,"P1-B")],ignore_index=True)
    cmp_path=release/"P1AB_Strict10_complementary_associations.tsv";cmp=tab(cmp_path)
    require(len(cmp)==10 and set(cmp.gene_symbol)==set(GENES),"Strict10 membership mismatch")
    require(set(cmp.loc[(cmp.BH_q_A<.05)&(cmp.BH_q_B<.05)&(np.sign(cmp.estimate_A)==np.sign(cmp.estimate_B)),"gene_symbol"])=={"TRIM25"},"Unexpected release gene-level finding")
    require(np.isfinite(a.FROZEN170_score).all() and np.isfinite(b.FROZEN170_score).all(),"Nonfinite saved scores")
    tables=out/"source_tables";tables.mkdir()
    save(a[["gsm","severity","FROZEN170_score"]],tables/"Panel_A_scores.tsv")
    save(b[["gsm","char_severity","FROZEN170_score"]],tables/"Panel_B_scores.tsv")
    save(models,tables/"Panel_C_binary_severity_models.tsv")
    # Ordinal P1-A coefficient is not commensurate with the binary severity coefficients:
    # retain full source tables, rather than silently discard the ordinal result.
    save(a_models,tables/"P1A_all_frozen_score_models_including_ordinal.tsv")
    save(b_models,tables/"P1B_all_frozen_score_models.tsv")
    save(cmp,tables/"Panel_D_Strict10_all_genes.tsv")
    caption="""Clinical severity associations of the frozen influenza/RSV transcriptional program.
(A) Unadjusted distribution of the full signed 170-gene composite, standardized within 97 first-visit IAV patients (severity categories 1, 2 and 3; n=40, 30 and 27) in GSE111368.
(B) Unadjusted distribution of the measured 167-gene subset of the same signed program, standardized within 107 author-labeled moderate (n=63) and severe (n=44) influenza patients in GSE101702. Both influenza A and B are included; controls are excluded. Each point is one patient; boxes indicate median and interquartile range, whiskers extend to observed values within 1.5 IQR of the box, and open diamonds indicate means. Scores are cohort-standardized rather than absolute expression values.
(C) Binary severity coefficients with two-sided HC3 95% confidence intervals from frozen score models. P1-A compares severity 3 vs 1/2; the primary model adjusts for age, sex, illness day and a nonoverlapping IFN159 score (n=97; beta=0.825, 95% CI 0.441–1.209, P=4.90e-05). Complete-case analyses use known bacterial status (n=63) and H1N1-only analysis uses n=94. P1-B compares author-assigned severe vs moderate mixed influenza; the primary model adjusts for age, sex and the same IFN159 reference (n=106; beta=0.807, 95% CI 0.546–1.068, P=1.62e-08); age >18 sensitivity uses n=104. P1-A ordinal sensitivity is retained in the full source table, not plotted alongside the noncommensurate binary coefficients. No pooled estimate is calculated.
(D) Frozen Strict10 gene outcomes, standardized within each cohort, using the respective primary model covariates. Filled markers indicate BH-adjusted q<0.05 within the ten-gene family, open markers q>=0.05; all ten genes are shown, including null and discordant estimates. TRIM25 is the only candidate significant and directionally concordant in both cohorts. P1-B timing, bacterial status, exact subtype and respiratory-support mapping are unavailable; author supplement acquisition failed. Complementary association does not establish IAV-specific endpoint replication, causal regulation, prediction or prognosis.
"""
    (out/"Figure_P1_N1_legend.txt").write_text(caption,encoding="utf-8")
    paths=[a_path,b_path,a_model_path,b_model_path,cmp_path,release/"RELEASE_SHA256.txt",a_release/"RELEASE_SHA256.txt"]
    save(pd.DataFrame([{"path":str(p.relative_to(root)),"sha256":sha(p)} for p in paths]),out/"FIGURE_INPUT_PROVENANCE.tsv")
    shutil.copyfile(Path(__file__).resolve(),out/Path(__file__).name)
    render(a,b,models,cmp,out)
    seal(out);verify(out,"FIGURE_SHA256.txt")
    print("=== P1-N1 CLINICAL EVIDENCE FIGURE ===")
    print("FROZEN_INPUT_CHECKSUMS=PASS; NO_NEW_STATISTICAL_TESTS")
    print("FIGURE_EXPORTS=PDF,SVG,600DPI_PNG,150DPI_PREVIEW")
    print("STATUS=PRODUCED_VISUAL_QA_REQUIRED_NOT_FROZEN")
    print("OUT="+str(out))
    print("PREVIEW="+str(out/"P1_N1_Clinical_Evidence_v1.0_PREVIEW.png"))
    print("CANONICAL_PDF="+str(out/"P1_N1_Clinical_Evidence_v1.0.pdf"))
if __name__=="__main__":
    try:main()
    except (OSError,ValueError,KeyError,AssertionError) as e:
        print("FIGURE=HOLD "+type(e).__name__+": "+str(e),file=sys.stderr);sys.exit(2)
