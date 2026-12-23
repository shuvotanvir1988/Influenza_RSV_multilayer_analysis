#!/usr/bin/env python3
"""Render a candidate R1 longitudinal figure from the frozen, G4-verified release.
No new statistical tests, score fitting or biological selection. PDF/SVG/600dpi PNG.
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

DARK="#17212C"; MUTED="#4E5B66"; GRID="#DFE5EA"; TEAL="#007F78"; BLUE="#2357A5"; GREY="#84909B"
DAYS=["Day 1","Day 30","Day 180"]
MODELS=["PRIMARY_D30_minus_D1","SECONDARY_D180_minus_D1","SECONDARY_D180_minus_D30"]
LABELS=["Day 30 − day 1","Day 180 − day 1","Day 180 − day 30"]
def req(x,msg):
    if not x:raise ValueError(msg)
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for v in iter(lambda:f.read(1048576),b""):h.update(v)
    return h.hexdigest()
def verify(folder,name):
    seen=set()
    for line in (folder/name).read_text().splitlines():
        m=re.fullmatch(r"([a-f0-9]{64})  (.+)",line);req(m is not None,"Bad checksum manifest")
        h,r=m.groups();pp=PurePosixPath(r)
        req(not pp.is_absolute() and ".." not in pp.parts and r not in seen,"Unsafe manifest")
        seen.add(r);p=folder/r;req(p.is_file() and not p.is_symlink() and sha(p)==h,"Checksum failure "+str(p))
    req(bool(seen),"Empty manifest")
def seal(folder):
    files=sorted(p for p in folder.rglob("*") if p.is_file() and p.name!="FIGURE_SHA256.txt")
    (folder/"FIGURE_SHA256.txt").write_text("".join(f"{sha(p)}  {p.relative_to(folder)}\n" for p in files))
def tab(p):return pd.read_csv(p,sep="\t")
def save(df,p):df.to_csv(p,sep="\t",index=False,na_rep="NA",float_format="%.12g")
def style():
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":18,"axes.labelsize":20,"axes.labelweight":"bold",
        "xtick.labelsize":18,"ytick.labelsize":18,"axes.edgecolor":DARK,"axes.linewidth":1.2,
        "text.color":DARK,"axes.labelcolor":DARK,"xtick.color":DARK,"ytick.color":DARK,"svg.fonttype":"none",
        "pdf.fonttype":42,"savefig.facecolor":"white","figure.facecolor":"white","axes.facecolor":"white","legend.fontsize":16})
def header(fig,x,y,letter,title,sub):
    fig.text(x,y,letter,fontsize=27,fontweight="bold",va="top")
    fig.text(x+.036,y,title,fontsize=23,fontweight="bold",va="top")
    fig.text(x+.036,y-.043,sub,fontsize=16,color=MUTED,va="top")
def clean(ax,axis="y"):
    for sp in ["top","right"]:ax.spines[sp].set_visible(False)
    ax.grid(axis=axis,color=GRID,lw=.85);ax.set_axisbelow(True)
def score_axis(ax,ylim):
    ax.axhline(0,color="#95A1AA",lw=1.1,ls="--",zorder=1)
    ax.set_ylabel("Shared-core score (baseline SD)")
    ax.set_ylim(*ylim);ax.yaxis.set_major_locator(MaxNLocator(6));clean(ax)
def plot_trajectory(ax,w,ylim):
    complete=w[DAYS].dropna()
    req(len(complete)==63,"Complete trajectory count changed")
    x=np.arange(3)
    for a in complete.to_numpy(float):
        ax.plot(x,a,color=TEAL,alpha=.22,lw=1.15,marker="o",markersize=2.8,zorder=2)
    ax.plot(x,complete.mean(axis=0),color=DARK,lw=3.4,marker="D",markersize=9,markeredgecolor="white",markeredgewidth=.8,zorder=4)
    ax.set_xlim(-.22,2.22);ax.set_xticks(x,["Day 1","Day 30","Day 180"]);score_axis(ax,ylim)
def plot_distribution(ax,s,ylim):
    group=[s.loc[s.char_disease.eq("RSV") & s.char_day.eq(d)] for d in DAYS]+[s.loc[s.char_disease.eq("Healthy person")]]
    positions=[1,2,3,4.35]; colors=[TEAL,BLUE,BLUE,GREY]; counts=[147,85,68,51]
    req([len(x) for x in group]==counts,"Distribution counts differ")
    rng=np.random.default_rng(203)
    for x,d,c in zip(positions,group,colors):
        vals=d.sort_values("gsm").shared124_score.to_numpy(float)
        ax.scatter(x+rng.uniform(-.22,.22,len(vals)),vals,s=27,color=c,alpha=.53,edgecolor="white",linewidth=.25,zorder=3)
        ax.boxplot([vals],positions=[x],widths=.48,patch_artist=True,showfliers=False,whis=1.5,
            boxprops=dict(facecolor="white",edgecolor=c,linewidth=1.8),medianprops=dict(color=c,linewidth=2.5),
            whiskerprops=dict(color=c,linewidth=1.5),capprops=dict(color=c,linewidth=1.5),zorder=2,manage_ticks=False)
        ax.scatter(x,vals.mean(),marker="D",s=80,facecolor="white",edgecolor=DARK,linewidth=1.4,zorder=4)
    ax.axvline(3.66,color="#CCD4D9",lw=1.25,ls=":")
    ax.set_xticks(positions,["Day 1\n(n = 147)","Day 30\n(n = 85)","Day 180\n(n = 68)","Healthy\n(n = 51)"])
    ax.set_xlim(.48,4.89);score_axis(ax,ylim)
def fmtp(p):
    return f"{p:.2e}" if p<.001 else f"{p:.3f}"
def plot_forest(ax,info,primary,sens):
    for j,(p,c) in enumerate(zip(primary.itertuples(index=False),sens.itertuples(index=False))):
        if j==0:ax.axhspan(j-.48,j+.48,color="#EDF5F5",zorder=0)
        for row,y,col,mark,face in [(p,j-.14,TEAL,"o",TEAL),(c,j+.14,BLUE,"D","white")]:
            ax.errorbar(row.estimate,y,xerr=[[row.estimate-row.ci95_low],[row.ci95_high-row.estimate]],
                fmt=mark,color=col,markerfacecolor=face,markeredgecolor=col,markeredgewidth=1.6,
                markersize=9,elinewidth=2.2 if row is p else 1.6,capsize=3,zorder=4)
    ax.set_ylim(2.52,-.52);ax.set_yticks(range(3),LABELS);ax.tick_params(axis="y",length=0,pad=12,labelsize=19)
    ax.get_yticklabels()[0].set_fontweight("bold")
    lo=min(-2.4,float(primary.ci95_low.min())-.15,float(sens.ci95_low.min())-.15)
    hi=max(.60,float(primary.ci95_high.max())+.15,float(sens.ci95_high.max())+.15)
    ax.set_xlim(lo,hi);ax.axvline(0,color="#7F8B94",lw=1.2,ls="--")
    ax.set_xlabel("Mean paired change (baseline SD)");ax.xaxis.set_major_locator(MaxNLocator(6));ax.spines["left"].set_visible(False);clean(ax,"x")
    info.set_xlim(0,1);info.set_ylim(2.52,-.52);info.axis("off")
    info.text(.09,-.64,"Pairs",ha="center",va="bottom",fontsize=16,fontweight="bold",clip_on=False)
    info.text(.64,-.64,"Full-pair P / q",ha="center",va="bottom",fontsize=16,fontweight="bold",clip_on=False)
    for j,p in enumerate(primary.itertuples(index=False)):
        if j==0:info.axhspan(j-.48,j+.48,color="#EDF5F5",zorder=0)
        info.text(.09,j,f"{p.n_pairs}",ha="center",va="center",fontsize=18,fontweight="bold" if j==0 else "normal")
        prob=p.p_value if j==0 else p.secondary_Holm_q
        info.text(.64,j,("P = " if j==0 else "q = ")+fmtp(prob),ha="center",va="center",fontsize=17,fontweight="bold" if j==0 else "normal")
def render(s,w,p,c,out,dpi=600):
    style()
    fig=plt.figure(figsize=(19,13),facecolor="white")
    a=fig.add_axes([.083,.583,.387,.292]);b=fig.add_axes([.580,.583,.387,.292])
    h=fig.add_axes([.224,.096,.478,.257]);info=fig.add_axes([.725,.096,.241,.257])
    header(fig,.028,.977,"A","Complete patient trajectories","63 patients · thin lines: individuals; bold line: mean")
    header(fig,.528,.977,"B","Visit-level score distributions","All eligible specimens · healthy controls descriptive only")
    header(fig,.028,.474,"C","Paired change and sensitivity","Frozen estimates with 95% confidence intervals")
    v=s.shared124_score.to_numpy(float); ylim=(np.floor(v.min()-.20),np.ceil(v.max()+.20))
    plot_trajectory(a,w,ylim);plot_distribution(b,s,ylim)
    plot_forest(h,info,p,c)
    handles=[Line2D([0],[0],marker="o",color=TEAL,markerfacecolor=TEAL,lw=1.8,markersize=9,label="All available pairs"),
             Line2D([0],[0],marker="D",color=BLUE,markerfacecolor="white",markeredgewidth=1.6,lw=1.4,markersize=8,label="Complete trajectories (n = 63)")]
    fig.legend(handles=handles,loc="upper left",bbox_to_anchor=(.056,.396),ncol=2,frameon=False,fontsize=16,borderaxespad=0)
    fig.text(.725,.069,"P: primary test; q: Holm-adjusted secondary tests",fontsize=12.8,color=MUTED,va="top")
    stem=out/"P1_R1_RSV_Trajectory_v1.0"
    fig.savefig(str(stem)+".pdf");fig.savefig(str(stem)+".svg");fig.savefig(str(stem)+".png",dpi=dpi)
    fig.savefig(str(stem)+"_PREVIEW.png",dpi=150)
    plt.close(fig)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,required=True);ap.add_argument("--release",type=Path,required=True)
    args=ap.parse_args();root=args.root.resolve(strict=True);release=(root/args.release).resolve(strict=True)
    out=root/"results/p1_additional_evidence/figures/P1_R1_RSV_trajectory"/("RUN_"+dt.datetime.now(dt.timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ"))
    verify(release,"RELEASE_SHA256.txt")
    scope=json.loads((release/"EVIDENCE_SCOPE_AND_LIMITATIONS.json").read_text())
    req(scope["status"]=="G4_PASS_QUALIFIED_LONGITUDINAL" and scope["measured_n"]==124 and scope["paired_n"]==[85,68,63] and not scope["cross_study_patient_independence_verified"],"R1 scope mismatch")
    run=release/"evidence/original_run";verify(run,"RUN_SHA256.txt")
    req(sha(run/"RUN_SHA256.txt")==scope["source_run_manifest_sha256"],"Run reference mismatch")
    sp=run/"R1_patient_visit_scores.tsv";wp=run/"R1_patient_wide_scores.tsv"
    pp=run/"R1_primary_secondary_paired_models.tsv";cp=run/"R1_complete_triple_sensitivity.tsv"
    s=tab(sp);w=tab(wp).set_index("subject_code");p=tab(pp);c=tab(cp)
    req(len(s)==s.gsm.nunique()==351 and np.isfinite(s.shared124_score).all(),"Score validation failed")
    req(len(w)==147 and w[DAYS].dropna().shape[0]==63 and w["Day 1"].notna().all(),"Paired patient table validation failed")
    req(p.contrast.tolist()==MODELS and p.n_pairs.tolist()==[85,68,63] and p.status.eq("PASS").all(),"Primary frozen contrasts differ")
    req(c.contrast.tolist()==["COMPLETE_TRIPLE_"+x for x in MODELS] and c.n_pairs.eq(63).all() and c.status.eq("PASS").all(),"Sensitivity contrast mismatch")
    for data in [p,c]:
        req(np.isfinite(data[["estimate","ci95_low","ci95_high","p_value"]]).all().all() and (data.ci95_low<=data.estimate).all() and (data.estimate<=data.ci95_high).all(),"Invalid confidence intervals")
    req(p.secondary_Holm_q.iloc[1:].notna().all() and pd.isna(p.secondary_Holm_q.iloc[0]),"Holm family mismatch")
    # Figure inputs only; no new inferential tests.
    out.mkdir(parents=True,exist_ok=False);tables=out/"source_tables";tables.mkdir()
    save(w[DAYS].dropna().reset_index(),tables/"Panel_A_complete_trajectories.tsv")
    save(s,tables/"Panel_B_visit_scores.tsv");save(p,tables/"Panel_C_available_pairs.tsv");save(c,tables/"Panel_C_complete_triple_sensitivity.tsv")
    desc=run/"R1_visit_descriptives.tsv";attr=run/"R1_attrition_descriptive_audit.tsv";excl=run/"protocol_frozen/excluded_unmatched_followups.tsv"
    for path in [desc,attr,excl]:shutil.copyfile(path,tables/path.name)
    legend="""Longitudinal attenuation of the frozen shared transcriptional program in GSE188427.
The score uses the measured 124 of 130 shared-core genes (118 positive and 6 negative directions), standardized using all 147 acute RSV baseline samples as the fixed reference at every visit. (A) Individual trajectories for the 63 patients with all three visits, with their arithmetic mean overlaid. Visits are displayed at equally spaced categorical positions, not on a linear time axis. (B) All baseline-linked RSV specimens (day 1, n=147; day 30, n=85; day 180, n=68) and 51 healthy controls. All points are individual specimens; box plots indicate median and interquartile range with 1.5 IQR whiskers; open diamonds are arithmetic means. Healthy scores are descriptive only, not age-adjusted or subjected to group inference. (C) Mean paired differences and two-sided paired t 95% confidence intervals for available pairs (filled circles) and complete three-visit patients (open diamonds). The prespecified primary contrast is day 30 minus day 1 (n=85, mean change -1.718 baseline SD, P=2.93e-21). The other two available-pair contrasts use Holm adjustment across two tests (day 180 minus day 1, q=5.48e-18; day 180 minus day 30, q=0.503). Complete-triple contrasts are sensitivity estimates, not additional confirmatory tests. Two follow-up specimens without matched baseline identifiers were excluded before expression analysis. Potential cross-study participant overlap, maturation, selective follow-up and changing blood-cell composition cannot be excluded. These data establish a within-cohort change in the measured transcriptional score, not independent replication, clinical recovery or causal mechanisms.
"""
    (out/"Figure_P1_R1_legend.txt").write_text(legend,encoding="utf-8")
    paths=[sp,wp,pp,cp,desc,attr,excl,release/"RELEASE_SHA256.txt",release/"EVIDENCE_SCOPE_AND_LIMITATIONS.json"]
    save(pd.DataFrame([{"path":str(x.relative_to(root)),"sha256":sha(x)} for x in paths]),out/"FIGURE_INPUT_PROVENANCE.tsv")
    shutil.copyfile(Path(__file__).resolve(),out/Path(__file__).name)
    render(s,w,p,c,out)
    seal(out);verify(out,"FIGURE_SHA256.txt")
    print("=== P1-R1 RSV LONGITUDINAL FIGURE ===")
    print("FROZEN_INPUT_CHECKSUMS=PASS; NO_NEW_STATISTICAL_TESTS")
    print("FIGURE_EXPORTS=PDF,SVG,600DPI_PNG,150DPI_PREVIEW")
    print("STATUS=PRODUCED_VISUAL_QA_REQUIRED_NOT_FROZEN")
    print("OUT="+str(out))
    print("PREVIEW="+str(out/"P1_R1_RSV_Trajectory_v1.0_PREVIEW.png"))
    print("CANONICAL_PDF="+str(out/"P1_R1_RSV_Trajectory_v1.0.pdf"))
if __name__=="__main__":
    try:main()
    except (OSError,ValueError,KeyError,AssertionError) as e:
        print("FIGURE=HOLD "+type(e).__name__+": "+str(e),file=sys.stderr);sys.exit(2)
