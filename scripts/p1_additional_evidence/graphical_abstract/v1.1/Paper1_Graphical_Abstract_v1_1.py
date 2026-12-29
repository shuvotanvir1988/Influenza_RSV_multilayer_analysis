#!/usr/bin/env python3
"""Generate a vector graphical abstract using published manuscript aggregate results.

Run: python Paper1_Graphical_Abstract_v1_1.py [--outdir DIRECTORY]
Requires Python 3.9+, Inkscape CLI and (optional for independent validation) PyMuPDF.
No random values or expression data are used. Biological icons are schematic.
All quantitative elements are derived from the frozen manuscript results listed
in EVIDENCE below and are drawn deterministically. No new statistical tests.
The SVG is editable (live text and vector paths); PDF and 600-dpi PNG are
exported from that same SVG.
"""
from pathlib import Path
from argparse import ArgumentParser
import math, subprocess, html, json
from xml.etree.ElementTree import fromstring

EVIDENCE = {
    "GSE38900": {"samples": 241, "GPL6884": 205, "GPL10558": 36, "shared_core": 130, "IAV_amplified": 37, "RSV_amplified": 3, "strict_candidates": 10,
                 "IAV_amplified_IFN224": [28,37], "shared_core_IFN224": [19,130]},
    "seasonal_IAV_RNAseq": {"seasons": 4, "all_seasons_direction_concordant": [154,157]},
    "influenza_plasma_proteomics": {"direction_concordant": [54,84]},
    "RSV_scRNA_GSE283746": {"cell_types_with_positive_bulk_cell_correlations": 11, "rho_range": [0.55,0.74]},
    "matched_CRISPR": {"architecture_FDR05": [0,63], "regulon_FDR05": [0,756]},
    "P1A_GSE111368": {"n":97, "genes":170, "beta":0.824965, "ci":[0.440651,1.20928],"p":4.90072e-5, "TRIM25_q":0.0014952, "unadjusted_p":0.12424},
    "P1B_GSE101702": {"n":106, "genes":167, "beta":0.807197, "ci":[0.54649,1.0679],"p":1.62284e-8, "TRIM25_q":0.00019089, "mixed_influenza":True},
    "R1_GSE188427": {"genes":[124,130], "all_D1_D30_pairs":85, "D1_D30_change":-1.71817, "D1_D30_ci":[-1.98706,-1.44928],"D1_D30_p":2.92986e-21,
                    "complete_trajectories":63,"complete_mean_change":[0,-1.85007,-1.76328], "D30_D180_q":0.503307, "participant_overlap_unresolved":True}
}
W,H=1800,1040
C={"ink":"#12273C","slate":"#4D6377","muted":"#78899A","blue":"#235DB0","blue2":"#5089D7","teal":"#008779","teal2":"#58BAAC","coral":"#C45C47","coral2":"#E8947E","line":"#D6E2E9","light":"#F4F8FA","pale_teal":"#E6F5F1","pale_blue":"#EAF1FB","pale_coral":"#FAEDE8","white":"#FFFFFF"}
items=[]
def add(s): items.append(s)
def esc(s): return html.escape(str(s))
def attrs(**kw): return ' '.join(f'{k.replace("_","-")}="{esc(v)}"' for k,v in kw.items() if v is not None)
def txt(x,y,s,size=26,weight=400,fill=None,anchor="start",**kw):
    add(f'<text {attrs(x=x,y=y,font_family="Inter, Liberation Sans, sans-serif",font_size=size,font_weight=weight,fill=fill or C["ink"],text_anchor=anchor,**kw)}>{esc(s)}</text>')
def path(d,fill="none",stroke=None,sw=None,**kw): add(f'<path {attrs(d=d,fill=fill,stroke=stroke,stroke_width=sw,stroke_linecap="round",stroke_linejoin="round",**kw)}/>')
def line(x1,y1,x2,y2,color=None,sw=2,**kw): add(f'<line {attrs(x1=x1,y1=y1,x2=x2,y2=y2,stroke=color or C["line"],stroke_width=sw,stroke_linecap="round",**kw)}/>')
def circle(x,y,r,fill,stroke=None,sw=None,**kw): add(f'<circle {attrs(cx=x,cy=y,r=r,fill=fill,stroke=stroke,stroke_width=sw,**kw)}/>')
def ellipse(x,y,rx,ry,fill,stroke=None,sw=None,**kw): add(f'<ellipse {attrs(cx=x,cy=y,rx=rx,ry=ry,fill=fill,stroke=stroke,stroke_width=sw,**kw)}/>')
def rect(x,y,w,h,fill,rx=0,stroke=None,sw=None,**kw): add(f'<rect {attrs(x=x,y=y,width=w,height=h,rx=rx,fill=fill,stroke=stroke,stroke_width=sw,**kw)}/>')
def group(name): add(f'<g id="{name}">')
def end(): add('</g>')
def p(x,y,r,a): return x+r*math.cos(math.radians(a)),y+r*math.sin(math.radians(a))
def point(x,y): return f"{x:.3f},{y:.3f}"
def arc(x,y,r,a,b): 
    return f"M {point(*p(x,y,r,a))} A {r} {r} 0 {int(b-a>180)} 1 {point(*p(x,y,r,b))}"
def wedge(x,y,r1,r2,a,b,fill):
    d=f"M {point(*p(x,y,r2,a))} A {r2} {r2} 0 {int(b-a>180)} 1 {point(*p(x,y,r2,b))} L {point(*p(x,y,r1,b))} A {r1} {r1} 0 {int(b-a>180)} 0 {point(*p(x,y,r1,a))} Z"
    path(d,fill)
def curve(d,col,sw=5,dash=None): path(d,stroke=col,sw=sw,stroke_dasharray=dash)
def diamond(x,y,r,fill,stroke=None,sw=None): path(f"M {x} {y-r} L {x+r} {y} L {x} {y+r} L {x-r} {y} Z",fill,stroke,sw)

# White canvas with subtle gradient only inside biological illustration.
add(f'<svg xmlns="http://www.w3.org/2000/svg" width="12in" height="{12*H/W:.6f}in" viewBox="0 0 {W} {H}" role="img">')
add('<title>Shared antiviral architecture, distinct clinical associations</title>')
add('<desc>Whole-blood influenza A and RSV studies identify a fixed 170-gene expression architecture. Molecular recurrence, conditional candidates, severity and longitudinal associations are summarized; no causal mechanism is claimed.</desc>')
add('''<defs>
  <radialGradient id="iavFill" cx="34%" cy="28%" r="76%"><stop offset="0" stop-color="#E8F4FF"/><stop offset=".68" stop-color="#94BDE9"/><stop offset="1" stop-color="#578ACB"/></radialGradient>
  <linearGradient id="rsvFill" x1="0" x2="1" y1="0" y2="1"><stop offset="0" stop-color="#FCE6DD"/><stop offset=".65" stop-color="#E9A08A"/><stop offset="1" stop-color="#C96A53"/></linearGradient>
  <radialGradient id="dropFill" cx="30%" cy="28%" r="80%"><stop offset="0" stop-color="#FFF4EF"/><stop offset="1" stop-color="#F4D1CA"/></radialGradient>
  <radialGradient id="cellFill" cx="27%" cy="25%" r="82%"><stop offset="0" stop-color="#FFFFFF"/><stop offset=".64" stop-color="#D2EDE8"/><stop offset="1" stop-color="#87CFC1"/></radialGradient>
  <linearGradient id="evidenceFill" x1="0" y1="0" x2="1" y2="0"><stop offset="0" stop-color="#EAF4F6"/><stop offset="1" stop-color="#F5F8FA"/></linearGradient>
</defs>''')
rect(0,0,W,H,C["white"])
group("heading")
txt(54,69,"Shared antiviral architecture, distinct clinical associations",45,700)
txt(57,109,"Influenza A and respiratory syncytial virus  ·  Integrated host-response evidence",24,400,C["slate"])
line(56,132,1744,132,C["line"],2)
end()

# Left: two visibly distinct virus schematics and blood source.
group("virus_and_blood")
txt(55,177,"Respiratory virus infection",27,650)
# Pale organic arcs carry endpoints to blood; no molecular pathway/cause arrows.
curve("M 227 268 C 290 268 286 325 324 340", "#A5C3E9", 8)
curve("M 229 465 C 288 465 287 403 324 386", "#E6B6A6", 8)
# IAV virion: envelope, glycoprotein spikes, segmented RNA schematic.
cx,cy=150,266
add('<g transform="translate(150 266) scale(.88) translate(-150 -266)">')
for i in range(24):
    a=i*15
    sx,sy=p(cx,cy,65,a); ex,ey=p(cx,cy,82,a)
    line(sx,sy,ex,ey,C["blue"],3)
    if i%3:
        u,v=p(cx,cy,86,a); ellipse(u,v,5,7,C["blue2"],C["blue"],1.1,transform=f"rotate({a+90} {u} {v})")
    else:
        u,v=p(cx,cy,84,a); circle(u,v,5.1,C["blue"],None)
circle(cx,cy,66,"url(#iavFill)",C["blue"],3)
circle(cx,cy,56,"#CBE0F6", "#729FD4",1.6)
circle(cx,cy,49,"#EBF4FC", "#ABC9E8",1)
for j in range(8):
    a=j*44+12
    sx,sy=p(cx,cy,12,a); ex,ey=p(cx,cy,42,a)
    qx,qy=p(cx,cy,26,a+13)
    curve(f"M {point(sx,sy)} Q {point(qx,qy)} {point(ex,ey)}",C["blue"],3.3)
    circle(ex,ey,2.8,C["blue2"])
end()
txt(cx,379,"Influenza A",29,650,C["blue"],"middle")
# RSV filamentous enveloped particle, spiral nucleocapsid.
cx2,cy2=150,462
# construct tilted capsule as a local group
add(f'<g transform="translate({cx2} {cy2}) rotate(-24)">')
rect(-69,-36,138,72,"url(#rsvFill)",36,C["coral"],3)
rect(-57,-25,114,50,"#F9E2D9",25,"#D89281",1.5)
for x in range(-44,45,14):
    line(x,-36,x,-51,C["coral"],3); circle(x,-54,4.6,C["coral2"],C["coral"],1.2)
    line(x,36,x,51,C["coral"],3); circle(x,54,4.6,C["coral2"],C["coral"],1.2)
for a in [-90,-45,0,45,90]:
    for sign in [-1,1]:
        # semicircular spikes near the rounded ends
        t=math.radians(a); xx=sign*(33+35*math.cos(t)); yy=35*math.sin(t); xx2=sign*(33+48*math.cos(t)); yy2=48*math.sin(t)
        line(xx,yy,xx2,yy2,C["coral"],2.4); circle(xx2,yy2,4.4,C["coral2"],C["coral"],1)
pts=[]
for i in range(121):
    x=-48+i*.8;y=11*math.sin(i*math.tau/18);pts.append((x,y))
curve("M "+" L ".join(point(*v) for v in pts),C["coral"],4)
end()
txt(cx2,560,"RSV",29,650,C["coral"],"middle")
# Blood drop and leukocyte / erythrocyte motifs.
path("M 394 245 C 419 290 474 342 474 399 C 474 446 440 480 394 480 C 349 480 314 446 314 399 C 314 344 369 290 394 245 Z","url(#dropFill)","#C98378",2.7)
path("M 351 326 C 337 348 330 367 330 387",stroke="#FFFFFF",sw=8,opacity=.76)
for x,y,rot in [(379,329,-23),(434,374,26),(351,429,19),(415,452,-18),(421,315,18)]:
    ellipse(x,y,18,11,"#DB776D","#BA665D",1.2,transform=f"rotate({rot} {x} {y})")
    ellipse(x,y,8,4.4,"#F2B2A6",None,transform=f"rotate({rot} {x} {y})")
circle(387,398,38,"url(#cellFill)","#339B8D",2.8)
path("M 366 391 C 357 371 390 365 396 383 C 411 374 423 394 413 407 C 416 427 389 430 383 415 C 361 419 351 404 366 391 Z","#5EA79E","#267B75",1.8,opacity=.88)
for x,y in [(365,406),(399,374),(416,389),(379,430)]: circle(x,y,2.6,"#A4DDD4")
txt(394,522,"Whole blood",29,650,C["ink"],"middle")
txt(394,551,"GSE38900",20,400,C["slate"],"middle")
# data flow line to architecture
curve("M 478 397 C 515 397 510 373 552 373","#A8B9C8",5)
path("M 543 363 L 555 373 L 543 383",stroke="#A8B9C8",sw=5)
rect(54,598,440,84,"#F2F6F8",20)
txt(77,632,"241 pediatric samples",27,700)
txt(77,659,"Two microarray platforms · RSV replication",19,400,C["slate"])
end()

# Center: exact 170-segment annular architecture.
group("gene_architecture")
txt(815,177,"Replicated gene architecture",31,700,C["ink"],"middle")
txt(815,207,"Fixed gene membership and direction",21,400,C["slate"],"middle")
cx,cy=815,383
circle(cx,cy,169,"#F8FBFC","#E1EAF0",1.5)
# filled inner annulus sectors, plus 170 separately drawn gene marks outside
start=-90
for key,n in [("teal",130),("blue",37),("coral",3)]:
    a=start;b=a+n*360/170
    wedge(cx,cy,110,142,a+.22,b-.22,C[key])
    start=b
for g in range(170):
    a=-90+g*360/170+.28;b=-90+(g+1)*360/170-.28
    color=C["teal"] if g<130 else C["blue"] if g<167 else C["coral"]
    wedge(cx,cy,148,164,a,b,color)
circle(cx,cy,108,"#FFFFFF","#E6EDF2",1.5)
txt(cx,381,"170",85,750,C["ink"],"middle")
txt(cx,418,"genes",29,600,C["slate"],"middle")
txt(cx,445,"fixed program",18,400,C["muted"],"middle")
# Labels are directly keyed by colors, with large counts.
for x,n,label,col in [(608,130,"Shared core","teal"),(815,37,"IAV-amplified","blue"),(1022,3,"RSV-amplified","coral")]:
    txt(x,588,str(n),49,750,C[col],"middle")
    txt(x,618,label,22,600,C["ink"],"middle")
# narrow conditional evidence band, no causal arrow
line(563,635,1067,635,C["line"],1.7)
txt(815,660,"IFN reference: 28/37 IAV vs 19/130 shared core",19,550,C["slate"],"middle")
txt(815,694,"10 conditional candidates",29,700,C["ink"],"middle")
txt(815,720,"IFN & cell-composition sensitivity",21,500,C["slate"],"middle")
txt(815,746,"Adjusted discovery IAV–RSV differences",20,400,C["slate"],"middle")
end()

# Split connector: downstream use of fixed program, not causal arrow.
group("clinical_connector")
curve("M 986 323 C 1049 323 1051 263 1116 263", "#C2CFDA", 5)
path("M 1106 253 L 1118 263 L 1106 273",stroke="#C2CFDA",sw=4)
curve("M 986 446 C 1049 446 1051 527 1116 527","#C2CFDA",5)
path("M 1106 517 L 1118 527 L 1106 537",stroke="#C2CFDA",sw=4)
end()

# Right upper: actual coefficient/CIs for separate cohorts.
group("influenza_severity")
txt(1150,177,"Influenza severity",32,700,C["blue"])
txt(1150,208,"Covariate- and IFN-adjusted score",22,500,C["slate"])
# forest axis; 0..1.3 SD
left,right=1400,1720
def sfx(v): return left+(right-left)*v/1.3
for val in [0,.5,1.0]:
    x=sfx(val);line(x,234,x,333,"#DBE5ED" if val else "#9CB0C0",1.6,stroke_dasharray="5 5" if val==0 else None)
    txt(x,354,f"{val:.1f}",17,400,C["muted"],"middle")
for y,k,l,n,col in [(258,"P1A_GSE111368","IAV",97,C["blue"]),(314,"P1B_GSE101702","Mixed A/B",106,C["teal"])]:
    rec=EVIDENCE[k];lo,hi=rec["ci"];b=rec["beta"]
    txt(1150,y-4,l,24,650,col);txt(1150,y+19,f"n = {n}  ·  {rec['genes']} genes",18,400,C["slate"])
    line(sfx(lo),y,sfx(hi),y,col,4.3)
    line(sfx(lo),y-7,sfx(lo),y+7,col,2.2);line(sfx(hi),y-7,sfx(hi),y+7,col,2.2)
    circle(sfx(b),y,8,col,C["white"],1.4)
    txt(sfx(b),y-14,f"{b:+.3f}",20,700,col,"middle")
txt(1560,382,"Severity coefficient (score SD; 95% CI)",19,500,C["slate"],"middle")
# Highlight the only candidate FDR-significant in both severity cohorts.
rect(1150,395,590,72,C["pale_blue"],14)
rect(1150,395,8,72,C["blue"],4)
txt(1173,442,"TRIM25",35,750,C["blue"])
line(1321,410,1321,451,"#B6C9E4",1.5)
txt(1340,424,"Positive severity association in both",20,650,C["ink"])
txt(1340,449,"IAV q = 0.00150  ·  Mixed A/B q = 0.000191",17,500,C["slate"])
end()

# Right lower: true longitudinal paired differences from the same 63 patients.
group("rsv_trajectory")
txt(1150,498,"RSV longitudinal response",32,700,C["coral"])
txt(1150,529,"124/130 shared-core genes measured",21,500,C["slate"])
# show complete-triple mean paired changes with a linear vertical scale.
ys0=582; ysmin=670; scale=(ysmin-ys0)/2.0
xx=[1235,1460,1685]
yy=[ys0-scale*d for d in EVIDENCE["R1_GSE188427"]["complete_mean_change"]]
line(1200,ys0,1720,ys0,"#B1C0CA",1.8,stroke_dasharray="6 5")
line(1200,ys0+scale,1720,ys0+scale,"#E0E7EC",1.2)
line(1200,ys0+scale*2,1720,ys0+scale*2,"#E0E7EC",1.2)
for val in [0,-1,-2]: txt(1187,ys0-scale*val+6,str(val),17,400,C["muted"],"end")
path(f"M {xx[0]} {yy[0]} L {xx[1]} {yy[1]} L {xx[2]} {yy[2]} L {xx[2]} {ys0} L {xx[0]} {ys0} Z",C["pale_coral"],opacity=.76)
curve(f"M {xx[0]} {yy[0]} L {xx[1]} {yy[1]} L {xx[2]} {yy[2]}",C["coral"],4.7)
for x,y,t,v in zip(xx,yy,["Day 1","Day 30","Day 180"],[0,-1.85,-1.76]):
    circle(x,y,7.6,C["coral"],C["white"],1.6)
    txt(x,y-12,f"{v:.2f}",19,700,C["coral"],"middle") if v else None
    txt(x,696,t,20,550,C["ink"],"middle")
txt(1150,553,"Mean change from day 1 (baseline SD) · 63 complete trajectories",17,400,C["slate"])
rect(1150,708,590,48,C["pale_coral"],13)
txt(1171,740,"−1.72 baseline SD",25,700,C["coral"])
txt(1416,740,"Day 30 · 85 paired patients",20,500,C["ink"])
end()

# Integrated evidence layer, icons all programmatically drawn as vector paths.
group("evidence_strip")
rect(54,778,1690,210,"url(#evidenceFill)",24)
txt(80,816,"Multilayer evidence",29,700)
# icon helper and metric labels
# Four columns with vertical dividers; graphic symbols are schematic and not datasets.
cells=[(80,465),(493,884),(911,1300),(1320,1720)]
for x in [475,895,1309]: line(x,838,x,969,"#CEDDE4",1.5)
# 1: array of four RNA transcripts (not quantitative)
x,y=102,879
for j in range(4):
    col=C["blue"] if j%2==0 else C["teal"]; oy=y+j*16
    curve(f"M {x} {oy} C {x+12} {oy-8} {x+17} {oy+8} {x+29} {oy} S {x+47} {oy-8} {x+58} {oy}",col,3.6)
    circle(x+64,oy,3,col)
txt(184,857,"Seasonal RNA-seq",23,650)
txt(184,904,"154/157",43,750,C["blue"])
txt(184,931,"Concordant in all",20,400,C["slate"])
txt(184,956,"four influenza seasons",20,400,C["slate"])
# 2: stylized folded protein ribbon
x,y=530,903
curve(f"M {x-8} {y+28} C {x-18} {y+4} {x+30} {y-5} {x+12} {y-25} C {x+3} {y-42} {x-16} {y-15} {x+20} {y+13} C {x+45} {y+31} {x+59} {y-18} {x+33} {y-30}",C["teal"],10)
curve(f"M {x-8} {y+28} C {x-18} {y+4} {x+30} {y-5} {x+12} {y-25} C {x+3} {y-42} {x-16} {y-15} {x+20} {y+13} C {x+45} {y+31} {x+59} {y-18} {x+33} {y-30}","#8DD4C5",3.5)
txt(605,857,"Plasma proteomics",23,650)
txt(605,904,"54/84",43,750,C["teal"])
txt(605,931,"RNA–protein direction",20,400,C["slate"])
txt(605,956,"concordance",20,400,C["slate"])
# 3: stylized immune cells, distinguish nuclear silhouettes without specifying types.
for x,y,r in [(951,886,22),(986,920,24),(952,947,15)]:
    circle(x,y,r,"#E1F0ED","#5BAB9B",2)
    ellipse(x-1,y,0.50*r,0.56*r,"#6BAFAD","#408C89",1)
txt(1024,857,"RSV single-cell RNA",23,650)
txt(1024,904,"11 cell types",37,750,C["teal"])
txt(1024,931,"Positive bulk–cell",20,400,C["slate"])
txt(1024,956,"effect correlations",20,400,C["slate"])
# 4: expression-inferred regulatory activity. Schematic regulatory factors 
# near DNA; no binding, direct targets, physical interactions or causation asserted.
# Draw a nucleus outline, DNA double helix, two stylized factor silhouettes.
cx,cy=1369,909
ellipse(cx,cy,42,53,"#E5EEF9","#8FAFD4",2)
for sign,col in [(1,C["blue"]),(-1,C["teal"])]:
    points=[]
    for i in range(81):
        y=cy-34+i*68/80
        x=cx+sign*10.5*math.sin((y-cy+34)*math.tau/46)
        points.append((x,y))
    curve("M "+" L ".join(point(*v) for v in points),col,2.8)
for y in range(cy-30,cy+31,8):
    d=10.5*math.sin((y-cy+34)*math.tau/46)
    line(cx+d,y,cx-d,y,"#91B6D2",1.5)
# Factors are illustrative, not an inferred physical binding model.
path("M 1340 865 C 1331 859 1325 868 1329 877 C 1321 887 1334 895 1342 888 C 1352 891 1358 878 1350 873 C 1353 867 1348 861 1340 865 Z",C["blue"],"#FFFFFF",1.8)
path("M 1400 934 C 1391 929 1384 938 1387 946 C 1382 956 1392 964 1402 958 C 1413 961 1419 948 1411 942 C 1413 935 1407 931 1400 934 Z",C["teal"],"#FFFFFF",1.8)
curve("M 1347 892 Q 1353 901 1361 904","#789BBF",1.8,dash="3 4")
curve("M 1390 933 Q 1384 924 1376 921","#77B8AB",1.8,dash="3 4")
txt(1430,857,"Regulatory inference",23,650)
txt(1430,900,"STAT / IRF",38,750,C["blue"])
txt(1430,931,"Expression-inferred",20,400,C["slate"])
txt(1430,956,"transcriptional activity",20,400,C["slate"])
end()
txt(900,1020,"Expression-based associations and inferred regulation  ·  No causal mechanism established",20,450,C["slate"],"middle")
add("</svg>")

def main():
    ap=ArgumentParser();ap.add_argument("--outdir",type=Path,default=Path(__file__).resolve().parent);args=ap.parse_args();args.outdir.mkdir(parents=True,exist_ok=True)
    assert sum(EVIDENCE["GSE38900"][k] for k in ["shared_core","IAV_amplified","RSV_amplified"])==170
    base=args.outdir/"Paper1_Graphical_Abstract_v1.1"
    svg=Path(str(base)+".svg")
    fromstring("\n".join(items))
    svg.write_text("\n".join(items),encoding="utf-8")
    for typ in ["pdf","png"]:
        target=Path(str(base)+"."+typ)
        cmd=["inkscape",str(svg),f"--export-type={typ}",f"--export-filename={target}"]
        if typ=="png": cmd+=["--export-dpi=600"]
        subprocess.run(cmd,check=True)
    print("Generated editable SVG, vector PDF and 600-dpi PNG:",base)
if __name__=="__main__": main()
