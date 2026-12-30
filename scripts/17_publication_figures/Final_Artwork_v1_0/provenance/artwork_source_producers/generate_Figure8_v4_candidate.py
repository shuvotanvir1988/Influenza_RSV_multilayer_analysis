from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.font_manager as fm
from matplotlib.colors import ListedColormap, BoundaryNorm, TwoSlopeNorm
from matplotlib.patches import Patch, Rectangle
import argparse
parser=argparse.ArgumentParser()
parser.add_argument('--data',type=Path,default=Path(__file__).parent/'data')
parser.add_argument('--out',type=Path,default=Path(__file__).parent/'artwork')
a=parser.parse_args(); a.out.mkdir(parents=True,exist_ok=True)
def read(name): return pd.read_csv(a.data/name,sep='\t')
A=read('FIGURE8A_MOLECULAR_EVIDENCE_MATRIX.tsv'); Amat=A.iloc[:,2:]; B=read('FIGURE8B_CROSSSEASON_STABILITY.tsv'); C=read('FIGURE8C_STRICT_CANDIDATE_EVIDENCE.tsv'); D=read('FIGURE8D_CRISPR_SIGNAL_COUNTS.tsv')
classes=['Shared core','Influenza-amplified','RSV-amplified']; endpoint_specs=[(x,) for x in D.endpoint.unique()]
assert Amat.shape==(170,16) and A.frozen_gene_symbol.is_unique and len(C)==10 and len(D)==24
assert A.architecture_class.tolist()==[classes[0]]*130+[classes[1]]*37+[classes[2]]*3
assert Amat.isin(range(5)).all().all()
NAVY='#184665'; BLUE='#2878A5'; PALE_BLUE='#A1C9DB'; ORANGE='#C36732'; PALE_ORANGE='#F1C8B4'; GRAY='#E8EAEC'; DARK='#222222'
class_colors = [NAVY, ORANGE, "#6E8D91"]
for name in ['arial.ttf','arialbd.ttf']:
    f=Path('/mnt/c/Windows/Fonts')/name
    if f.exists(): fm.fontManager.addfont(str(f))
font='Arial' if any(f.name=='Arial' for f in fm.fontManager.ttflist) else 'Liberation Sans'
plt.rcParams.update({'font.family':font,'font.size':9,'axes.labelsize':10,'xtick.labelsize':9,'ytick.labelsize':9,'pdf.fonttype':42,'svg.fonttype':'none'})
fig = plt.figure(figsize=(7, 11), facecolor="white")

def panel(letter, title, x, y):

    fig.text(
        x, y, letter,
        fontsize=14, fontweight="bold", va="top"
    )

    fig.text(
        x + 0.044, y - 0.001,
        title,
        fontsize=11, fontweight="bold", va="top"
    )

panel("A", "Multilayer molecular evidence", 0.027, 0.980)
panel("B", "Cross-season stability", 0.535, 0.980)
panel("C", "Strict priority candidates", 0.027, 0.487)
panel("D", "Functional-screen signals", 0.535, 0.487)

# --------------------------------------------------
# PANEL A
# --------------------------------------------------

colors = [
    GRAY, PALE_ORANGE, ORANGE,
    PALE_BLUE, NAVY
]

evidence_cmap = ListedColormap(colors)
evidence_norm = BoundaryNorm(np.arange(-0.5, 5.5, 1), 5)

axA = fig.add_axes([0.19, 0.665, 0.29, 0.250])

axA.imshow(
    Amat.T.to_numpy(),
    cmap=evidence_cmap,
    norm=evidence_norm,
    aspect="auto",
    interpolation="nearest"
)

axA.set_yticks(np.arange(16))
axA.set_yticklabels(Amat.columns, fontsize=8)
axA.set_xticks([])
axA.tick_params(length=0)

for boundary in [129.5, 166.5]:

    axA.axvline(boundary, color="white", linewidth=1.2)

for boundary in [3.5, 4.5]:

    axA.axhline(boundary, color="white", linewidth=1.4)

for spine in axA.spines.values():
    spine.set_visible(False)

strip = fig.add_axes([0.19, 0.923, 0.29, 0.012])

strip.imshow(
    np.array([[0]*130 + [1]*37 + [2]*3]),
    cmap=ListedColormap(class_colors),
    aspect="auto",
    interpolation="nearest"
)

strip.set_axis_off()

fig.text(
    0.19, 0.942,
    "170 genes, grouped by architecture",
    fontsize=8, color=NAVY, fontweight="normal"
)

axA.legend(
    handles=[
        Patch(facecolor=class_colors[0], label="Shared (130)"),
        Patch(facecolor=class_colors[1], label="IAV (37)"),
        Patch(facecolor=class_colors[2], label="RSV (3)")
    ],
    loc="upper left",
    bbox_to_anchor=(-0.30, -0.045),
    frameon=False,
    ncol=3,
    fontsize=8,
    handlelength=1.0,
    columnspacing=0.7
)

fig.legend(
    handles=[
        Patch(facecolor=NAVY, label="Concordant, FDR < 0.05"),
        Patch(facecolor=PALE_BLUE, label="Other concordant"),
        Patch(facecolor=ORANGE, label="Discordant, FDR < 0.05"),
        Patch(facecolor=PALE_ORANGE, label="Other discordant"),
        Patch(facecolor=GRAY, label="Not evaluable")
    ],
    loc="upper left",
    bbox_to_anchor=(0.025, 0.625),
    frameon=False,
    ncol=2,
    fontsize=8,
    handlelength=1.1,
    columnspacing=0.8
)

fig.text(
    0.025, 0.545,
    "Concordance uses original discovery effects.\n""Cellular rows: RSV versus healthy.",
    fontsize=8, color="#444444"
)

# --------------------------------------------------
# PANEL B
# --------------------------------------------------

axB = fig.add_axes([0.70, 0.685, 0.23, 0.200])

y = np.arange(len(B))
left = np.zeros(len(B))

for col, color in [
    ("matching_all4", NAVY),
    ("matching_three", PALE_BLUE),
    ("matching_fewer", ORANGE),
    ("not_evaluable_all4", GRAY)
]:

    vals = B[col].to_numpy() / B.total.to_numpy() * 100

    axB.barh(
        y, vals, left=left,
        height=0.57, color=color,
        edgecolor="white", linewidth=0.5
    )

    left = left + vals

axB.set_yticks(y)
axB.set_yticklabels(
    ["Shared core", "IAV-amplified", "RSV-amplified", "All genes"],
    fontsize=8
)

axB.invert_yaxis()
axB.set_xlim(0, 100)
axB.set_xticks([0, 25, 50, 75, 100])
axB.set_xlabel("Percentage of frozen genes")

axB.spines[["top", "right"]].set_visible(False)
axB.tick_params(axis="y", length=0)

fig.text(
    0.535, 0.925,
    "154/157",
    fontsize=20, fontweight="normal", color=NAVY
)

fig.text(
    0.535, 0.893,
    "98.1% concordant across all four seasons",
    fontsize=8, color=DARK
)

for i, row in B.iterrows():

    if row.matching_all4 / row.total > 0.18:

        x = row.matching_all4 / row.total * 50

        axB.text(
            x, i,
            f"{row.matching_all4}/{row.evaluable_all4}",
            ha="center", va="center",
            fontsize=8, color="white",
            fontweight="normal"
        )

fig.legend(
    handles=[
        Patch(facecolor=NAVY, label="4 of 4 seasons"),
        Patch(facecolor=PALE_BLUE, label="3 of 4"),
        Patch(facecolor=ORANGE, label="Fewer than 3"),
        Patch(facecolor=GRAY, label="Not evaluable in all 4")
    ],
    bbox_to_anchor=(0.535, 0.625),
    loc="upper left",
    frameon=False,
    ncol=2,
    fontsize=8,
    handlelength=1.15,
    columnspacing=0.9
)

fig.text(
    0.535, 0.545,
    "Bar labels: matching all 4 / evaluable in all 4.",
    color="#444444", fontsize=8
)

# --------------------------------------------------
# PANEL C
# --------------------------------------------------

axC = fig.add_axes([0.15, 0.140, 0.33, 0.255])

headers = [
    "IFN224",
    "Adjusted\nlogFC",
    "Season\nmatch",
    "Protein",
    "Cellular\nFDR"
]

axC.set_xlim(-0.5, 4.5)
axC.set_ylim(len(C)-0.5, -0.5)

axC.set_xticks(range(5))
axC.set_xticklabels(headers, fontsize=8)
axC.xaxis.tick_top()

axC.set_yticks(range(len(C)))
axC.set_yticklabels(C.gene, fontsize=8)

axC.tick_params(length=0, pad=4)

for spine in axC.spines.values():
    spine.set_visible(False)

effect_limit = max(
    0.1,
    np.abs(C.adjusted_logFC).max()
)

effect_norm = TwoSlopeNorm(
    vmin=-effect_limit, vcenter=0, vmax=effect_limit
)

effect_cmap = plt.get_cmap("RdBu_r")

protein_labels = {
    0: "N/E",
    1: "D",
    2: "D*",
    3: "C",
    4: "C*"
}

def tile(ax, col, row, fill, value, textcolor=DARK):

    ax.add_patch(Rectangle(
        (col-0.5, row-0.5),
        1, 1,
        facecolor=fill,
        edgecolor="white",
        linewidth=1
    ))

    ax.text(
        col, row, value,
        ha="center", va="center",
        fontsize=8,
        color=textcolor,
        fontweight="normal"
    )

for i, r in C.iterrows():

    tile(
        axC, 0, i,
        "#D8E8F1" if r.IFN224_member else "#F0E2C8",
        "In" if r.IFN224_member else "Out"
    )

    ec = effect_cmap(effect_norm(r.adjusted_logFC))

    tile(
        axC, 1, i, ec,
        f"{r.adjusted_logFC:+.2f}",
        "white" if abs(r.adjusted_logFC)/effect_limit > 0.62 else DARK
    )

    sf = (
        r.season_direction_match / r.season_evaluable
        if r.season_evaluable else 0
    )

    tile(
        axC, 2, i,
        plt.cm.Blues(0.15 + 0.65*sf) if r.season_evaluable else GRAY,
        f"{r.season_direction_match}/{r.season_evaluable}" if r.season_evaluable else "N/E",
        "white" if sf > 0.76 else DARK
    )

    pc = int(r.protein_evidence_code)

    tile(
        axC, 3, i,
        colors[pc],
        protein_labels[pc],
        "white" if pc == 4 else DARK
    )

    cf = (
        r.cellular_FDR_concordant / r.cellular_evaluable
        if r.cellular_evaluable else 0
    )

    tile(
        axC, 4, i,
        plt.cm.Blues(0.12 + 0.70*cf) if r.cellular_evaluable else GRAY,
        f"{r.cellular_FDR_concordant}/{r.cellular_evaluable}" if r.cellular_evaluable else "N/E",
        "white" if cf > 0.76 else DARK
    )

fig.text(
    0.025, 0.440,
    "10 strict candidates from 12 conditional candidates",
    fontsize=8, fontweight="normal", color=NAVY
)

cax = fig.add_axes([0.155, 0.115, 0.245, 0.012])

sm = plt.cm.ScalarMappable(
    norm=effect_norm,
    cmap=effect_cmap
)

cb = fig.colorbar(
    sm, cax=cax,
    orientation="horizontal",
    ticks=[-effect_limit, 0, effect_limit]
)

cb.set_ticklabels([
    f"{-effect_limit:.2f}", "0", f"{effect_limit:.2f}"
])

cb.ax.tick_params(labelsize=8, length=2)
cb.set_label("Adjusted direct IAV–RSV logFC", fontsize=8)

fig.text(
    0.025, 0.061,
    "C: concordant; D: discordant; *: all assays FDR < 0.05.",
    fontsize=8, color="#444444"
)

fig.text(
    0.025, 0.040,
    "Cellular: FDR-concordant / evaluable cell types.",
    fontsize=8, color="#444444"
)

fig.text(
    0.025, 0.021,
    "Candidate status does not establish IFN independence.",
    fontsize=8, color="#444444"
)

# --------------------------------------------------
# PANEL D
# --------------------------------------------------

axD = fig.add_axes([0.535, 0.175, 0.435, 0.220])

endpoints = [x[0] for x in endpoint_specs]

short_names = [
    "IAV dependency",
    "IAV high-\nconfidence",
    "RSV early\ndependency",
    "RSV viability\ndependency",
    "RSV replicated\ndependency",
    "RSV replicated\nnegative rank"
]

display_groups = classes + ["All genes"]

axD.set_xlim(-2.75, 3.5)
axD.set_ylim(5.5, -0.5)
axD.set_xticks([])
axD.set_yticks([])

for spine in axD.spines.values():
    spine.set_visible(False)

for j, group in enumerate(display_groups):

    title = [
        "Shared\n130",
        "IAV\n37",
        "RSV\n3",
        "All\n170"
    ][j]

    axD.text(
        j, -0.83, title,
        ha="center", va="bottom",
        fontsize=8, fontweight="normal",
        clip_on=False
    )

for i, endpoint in enumerate(endpoints):

    axD.text(
        -2.73, i,
        short_names[i],
        ha="left", va="center",
        fontsize=8, linespacing=1.05
    )

    for j, group in enumerate(display_groups):

        r = D.loc[
            D.endpoint.eq(endpoint) &
            D.architecture_class.eq(group)
        ].iloc[0]

        n = int(r.prespecified_signal)
        measured = int(r.rank_available)

        fraction = n / measured if measured else 0

        if measured == 0:
            fill = GRAY
        elif n == 0:
            fill = "#F2F3F4"
        elif i == 5:
            fill = plt.cm.Oranges(0.25 + 0.65*fraction)
        else:
            fill = plt.cm.Blues(0.25 + 0.65*fraction)

        axD.add_patch(Rectangle(
            (j-0.46, i-0.39),
            0.92, 0.78,
            facecolor=fill,
            edgecolor="white",
            linewidth=0.7
        ))

        axD.text(
            j, i,
            f"{n}/{measured}" if measured else "N/E",
            fontsize=8,
            ha="center", va="center",
            color="white" if fraction > 0.67 else DARK
        )

axD.axhline(
    4.5, color="#9A9A9A",
    linewidth=0.7, linestyle="--"
)

fig.text(
    0.535, 0.440,
    "Prespecified signals / genes with screen ranks",
    fontsize=8, fontweight="normal", color=NAVY
)

fig.legend(
    handles=[
        Patch(facecolor=BLUE, label="Dependency signal"),
        Patch(facecolor=ORANGE, label="Negative-selection signal"),
        Patch(facecolor="#F2F3F4", label="No prespecified signal")
    ],
    loc="upper left",
    bbox_to_anchor=(0.535, 0.142),
    frameon=False,
    fontsize=8,
    handlelength=1.15
)

fig.text(
    0.535, 0.061,
    "Historical screen rules; not causal validation.",
    fontsize=8, color="#444444"
)

fig.text(
    0.535, 0.040,
    "Molecular concordance is distinct from dependency.",
    fontsize=8, color="#444444"
)

fig.canvas.draw()
for ext in ['pdf','svg','png']:
    fig.savefig(a.out/f'Figure8.{ext}',dpi=600)
print('FONT='+font)
