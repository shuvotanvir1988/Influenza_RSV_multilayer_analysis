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
parser.add_argument('--data',type=Path,default=Path(__file__).resolve().parents[1]/'sources')
parser.add_argument('--output',type=Path,default=Path(__file__).resolve().parents[1]/'figures'/'Figure_02')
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
font='Liberation Sans'
assert any(f.name==font for f in fm.fontManager.ttflist), 'Install Liberation Sans'
plt.rcParams.update({
    "font.family": font,
    "font.size": 9,
    "font.weight": "normal",
    "axes.labelsize": 10,
    "axes.labelweight": "normal",
    "xtick.labelsize": 9,
    "ytick.labelsize": 9,
    "legend.fontsize": 8,
    "axes.linewidth": 1.0,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
    "mathtext.fontset": "custom",
    "mathtext.rm": font,
    "mathtext.cal": font,
    "mathtext.sf": font,
    "mathtext.tt": font,
    "mathtext.it": font+":italic",
    "mathtext.bf": font+":bold",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white"
})

CORE = "#007D73"
FLU = "#B83E3E"
RSV = "#0072B2"
GRAY = "#AEB7C0"
DARK = "#233746"

colors = {
    "Shared core": CORE,
    "Influenza-amplified": FLU,
    "RSV-amplified": RSV
}

markers = {
    "Shared core": "o",
    "Influenza-amplified": "^",
    "RSV-amplified": "D"
}

print("\n=== 4. GENERATE FOUR-PANEL ARTWORK ===")

fig = plt.figure(
    figsize=(7.0, 8.5),
    dpi=150
)

# Fixed canvas positions preserve physical dimensions.

axA = fig.add_axes([0.12, 0.65, 0.34, 0.235])
axB = fig.add_axes([0.63, 0.65, 0.32, 0.235])
axC = fig.add_axes([0.12, 0.17, 0.34, 0.30])
axD = fig.add_axes([0.625, 0.145, 0.225, 0.325])

def heading(x, y, letter, title):

    fig.text(
        x, y, letter,
        fontsize=15,
        fontweight="bold",
        color=DARK,
        ha="left",
        va="center"
    )

    fig.text(
        x + 0.045, y, title,
        fontsize=10.5,
        fontweight="bold",
        color=DARK,
        ha="left",
        va="center"
    )

heading(
    0.025, 0.965, "A",
    "Influenza A response"
)

heading(
    0.525, 0.965, "B",
    "RSV replication"
)

heading(
    0.025, 0.515, "C",
    "Pathogen amplification"
)

heading(
    0.525, 0.515, "D",
    "Expression architecture"
)

# --------------------------------------------------
# PANEL A: Original influenza A differential expression
# --------------------------------------------------

volcano_styles = [
    ("Not FDR significant", GRAY, 3),
    ("FDR significant, smaller effect", "#64748B", 4),
    ("Negative effect <= -0.5", RSV, 6),
    ("Positive effect >= 0.5", FLU, 6)
]

for name, color, size in volcano_styles:

    sub = flu[flu["plot_class"].eq(name)]

    axA.scatter(
        sub["logFC"],
        sub["minuslog10FDR"],
        s=size,
        color=color,
        linewidths=0,
        rasterized=False
    )

axA.axhline(
    -np.log10(0.05),
    color=DARK,
    lw=0.8,
    ls="--"
)

for x in [-0.5, 0.5]:
    axA.axvline(
        x,
        color=DARK,
        lw=0.7,
        ls="--"
    )

axA.set_xlabel("log$_2$ fold change")
axA.set_ylabel(r"$-\log_{10}$ FDR")

axA.text(
    0.03, 0.96,
    "3,501 FDR < 0.05",
    transform=axA.transAxes,
    fontsize=8.5,
    fontweight="normal",
    va="top",
    ha="left",
    zorder=10,
    bbox={
        "facecolor": "white",
        "edgecolor": "none",
        "pad": 2.0
    }
)

# Label the most significant original feature.
top = flu.sort_values("adj.P.Val").iloc[0]

axA.annotate(
    top["gene_symbol"],
    xy=(top["logFC"], top["minuslog10FDR"]),
    xytext=(-8, -10),
    textcoords="offset points",
    ha="right",
    va="top",
    fontsize=8.5,
    fontweight="normal",
    arrowprops={
        "arrowstyle": "-",
        "lw": 0.7,
        "color": DARK
    }
)

axA.margins(x=0.10, y=0.10)


volcano_handles = [
    Line2D(
        [], [], marker="o", linestyle="none",
        color=FLU, markersize=4,
        label=r"FDR < 0.05, log$_2$FC >= 0.5"
    ),
    Line2D(
        [], [], marker="o", linestyle="none",
        color=RSV, markersize=4,
        label=r"FDR < 0.05, log$_2$FC <= -0.5"
    ),
    Line2D(
        [], [], marker="o", linestyle="none",
        color="#64748B", markersize=4,
        label="Significant, smaller effect"
    ),
    Line2D(
        [], [], marker="o", linestyle="none",
        color=GRAY, markersize=4,
        label="Not significant"
    )
]

axA.legend(
    handles=volcano_handles,
    loc="lower center",
    bbox_to_anchor=(0.5, 1.015),
    ncol=2,
    frameon=False,
    fontsize=8,
    handlelength=0.7,
    handletextpad=0.35,
    columnspacing=0.55,
    borderaxespad=0,
    labelspacing=0.4
)


# --------------------------------------------------
# PANELS B/C: Frozen gene architecture
# --------------------------------------------------

def architecture_scatter(ax, xcol, ycol):

    for cls in classes:

        sub = plot[
            plot["architecture_class"].eq(cls)
        ]

        ax.scatter(
            sub[xcol],
            sub[ycol],
            color=colors[cls],
            marker=markers[cls],
            s=15 if cls == "Shared core" else 24,
            edgecolors="white",
            linewidths=0.25,
            zorder=3
        )

    vals = plot[[xcol, ycol]].to_numpy()

    lo = min(0, vals.min()) - 0.25
    hi = max(0, vals.max()) + 0.25

    ax.plot(
        [lo, hi],
        [lo, hi],
        color="#667085",
        lw=0.9,
        ls="--",
        zorder=1
    )

    ax.axhline(0, color="#AAB2B9", lw=0.6)
    ax.axvline(0, color="#AAB2B9", lw=0.6)

    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)

    ax.set_aspect("equal", adjustable="box")

    ax.text(
        0.04, 0.96,
        "n = 170",
        transform=ax.transAxes,
        fontsize=8.5,
        fontweight="normal",
        va="top"
    )

architecture_scatter(
    axB,
    "RSV_GPL6884_logFC",
    "RSV_GPL10558_logFC"
)

axB.set_xlabel("GPL6884 log$_2$FC")
axB.set_ylabel("GPL10558 log$_2$FC")

architecture_scatter(
    axC,
    "RSV_GPL6884_logFC",
    "IAV_logFC"
)

axC.set_xlabel("RSV log$_2$FC")
axC.set_ylabel("Influenza A log$_2$FC")

# --------------------------------------------------
# PANEL D: Complete 170-gene effect-size heatmap
# --------------------------------------------------

heat_cols = [
    "IAV_logFC",
    "RSV_GPL6884_logFC",
    "RSV_GPL10558_logFC",
    "IAV_vs_RSV_logFC"
]

matrix = plot[heat_cols].to_numpy()

vmax = float(np.abs(matrix).max())

assert vmax > 0

heatmap_cmap = LinearSegmentedColormap.from_list(
    "publication_diverging",
    [
        "#073B75",
        "#0072B2",
        "#FFFFFF",
        "#D44B43",
        "#8B1424"
    ],
    N=256
)

im = axD.imshow(
    matrix,
    cmap=heatmap_cmap,
    norm=TwoSlopeNorm(
        vmin=-vmax,
        vcenter=0,
        vmax=vmax
    ),
    aspect="auto",
    interpolation="nearest",
    rasterized=False
)

axD.set_xticks(range(4))

axD.set_xticklabels(
    [
        "IAV",
        "RSV\n6884",
        "RSV\n10558",
        "IAV vs\nRSV"
    ],
    rotation=0,
    ha="center",
    va="top",
    rotation_mode="default"
)

axD.set_yticks([])
# Systematic coverage across frozen row order; all RSV-amplified genes.
selected=[0,12,24,36,48,60,72,84,96,108,120,130,142,154,167,168,169]
# Spread the final three labels using leader lines, without moving any cells.
positions=[-4,8,20,32,44,56,68,80,92,104,116,128,140,152,164,176,188]
for row,y in zip(selected,positions):
    axD.plot([1,1.06],[row,y],transform=axD.get_yaxis_transform(),clip_on=False,lw=.45,color='#667085')
    axD.text(1.08,y,plot.iloc[row].gene_symbol,transform=axD.get_yaxis_transform(),ha='left',va='center',fontsize=8,clip_on=False)
axD.set_ylim(169.5,-0.5)
plot.assign(main_label=plot.index.isin(selected)).to_csv(TAB/'GENE_ORDER.tsv',sep='\t',index=False)
axD.tick_params(axis="x", length=0, pad=4, labelsize=8)

# Architecture class strip.

strip = fig.add_axes(
    [0.606, 0.145, 0.012, 0.325]
)

strip.imshow(
    plot["class_order"].to_numpy()[:, None],
    cmap=matplotlib.colors.ListedColormap(
        [CORE, FLU, RSV]
    ),
    vmin=0,
    vmax=2,
    aspect="auto",
    interpolation="nearest"
)

strip.axis("off")

for y in [129.5, 166.5]:

    axD.axhline(
        y,
        color="white",
        lw=1.2
    )

axD.text(
    -0.115,
    64.5,
    "130",
    transform=axD.get_yaxis_transform(),
    ha="right",
    va="center",
    color=CORE,
    fontsize=8.5,
    fontweight="normal"
)

axD.text(
    -0.115,
    148,
    "37",
    transform=axD.get_yaxis_transform(),
    ha="right",
    va="center",
    color=FLU,
    fontsize=8.5,
    fontweight="normal"
)

axD.text(
    -0.115,
    168,
    "3",
    transform=axD.get_yaxis_transform(),
    ha="right",
    va="center",
    color=RSV,
    fontsize=8.5,
    fontweight="normal"
)

cax = fig.add_axes(
    [0.635, 0.079, 0.185, 0.013]
)

cb = fig.colorbar(
    im,
    cax=cax,
    orientation="horizontal",
    ticks=[-vmax, 0, vmax]
)

cb.ax.set_xticklabels([
    f"{-vmax:.2f}",
    "0",
    f"{vmax:.2f}"
])

cb.ax.tick_params(labelsize=8, length=2)

cb.set_label(
    "log$_2$FC",
    fontsize=8.5,
    labelpad=1
)

# --------------------------------------------------
# Shared architecture legend
# --------------------------------------------------

handles = [
    Line2D(
        [], [],
        marker=markers[cls],
        linestyle="none",
        markerfacecolor=colors[cls],
        markeredgecolor=colors[cls],
        color=colors[cls],
        markersize=5.5,
        label=f"{cls} ({expected_counts[cls]})"
    )
    for cls in classes
]

fig.legend(
    handles=handles,
    loc="center",
    bbox_to_anchor=(0.5, 0.565),
    ncol=3,
    frameon=False,
    fontsize=8.5,
    handlelength=1.1,
    columnspacing=1.2,
    prop={
        "family": font,
        "size": 8.5,
        "weight": "normal"
    }
)

for ax in [axA, axB, axC]:

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax.xaxis.set_major_locator(
        MaxNLocator(nbins=5)
    )

    ax.yaxis.set_major_locator(
        MaxNLocator(nbins=5)
    )

    ax.tick_params(
        axis="both",
        width=0.9,
        length=3
    )

    for axis, limits in [
        (ax.xaxis, ax.get_xlim()),
        (ax.yaxis, ax.get_ylim())
    ]:

        lo, hi = sorted(limits)

        ticks = axis.get_majorticklocs()

        visible_ticks = [
            float(t) for t in ticks
            if lo <= t <= hi
        ]

        axis.set_major_locator(
            FixedLocator(visible_ticks)
        )

for ax in [axA, axB, axC, axD, cax]:

    for tick in (
        ax.get_xticklabels()
        + ax.get_yticklabels()
    ):
        tick.set_fontweight("normal")

# --------------------------------------------------
# Automated text geometry review
# --------------------------------------------------

print("\n=== 5. TEXT GEOMETRY AUDIT ===")

fig.canvas.draw()

renderer = fig.canvas.get_renderer()

objects = []

for t in fig.findobj(match=Text):

    if not t.get_visible():
        continue

    if t.axes is not None:
        if not t.axes.get_visible():
            continue

    if not t.get_text().strip():
        continue

    bb = t.get_window_extent(renderer)

    if bb.width <= 0 or bb.height <= 0:
        continue

    objects.append((t.get_text(), bb))

overlaps = []
outside = []

for i, (name, a) in enumerate(objects):

    if (
        a.x0 < -1 or a.y0 < -1
        or a.x1 > fig.bbox.width + 1
        or a.y1 > fig.bbox.height + 1
    ):
        outside.append(name)

    for name2, b in objects[i+1:]:

        iw = min(a.x1, b.x1) - max(a.x0, b.x0)
        ih = min(a.y1, b.y1) - max(a.y0, b.y0)

        if iw > 1 and ih > 1:

            overlaps.append({
                "text1": name,
                "text2": name2,
                "overlap_pixels2": float(iw * ih)
            })

geometry = {
    "text_objects": len(objects),
    "out_of_canvas": len(outside),
    "out_of_canvas_text": outside,
    "overlapping_text_pairs": overlaps
}

(PROV / "TEXT_GEOMETRY_AUDIT.json").write_text(
    json.dumps(geometry, indent=2) + "\n"
)

print(json.dumps(geometry, indent=2))

# --------------------------------------------------
# Export publication artwork
# --------------------------------------------------

print("\n=== 6. EXPORT ARTWORK ===")

stem = "Figure_02"

exports = []

for ext in ["pdf", "svg"]:

    p = FIG / f"{stem}.{ext}"

    kwargs = {
        "dpi": 600,
        "facecolor": "white",
        "transparent": False
    }

    if ext == "tiff":

        kwargs["pil_kwargs"] = {
            "compression": "tiff_lzw"
        }

    fig.savefig(p, **kwargs)

    record = {
        "format": ext,
        "path": str(p.relative_to(OUT)),
        "bytes": p.stat().st_size,
        "sha256": sha(p),
        "below_15_MB": p.stat().st_size < 15000000
    }

    if ext in {"png", "tiff"}:

        with Image.open(p) as image:

            dpi = image.info.get("dpi", (0, 0))

            rgb = image.convert("RGB")

            if image.mode != "RGB":

                options = {"dpi": (600, 600)}

                if ext == "tiff":
                    options["compression"] = "tiff_lzw"

                rgb.save(p, **options)

        with Image.open(p) as image:

            assert image.size == (4200, 5100)
            assert image.mode == "RGB"

            dpi = image.info.get("dpi", (0, 0))

            assert all(
                abs(float(v) - 600) < 0.1
                for v in dpi
            )

            record.update({
                "pixels": list(image.size),
                "dpi": [float(v) for v in dpi],
                "mode": image.mode,
                "bytes": p.stat().st_size,
                "sha256": sha(p),
                "below_15_MB":
                    p.stat().st_size < 15000000
            })

    exports.append(record)

    print(json.dumps(record))

plt.close(fig)

pd.DataFrame(exports).to_csv(
    PROV / "ARTWORK_EXPORT_REGISTRY.tsv",
    sep="\t",
    index=False
)

from vector_finalize import raster
raster(OUT / "Figure_02.pdf", OUT / "Figure_02")
