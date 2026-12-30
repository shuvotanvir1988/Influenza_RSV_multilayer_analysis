#!/usr/bin/env python3
"""Presentation-only spacing revision of the released Figure 9 vector SVG.

No statistical inputs, plots, labels, or plotted coordinates are regenerated.
The four existing Matplotlib axes groups are retained: translation only.
Requires Python 3, lxml, and Inkscape on PATH.
"""
from pathlib import Path
from lxml import etree
import argparse
import copy
import csv
import hashlib
import re
import subprocess
import math

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def run(*args):
    return subprocess.run(args, check=True, text=True, capture_output=True).stdout

def group_bounds(path):
    rows = csv.reader(run("inkscape", str(path), "--query-all").splitlines())
    return {r[0]: tuple(map(float, r[1:])) for r in rows if len(r)==5}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    source = args.source.resolve()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    stem = "Figure9_SUBMISSION_v1.4_neural_network_spacing"
    svg = out / (stem + ".svg")
    pdf = out / (stem + ".pdf")
    png = out / (stem + ".png")
    preview = out / (stem + "_PREVIEW.png")
    for target in (svg, pdf, png, preview):
        if target.exists():
            raise FileExistsError(f"Refusing to overwrite {target}")

    tree = etree.parse(str(source), etree.XMLParser(remove_blank_text=False))
    root = tree.getroot()
    ns = {"s": "http://www.w3.org/2000/svg"}
    fig = root.xpath('//*[@id="figure_1"]')[0]
    vb = list(map(float, root.get("viewBox").split()))
    assert vb[:2] == [0.0, 0.0]
    w,h = vb[2:]
    assert abs(w-1664.39952)<0.002 and abs(h-1304.396159)<0.002, "Wrong source canvas"
    axes = [root.xpath(f'//*[@id="axes_{i}"]')[0] for i in range(1,5)]
    assert all(a.getparent() is fig and not a.get("transform") for a in axes)
    labels = ["A   Internal and external validation",
              "B   Interferon sensitivity",
              "C   Weighted neural-network architecture",
              "D   Published signature benchmarks"]
    source_strings = [t.text for t in root.xpath("//s:text", namespaces=ns)]
    for a,label in zip(axes,labels):
        assert any(t.text==label for t in a.xpath(".//s:text",namespaces=ns))
    original_groups = [etree.tostring(a, method="c14n") for a in axes]
    top = 28.0
    row_gap = 80.0
    bottom = 20.0
    # Translate full rows. D receives 4 extra points to align its title
    # with the C title while preserving every element in that panel.
    translations = [top, top, top+row_gap, top+row_gap+4.]
    for a, dy in zip(axes,translations):
        a.set("transform", f"translate(0 {dy:g})")
    new_h = h+max(translations)+bottom
    root.set("viewBox", f"0 0 {w:.6f} {new_h:.6f}")
    # Export at the paper's 7-inch width rather than the old 23-inch canvas.
    # The viewBox preserves all original relative plot dimensions and sizes.
    root.set("width", "504pt")
    root.set("height", f"{new_h*504/w:.6f}pt")
    bg = fig.xpath('./s:g[@id="patch_1"]/s:path',namespaces=ns)[0]
    bg.set("d",f"M 0 {new_h:.6f} L {w:.6f} {new_h:.6f} L {w:.6f} 0 L 0 0 z")
    assert [t.text for t in root.xpath("//s:text", namespaces=ns)]==source_strings
    # Subtrees MUST be byte-equivalent when the sole translation is removed.
    for a, canonical in zip(axes,original_groups):
        dup=copy.deepcopy(a)
        del dup.attrib["transform"]
        # canonicalization inherited namespace context is verified by restoring
        # transform temporarily in the original tree.
        saved=a.attrib.pop("transform")
        assert etree.tostring(a, method="c14n")==canonical
        a.set("transform",saved)
    tree.write(str(svg), xml_declaration=True, encoding="utf-8", doctype=tree.docinfo.doctype)
    run("inkscape", str(svg), "--export-type=pdf", f"--export-filename={pdf}")
    run("inkscape", str(svg), "--export-type=png", "--export-dpi=600", f"--export-filename={png}")
    run("inkscape", str(svg), "--export-type=png", "--export-width=1800", f"--export-filename={preview}")
    # Bounding-box measurements from both files, converted from Inkscape CSS px
    # to effective points at exactly 7 inches.
    old=group_bounds(source)
    new=group_bounds(svg)
    old_scale=504.0/(w*96/72)
    new_scale=72.0/96
    def gap(b):
        return min(b["axes_3"][1],b["axes_4"][1])-max(
            b["axes_1"][1]+b["axes_1"][3],b["axes_2"][1]+b["axes_2"][3])
    old_gap=gap(old)*old_scale
    new_gap=gap(new)*new_scale
    assert new_gap>25 and new_gap>old_gap+20
    assert abs(new["text_48"][1]-new["text_83"][1])*new_scale<0.1
    lines=[
        f"SOURCE_SHA256={sha(source)}",
        f"TEXT_STRINGS_UNCHANGED={len(source_strings)}",
        "AXES_SUBTREE_CONTENT_UNCHANGED_EXCEPT_ROOT_TRANSLATION=4/4",
        f"ORIGINAL_ROW_GAP_AT_7IN_PT={old_gap:.3f}",
        f"REVISED_ROW_GAP_AT_7IN_PT={new_gap:.3f}",
        f"LOWER_TITLE_TOP_ALIGNMENT_DIFFERENCE_PT={abs(new['text_48'][1]-new['text_83'][1])*new_scale:.3f}",
        "OUTPUT_PUBLICATION_WIDTH_PT=504",
        "SCOPE=spacing only; no font edits, no statistical reruns",
        f"SVG_SHA256={sha(svg)}",
        f"PDF_SHA256={sha(pdf)}",
        f"PNG_SHA256={sha(png)}",
        f"PREVIEW_SHA256={sha(preview)}",
    ]
    (out/"Figure9_spacing_QA.txt").write_text("\n".join(lines)+"\n")
    print("\n".join(lines))
if __name__=="__main__":
    main()
