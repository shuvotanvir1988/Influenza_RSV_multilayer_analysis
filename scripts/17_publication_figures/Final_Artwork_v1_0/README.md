# Paper 1 — final artwork reproduction v1.0

This release contains the approved final 24-figure artwork. Repository cleanup v2.1
retired obsolete candidate artwork producers to Git history, without modifying
any final figure entry point, source artwork, frozen plotting input or QA result.

- Main Figures 1–11, supplementary Figures S1–S12, and Full170 heatmap.
- A separately named Python entry point for every figure, plus two common helpers.
- Exact source artwork, frozen plotting inputs, and release QA records.
- Vector PDF and SVG plus RGB 600-dpi PNG and TIFF are generated locally.
  The generated exports are intentionally not committed in this directory.

## Reproduction

From this directory, in WSL/Linux with Inkscape and Liberation Sans installed
and a Python environment with the packages in requirements.txt:

    sha256sum -c SHA256SUMS.txt
    python scripts/generate_Figure02.py
    python scripts/generate_FigureS07.py
    bash regenerate_all.sh

There are 24 entry points. Output defaults to the ignored figures/ directory.
For an individual figure, consult its --help options.
The scripts depend on the included source SVG/PDF or frozen summary inputs.
The original Figure 1 data producer is retained in provenance/artwork_source_producers.
Seven obsolete candidate/revision scripts are recoverable from the tag
`paper1-pre-cleanup-a42e37e`. The original release manifest is preserved verbatim as
provenance/ORIGINAL_FINAL_ARTWORK_SHA256SUMS.txt; verify that historical manifest
at the tag. SHA256SUMS.txt now covers retained active payloads. Existing necessary
scientific producers remain in their previous repository locations. The release does not refit statistical
models, recompute differential expression, or validate analyses from raw data.

Figure 2D uses 17 named representative genes and the complete heatmap contains
all 170 gene labels. The frozen expression table and volcano table are identical
to the repository's existing provenance/publication_figures/Figure2 copies.
S7 uses original PDF heatmap pixels plus frozen C/D plotting tables; S10 retains
the original vector scientific content with an external legend.
Historical supplementary artwork may retain its embedded fonts; some
PDF-derived SVG glyphs are outlined rather than editable text.
S8, S9 and Full170 use 10-inch width for electronic supplementary readability.

The QA files describe the already-produced and reviewed release, not the hashes
of newly generated outputs, which may depend on local tool versions.
SHA256SUMS.txt validates every committed release input and script.
