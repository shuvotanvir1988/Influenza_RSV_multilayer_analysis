# Paper 1 — final artwork reproduction v1.0

This additive release supersedes the previous figure artwork formatting scripts
for the final 24-figure set, without replacing existing scientific-generation
scripts, frozen tables, or earlier checksum manifests in the repository.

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
Historical source producers are archived under provenance/artwork_source_producers;
they are not new full analytical pipelines and may require the original repository
and historical input layout. Existing canonical scientific producers are retained
in their previous repository locations. The release does not refit statistical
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
