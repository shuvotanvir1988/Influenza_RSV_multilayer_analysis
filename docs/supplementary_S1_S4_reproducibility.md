> Historical release instructions: the earlier artwork scripts in this document are recoverable at Git tag `paper1-pre-cleanup-a42e37e`. Use the [current artwork route](../scripts/17_publication_figures/Final_Artwork_v1_0/README.md) for the final figures.

# Paper 1 — supplementary figures S1–S4 review package

> **Current artwork:** the final consolidated release supersedes the review-stage layouts and pending-status text described below. Use the individual S1-S4 scripts in [Final Artwork v1.0](../scripts/17_publication_figures/Final_Artwork_v1_0/README.md), preserving the original scientific source lineage. The historical input archives are not redistributed.

**State:** scientific-source and technical checks passed; visual acceptance and GitHub synchronization pending. No analytical models refitted and no frozen inputs changed.

- S1: post-collapse discovery QC, original frozen v6 PDF preserved byte-for-byte.
- S2: differential-expression robustness, original frozen v4 PDF preserved byte-for-byte.
- S3: two panels from frozen v10: derivation and all 37 influenza-amplified genes (12 largest differences labeled); redundant architecture panels removed. Comparative delta-logFC is influenza-vs-control minus RSV-vs-control, not the fitted direct contrast.
- S4: four panels redrawn from frozen v4 source tables. All 25 significant Hallmark and 10 representative significant Reactome pathways match the current GSEA authority exactly for NES, FDR, nominal P, ES, size and leading-edge membership. Five historical IFN leading-edge recurrence records were independently cross-checked. Other recurrence and theme summaries remain manifest-verified historical values, not new GSEA results.

Artwork: PDF, SVG, PNG and RGB LZW-compressed TIFF; raster artwork at a nominal 7-inch width and 600 dpi. Original S1–S2 vector PDFs retain their original page dimensions and typography; newly drawn S3/S4 use Liberation Sans (Arial if available). PDF/TIFF are the primary review/submission formats. EPS is not included. All artwork files are below 15 MB. The SVGs use outlined PDF text. Source TSVs and historical producers are included, as are both original input archives for independent reproduction.

## Verify
From this directory: `sha256sum -c SHA256SUMS.txt`.

## Reproduce
Requires Python, NumPy, pandas, SciPy, Matplotlib, Pillow and PyMuPDF. Do not overwrite the accepted artwork; write to a new directory:

```bash
python generate_S1_S4.py inputs/Influenza_Paper1_Supplementary_Review.zip inputs/Paper1_Supplementary_S1-S4_Source_Audit.zip reproduced_artwork
```

The script checks input manifest records and records missing historical PNG/SVG/log assets explicitly (not needed to recreate this set). Font and metadata differences between systems can change artwork checksums without changing data; compare plotting tables and audit results. Do not treat reference exclusion as proof of biological IFN independence.

Keep the input archives private unless their contents are separately authorized for public release. The final GitHub release should include only authorized code and provenance, following visual acceptance.
