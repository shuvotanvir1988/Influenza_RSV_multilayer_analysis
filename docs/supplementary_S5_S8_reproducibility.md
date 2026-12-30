> Historical release instructions: the earlier artwork scripts in this document are recoverable at Git tag `paper1-pre-cleanup-a42e37e`. Use the [current artwork route](../scripts/17_publication_figures/Final_Artwork_v1_0/README.md) for the final figures.

# Paper 1 — supplementary figures S5–S8 review package

> **Current artwork:** the final consolidated release supersedes the review-stage layouts and pending-status text described below. Use the individual S5-S8 scripts in [Final Artwork v1.0](../scripts/17_publication_figures/Final_Artwork_v1_0/README.md), preserving the original scientific source lineage. The historical input archives are not redistributed.

Visual acceptance pending. No existing frozen source has been modified, and no models have been refitted. Nineteen source registry records (16 tables, 3 historical PDFs) have been checked against their provided SHA256 values.

- S5: published-signature mapping sensitivity, IFN224 membership (including common/probe mapping), model sensitivity, and focused self-exclusion. Reference exclusion is not biological IFN independence.
- S6: retain historical S5 v14 composition robustness artwork, with its original PDF bytes unchanged. Composition-adjusted associations remain observational; the plot does not establish independence from cell mixture.
- S7: retain historical regulator-activity and target-coverage panels as aligned vector crops; add regulon Jaccard overlap and cell-type support summaries. The 37 and 13 sets overlap by eight regulators (42 total). Historical cell-type directional and FDR-support counts are distinct and not necessarily nested. No causal interpretation.
- S8: distinguish historical rank enrichment for IAV pathways/domains from the newer measured-background matched enrichment analyses. The matched architecture tests yield 0/63 FDR-significant results, with 18 insufficient-coverage records. Matched regulon tests yield 0/756 significant results. Panel D displays the median (white tick), interquartile range (thick line), and observed range (thin line) of 42 enrichment ratios per context/scope, not confidence intervals. Historical and matched analyses use different endpoints/nulls and are not equivalent.

Historical vector panels are verified against the original review archive, but detailed historical numerical plotting data for those panels were not independently reconstructed. S6 retains historical typography and aspect ratio; S7 historical heatmap labels are small and should be checked in the vector PDF at publication size. Newly drawn panels use Liberation Sans (Arial if installed). PDF, SVG, PNG and RGB LZW TIFF exports are included, all below 15 MB; raster width 4200 px at 600 dpi. S6 has a shorter aspect ratio inherited from its original PDF. EPS not included. PDF/TIFF are the primary formats. Check visual appearance before accepting.

## Verify and reproduce
From extracted package: `sha256sum -c SHA256SUMS.txt`.

Requires Python, NumPy, pandas, Matplotlib, Pillow and PyMuPDF.

```bash
python generate_S5_S8.py inputs/Influenza_Paper1_Supplementary_Review.zip reproduced_artwork
```

Keep input archives and raw source-evidence tables private unless separately authorized for public release. The release helper sends only the producer, reproducibility documentation, manifest and provenance records; no artwork or raw source archives. Use the helper only after explicit visual acceptance.
