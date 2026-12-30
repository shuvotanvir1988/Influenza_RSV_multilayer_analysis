> Historical release instructions: the earlier artwork scripts in this document are recoverable at Git tag `paper1-pre-cleanup-a42e37e`. Use the [current artwork route](../scripts/17_publication_figures/Final_Artwork_v1_0/README.md) for the final figures.

# Paper 1 supplementary figures S9–S12

> **Current artwork:** the final consolidated release supersedes the review-stage layouts and pending-status text described below. Use the individual S9-S12 scripts in [Final Artwork v1.0](../scripts/17_publication_figures/Final_Artwork_v1_0/README.md), preserving the original scientific source lineage. The historical input archives are not redistributed.

This is the final four-figure artwork review batch. Visual approval is pending. No scientific model was refitted, no neural network was retrained, and no frozen inputs were edited.

| Figure | Content |
|---|---|
| S9 | Extended molecular and proteomic evidence, domain-level enrichment correspondence, and historical functional-screen magnitude associations |
| S10 | Influenza single-cell correspondence and detection-filtering sensitivity |
| S11 | Frozen neural-network sensitivity analyses (age, cell-composition proxies, matched random gene sets, external chip) |
| S12 | Frozen neural-network pathway attribution |

S9 and S10 preserve selected historical plot artwork as vector crops and use the verified protein summary for the new concordance display. Historical numerical plotting tables were not independently recovered for these crops. The former evidence-weighted priority and bridge rankings are intentionally excluded, rather than implicitly equated with the newer strict candidate definition. Molecular concordance is not a causal dependency finding, and external comparisons do not independently replicate IFN-conditional effects.

S11 and S12 retain the original v1.3 PDF bytes exactly. Their source identities must also pass the original local NN_FINAL_SHA256.txt manifest before release. The network attribution is model-specific, not a demonstration of mechanism. PNG, TIFF and SVG are derived from the preserved PDFs. All raster deliveries use nominal 600 dpi at 7-inch width, RGB, and LZW TIFF compression. Each artwork file is below 15 MB. S9/S10 use Liberation Sans for newly added text with historical artwork fonts preserved; S11/S12 preserve their original design.

## Reproduce artwork

With Python, pandas, matplotlib, PyMuPDF and Pillow installed:
```sh
python generate_S9_S12.py inputs reproduced_artwork
```
The input ZIP and original NN PDFs are included for local reproducibility; the input archive is not pushed to the public repository by the release helper. Verify SHA256SUMS.txt before use. The release helper is run from the project root, with --approve only after visual inspection. It verifies source identities and the original NN frozen manifest before release, makes a non-overwriting canonical freeze, delivers the artwork, and optionally syncs the producer and provenance to GitHub. The generated audit remains immutable; acceptance and source-manifest verification are recorded separately.
