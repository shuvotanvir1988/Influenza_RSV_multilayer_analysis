# Figure 2 publication reproducibility

> **Current artwork:** use [Figure 2 final entry point](../scripts/17_publication_figures/Final_Artwork_v1_0/scripts/generate_Figure02.py) and the [final artwork README](../scripts/17_publication_figures/Final_Artwork_v1_0/README.md). The material below documents the earlier source freeze, not the current final export. Scientific source lineage is retained; current artwork does not rerun analysis.

Canonical version: Figure 2 v9.

## Scientific scope

- Original influenza A differential expression: 25,440 features.
- FDR-significant influenza A features: 3,501.
- Frozen replicated architecture: 170 genes.
- Shared core: 130.
- Influenza-amplified: 37.
- RSV-amplified: 3.
- Heatmap: 170 genes across four original contrasts.
- Original log2 fold changes with linear symmetric normalization.
- No new differential-expression models or scientific changes.

Panel B represents replication within the selected architecture,
not an unbiased genome-wide replication analysis.

## Producer

scripts/17_publication_figures/Figure2/generate_Figure2_v9.py

Run from the reconstructed Influenza_RSV_Project workspace:

```bash
python generate_Figure2_v9.py --root /path/to/Influenza_RSV_Project
```

The producer requires the original project inputs and their
recorded directory structure. The source registry identifies
the eight verified scientific dependencies.

The SOURCE_RECOVERY_SUMMARY.json file corresponds to:

runtime_test_logs/P3-04-F02-A/FINAL_SUMMARY.json

The protected-source registry is expected at:

logs/session44/B1-FREEZE/BLOCK1_ELIGIBILITY_FREEZE_v1.0/PROTECTED_SOURCE_SHA256.tsv

The plotting tables are provided for inspection and verification.
They do not replace the original producer dependencies.

Python 3.12, pandas, NumPy, Matplotlib and Pillow are required.
Arial must be available locally. No font files are redistributed.

## Artwork

- Four panels.
- Canvas: 7 x 8.5 inches.
- RGB raster exports: 600 dpi.
- TIFF: lossless LZW compression.
- PDF, SVG, EPS, PNG and TIFF exports.
- All accepted exports below 15 MB.

The local canonical freeze and artwork checksums are recorded
in the provenance directory.

Standalone execution from a fresh public repository checkout
has not been independently demonstrated.
