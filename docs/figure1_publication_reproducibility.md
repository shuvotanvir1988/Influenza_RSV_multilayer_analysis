# Figure 1 publication reproducibility

> **Current artwork:** use [Figure 1 final entry point](../scripts/17_publication_figures/Final_Artwork_v1_0/scripts/generate_Figure01.py) and the [final artwork README](../scripts/17_publication_figures/Final_Artwork_v1_0/README.md). The material below documents the earlier source freeze, not the current final export. Scientific source lineage is retained; current artwork does not rerun analysis.

Canonical version: Figure 1 v17.

## Scientific scope

Integrated study design covering 241 discovery samples,
the replicated 170-gene architecture, systems-level
characterization, and external multilayer evaluation.

The original architecture contains 130 shared-core,
37 influenza A-amplified, and 3 RSV-amplified genes.

No frozen scientific results were modified.

## Artwork specifications

- Four panels, A-D
- Physical dimensions: 7 x 8.5 inches
- Raster resolution: 600 dpi
- Raster dimensions: 4200 x 5100 pixels
- Font used for accepted artwork: Arial
- Raster color mode: RGB
- TIFF compression: lossless LZW
- Exports: PDF, SVG, EPS, PNG, TIFF
- All five accepted exports below 15 MB
- Automated text-overlap pairs: zero

## Runtime

Python 3.12 environment with:

- Matplotlib 3.11.1
- pandas 3.0.5
- Pillow 12.3.0

## Execution

Run from the original analysis project or supply its
location explicitly:

```bash
python scripts/17_publication_figures/Final_Artwork_v1_0/provenance/artwork_source_producers/generate_Figure1_v17.py \
    --root /path/to/Influenza_RSV_Project \
    --output /path/to/figure1_output
```

The producer requires the frozen analytical inputs
identified in SOURCE_SHA256.tsv.

The public repository does not contain every required
analytical input. Standalone execution from a clean
public clone is therefore not established.

Arial must be available locally to reproduce the
accepted typography. Font files are not distributed.

The canonical artwork hashes describe the accepted
exports. Byte-identical regeneration across software
versions or operating systems is not guaranteed.

LOCAL_ACCEPTANCE.json records the pre-release local
acceptance state. Remote synchronization is verified
separately after publication.
