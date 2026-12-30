# Paper 1 Figure 9 — spacing revision v1.4

This version is the user-reviewed spacing correction of the supplied, released
Figure 9 v1.3 vector art. It is not a whole-manuscript typography freeze and does
not replace earlier scientific analysis or figure-generation code.

## Scope
- Gap between A/B and C/D at the 7-inch publication width: 4.386 to 29.822 pt.
- Lower panel heading top alignment difference: 0 pt.
- Additional top and bottom margins.
- All 85 SVG text strings and four Matplotlib axes group contents are preserved;
  only whole-axis translations and canvas geometry changed.
- No new statistical tests, fitted models, network weights, or data were
  generated or altered. Font harmonization is intentionally deferred.
- The original source SVG/PDF are included unchanged. The original SVG is the
  input to the presentation-only script; the source PDF is retained for comparison.

## Files
- `source/`: unchanged v1.3 PDF and SVG.
- `figure/`: approved v1.4 PDF (7-inch vector), editable SVG, 4200 px 600-DPI PNG,
  and screen-resolution preview.
- `scripts/`: reproducible SVG layout transformation and export.
- `provenance/`: original rendered-output QA record; its pre-approval review
  status is retained for provenance. The user subsequently approved GitHub
  synchronization of this spacing revision.
- `SHA256SUMS.txt`: SHA-256 manifest of the payload.

## Reproduce

Requires Python 3, lxml, and Inkscape on PATH. From this directory:

```bash
sha256sum -c SHA256SUMS.txt
python3 scripts/Paper1_Figure9_Spacing_v1_4.py \
    --source source/Figure9_SUBMISSION_v1.3_neural_network.svg \
    --out reproduced
```

Use a new, empty output directory. Exports may have different byte checksums
if Inkscape/rendering dependencies or PDF creation metadata differ; the
transformation itself verifies the axes content and row spacing. The approved
vector/raster files and their exact SHA-256 values are retained here.
