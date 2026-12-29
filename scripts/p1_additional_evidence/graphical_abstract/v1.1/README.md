# Paper 1 graphical abstract, v1.1

Approved graphical abstract for the draft manuscript on the influenza A and RSV
host-response architecture. The figure is generated entirely by Python and
Inkscape from the frozen aggregate results; no patient-level data or new analyses
are included.

- Editable SVG and vector PDF are the reviewed exports.
- Python source retains the frozen aggregate result registry, including the
  negative functional screen result for transparency. The CRISPR panel is not
  displayed in this approved graphical abstract. The manuscript is unchanged.
- STAT/IRF activity is expression-inferred. TRIM25 is positively associated
  with severity in both the IAV and complementary mixed-influenza cohorts.
  These analyses do not demonstrate causality.
- The R1 trajectory reflects paired shared-core changes; cross-study participant
  overlap remains unresolved.

## Reproduce

Requires Python 3.9+ and Inkscape on PATH.

    python Paper1_Graphical_Abstract_v1_1.py --outdir ./regenerated

The script exports PDF, editable SVG, and 600-DPI PNG (7200 x 4160 pixels).
The reviewed SVG and PDF are preserved byte-for-byte in this release. PDF and
raster renderings may vary across Inkscape versions and installed fonts.
The high-resolution PNG is regenerated locally rather than committed.

## Verify

    sha256sum -c SHA256SUMS.txt
