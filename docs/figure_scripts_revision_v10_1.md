> Historical release instructions: the earlier artwork scripts in this document are recoverable at Git tag `paper1-pre-cleanup-a42e37e`. Use the [current artwork route](../scripts/17_publication_figures/Final_Artwork_v1_0/README.md) for the final figures.

# Figure script revision

Figure 2 v10.1 and full 170-gene heatmap v1.1 use the frozen plotting tables. Run each with `--data provenance/publication_figures/Figure2 --output /path/to/new/output` from the repository root. Arial is preferred; Liberation Sans fallback is possible. Dependencies: numpy, pandas, matplotlib, Pillow.

Figures 3-11 typography scripts are PDF postprocessing, not scientific producers. They require the original review PDF and PyMuPDF; see their README. Figures 3 and 4 retain font exceptions; full visual QA remains pending. Original scientific producers remain unchanged. This update does not replace artwork or designate a new canonical freeze.
