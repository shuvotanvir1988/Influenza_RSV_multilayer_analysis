# Paper 1: current reproducibility index (cleanup v2.1)

This is the current entry point for the influenza/RSV manuscript's code,
figure artwork and supplementary-table provenance. It supersedes previous
figure/table counts, not the frozen scientific analyses.

## Current publication materials

| Material | Count | Authoritative entry point |
|---|---:|---|
| Main figures | 11 | [Final Artwork v1.0](../scripts/17_publication_figures/Final_Artwork_v1_0/README.md) |
| Numbered supplementary figures | 12 | [Artwork figure map](../workflow/FIGURE_TO_SCRIPT_MAP.tsv) |
| Complete 170-gene heatmap | 1 | Same artwork map (Full170) |
| Graphical abstract | 1 | [Approved v1.1](../scripts/p1_additional_evidence/graphical_abstract/v1.1/README.md) |
| Supplementary table groups | 12 | [Table v2.1 instructions](supplementary_tables_v2.1_reproducibility.md) |

Each of the 24 figure outputs has its own current script and final release
inputs. The graphical abstract is generated independently. The final vector
artwork scripts reproduce approved plots from frozen plotting data or source
vectors, not fresh analysis from raw data. Some historical supplementary SVG
text is outlined. The 12 table groups are the three submission workbooks,
not 13 older source workbooks. See the current [figure map](../workflow/FIGURE_TO_SCRIPT_MAP.tsv)
and [table map](../workflow/TABLE_TO_SCRIPT_MAP.tsv).

## Scientific reproducibility

Use [analysis execution order](../workflow/ANALYSIS_EXECUTION_ORDER.md),
[reproducibility guide](reproducibility_guide.md), and the full
[script/artifact registry](../workflow/SCRIPT_TO_OUTPUT_MAP.tsv).
The numbered analysis modules 01–11, 14–17, two additional evidence releases,
table source generation, and source plotting producers are deliberately retained.
Not every producer is standalone: source raw matrices, original layouts and
historical workbook inputs may be required. The original Session 26 CRISPR
execution script was not recovered. No scientific claim or raw-data validation
was changed by this cleanup.

## Integrity verification

Run from repository root:

```bash
sha256sum -c provenance/manifests/SCRIPT_SHA256SUMS_v2.1.txt
(cd scripts/17_publication_figures/Final_Artwork_v1_0 && sha256sum -c SHA256SUMS.txt)
(cd scripts/p1_additional_evidence/graphical_abstract/v1.1 && sha256sum -c SHA256SUMS.txt)
```

The active manifest covers 308 files in scripts/, including 214 code files.
All current figure entry points, source artwork, frozen data, table pipeline and
graphical abstract are unchanged. The artwork and older spacing release active
checksum manifests were refreshed solely to account for retired code and updated
documentation; the original manifests are preserved verbatim in provenance.
Earlier source manifests describe their original snapshots.

## Cleanup

The audited baseline is `a42e37ed57960cafac6bb643548e24b232bb2133`. The active branch
retires 43 obsolete code files plus one superseded instruction file, including
all seven historical table-generation utilities and superseded figure artwork
and candidate scripts. The exact original files remain recoverable at
`paper1-pre-cleanup-a42e37e`.

Use the [retired code register](../workflow/RETIRED_CODE_REGISTER.tsv) for
original paths, SHA256 and replacements. The [retained dependency list](../workflow/RETAINED_DEPENDENCIES.tsv)
identifies older scientific producers that still generate frozen expression,
regulatory or supplementary table source data. The current supplementary table
pipeline consumes approved frozen historical workbooks; to rebuild those earlier
workbooks, check out the baseline tag in a separate worktree and obtain the original
inputs. Not all approved local workbook inputs are part of GitHub.
No raw-data reanalysis was conducted. Historical analytical audit copies and
scientific sensitivity scripts are not redundant artwork code.

## Public supplementary scientific data v1.0

The separate [supplementary data release](../data/publication_supplementary/v1.0/README.md)
indexes verified scientific source tables, historical extracts, the additional
Figure 10/11 aggregate evidence, and full primary DE already in the repository.
See its data dictionary and exclusion register; participant-level data and
unresolved third-party resource memberships are held outside the public release.
