# Influenza/RSV Paper 1 — supplementary scientific data v1.0

This is a separate data release, not new supplementary table numbering.
The scientific authority is the author-approved supplementary table package v2.1
(archive SHA-256 `862162fca249d540d0b09e54006deca378b1fb9e7c05d8240f49a89a53c9e1b6`) and the
later clinical-severity and paired RSV trajectory aggregate evidence already in
the repository. No statistical models were rerun.

## Contents
- 130 exact directly collected scientific source files, plus 4 derived public copies with two sample-identifier columns removed (all other cells verified unchanged).
- 28 historical worksheet extracts, clearly marked historical. These document earlier definitions and are not authority for revised claims. Their original workbook hashes and verified extract hashes are distinct.
- 9 exact aggregate evidence files supporting main Figures 10 and 11 (not numbered tables).
- Four full primary gene-level DE result files already indexed in GitHub, listed with repository paths and frozen hashes in ALREADY_AVAILABLE_PRIMARY_DE.tsv. These are not embedded in the portable archive; the GitHub installer verifies their actual bytes.
- DATA_INDEX.tsv maps each released file to table group, worksheet, source, figure context and SHA-256. Group-level figure mapping is contextual, not a claim every source is directly plotted.
- DATA_DICTIONARY.tsv inventories the exact observed columns, storage types and common field meanings; consult the original analysis and workbook for source-specific units and definitions.
- EXCLUDED_AND_REDACTED.tsv records 10 participant-level files, 3 source membership/assay mapping files, and 2 internal registries excluded, plus 4 originals replaced by public derivatives. Originals remain intact in the approved private archive. This release does not expunge any pre-existing Git history or previously published figure-source files.

The associated portable archive has 171 data files. On GitHub, 47 exact duplicates
are represented by their existing repository paths instead of new copies.
Use the repository_path column when reading from GitHub and the release_file
column for this standalone archive. The four indexed primary DE files are separate.

## Use and attribution
Files are tab-delimited text, some gzip compressed. Missingness conventions,
numeric precision and original signs are preserved. Histories and sensitivity
results are not necessarily the primary scientific claim authority. Cite the
manuscript and each original source dataset/reference. See SOURCE_ATTRIBUTION_AND_ACCESS.tsv.
GEO availability is not a blanket redistribution license; raw participant data,
raw assay matrices and unresolved standalone resource memberships are not included.
MSigDB/Reactome pathway results are author-computed; honor the underlying database
attribution terms. No blanket license is asserted for third-party materials.
This is a conservative content/rights screen, not exhaustive legal clearance.

For the GitHub layout, from repository root use
`sha256sum -c data/publication_supplementary/v1.0/REPOSITORY_SHA256SUMS.txt`.
