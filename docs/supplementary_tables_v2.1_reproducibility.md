# Paper 1 — revised supplementary tables v2.1 (author-approved package)

This package reorganizes the 13 previous workbooks into 12 manuscript-facing supplementary table groups, with the frozen revised evidence as the scientific authority. No models were rerun and no original scientific files were modified.

## Usage
- `Tables/`: 12 individually numbered editable workbooks for author review; each README explains interpretation and identifies every data source.
- `Submission_Tables/`: three consolidated Excel workbooks containing the same 12 numbered tables (S1–S4, S5–S8, S9–S12). Use these **instead of** the 12 separate workbooks at submission, after final manuscript cross-reference checks. ASM permits a maximum of ten overall supplemental files for revision; reserve the remaining files for the supplementary figures/legends. Excel is an accepted supplemental file format; maximum 15 MB per file (nonvideo). See https://journals.asm.org/writing-your-paper?journal=spectrum .
- `Supplementary_Data/S1`–`S12`: exact-byte copies of 142 collected current scientific source tables (the remaining two are audit-only registries in Provenance), including full gene-level DE robustness tables, GSEA results, all external contexts, statistical tests including null results, and neural-network details. Not an additional numbered table; retain for data availability and reproducibility rather than uploading all files individually. Historical extracts are labelled separately and preserve earlier figure-support analyses, not updated claim authority.
- `Provenance/`: source-to-table registry, old-to-revised worksheet crosswalk, received source selection and collection receipt, manifest evidence, scientific and workbook re-verification records, and producer scripts. These are audit/reproducibility files, not journal supplemental items.

## Minor revisions in v2.1
- Long text wraps with expanded row heights; scientific worksheet values and headers are unchanged.
- Cohort denominators and statistical abbreviations are clarified in each workbook README.
- Two internal claim-authorization registries are moved to Provenance/Internal_Claim_Registries; all scientific source bytes are preserved.
- All four full primary DE files were verified locally against the frozen Figure 2 source registry. Their repository paths and checksums are listed below.

## Important interpretation
The frozen architecture remains 130 shared core, 37 influenza-amplified, 3 RSV-amplified. The IFN-reference exclusions and conditional models do not establish biological independence. The primary conditional candidate set is 12; the strict subset is 10. GSE157240 is exploratory. GSE155925 results are model-dependent. The new functional tests include all negative results: 0/63 architecture tests and 0/756 degree-matched regulon tests. Historical rank/threshold findings do not establish causal dependency. The neural network has no established nonlinear advantage over simpler models.

Source values were copied; identifier-like values are text, numeric results are Excel numeric values (subject to Excel floating-point representation), and original strings denoting missingness are retained. Consult exact TSV files for full textual precision. Historical sheets have prefixes Hist_ or Historical_ (cohort metadata excepted); original historical column names are retained for traceability. No new statistical conclusions are implied by historical fields.

## Reproduction
The source ZIP is the input to `Provenance/Producer/prepare.py` (Python with openpyxl read-only used to recover original baseline worksheet cells), which verifies source receipts and creates the v2.0 worksheet matrix specifications. Then run revise_specs.py with the v2.0 spec directory, package root and a new v2.1 spec directory. `build.mjs` produces Excel files with the Node package @oai/artifact-tool. `verify.py` reads output workbooks using openpyxl and compares all cells to the specifications. This environment's workbook producer dependency may not be installed in the project's existing conda environment. Inputs and per-source SHA256 values are in the registry. The exact author-approved review archive was frozen locally without changing the original scientific workbooks. The verification records retained from review describe the historical pre-release state; FINAL_ACCEPTANCE and the primary DE repository index record the final release.

## Submission status
Author approval, local canonical freezing and full primary DE verification are complete. The final legend/cross-reference audit against the revised manuscript remains pending. Do not submit the review ZIP itself.

## Repository primary differential-expression data
- `data/publication_tables/primary_DE_v2.1/GPL10558_RSV_acute_vs_control_full_DE.tsv` (SHA256: `370758a91f4b45356c1da85d7682b8ac35edcf2acf6dfbbf15a9cd64ddb06888`)
- `data/publication_tables/primary_DE_v2.1/GPL6884_RSV_acute_vs_control_full_DE.tsv` (SHA256: `36e923539dbd7460c23021c33c5f69e2ef66c6c99f3aab4ed1a564d49fe9d29a`)
- `data/publication_tables/primary_DE_v2.1/GPL6884_InfluenzaA_vs_control_full_DE.tsv` (SHA256: `f4b701750bdfe6c0683a2598bafe2b9a35280820c5e378cbcfee6eeae7a6e47f`)
- `data/publication_tables/primary_DE_v2.1/GPL6884_InfluenzaA_vs_RSVacute_full_DE.tsv` (SHA256: `6791456ec5fc6847cd10cac9bc35a3b854adefed61ea937f58bfaa8eb848156c`)

The repository contains producers, provenance and the verified full primary gene-level DE data. Participant-level workbooks and metadata are retained in the approved local submission package and are not included in this repository release.

## Historical source-workbook producers
The earlier 13-workbook generation and staging scripts are recoverable at Git tag `paper1-pre-cleanup-a42e37e`. The current S1–S12 package uses the previously approved frozen source workbooks, not fresh generation of the historical tables. To reproduce the earlier workbooks use that tag and their original input archives.

## Public supplementary scientific data v1.0

The separate [supplementary data release](../data/publication_supplementary/v1.0/README.md)
indexes verified scientific source tables, historical extracts, the additional
Figure 10/11 aggregate evidence, and full primary DE already in the repository.
See its data dictionary and exclusion register; participant-level data and
unresolved third-party resource memberships are held outside the public release.
