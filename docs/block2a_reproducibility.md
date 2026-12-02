# Published signature benchmarking and IFN quantification

## Scope

Module 14 contains the accepted Block 2A analytical
and evidence-consolidation producers.
These are exact copies of the locally executed scripts.

The original frozen 170-gene architecture is preserved.
Conditional differential expression is not included
in this release.

## Execution requirements

Run the producers from the original project root
using the influenza_rsv Conda environment.

The producers retain their original relative input
and output paths. Repository placement does not
change those execution paths.

The repository alone is not a self-contained
end-to-end execution package. Earlier project
outputs, frozen evidence, publication-derived
references and processed expression matrices
are required.

The preceding Block 1 eligibility freeze and
Session 43 evidence are required dependencies.

The original failed execution and diagnostic
evidence remain local historical provenance.
They are not included in this public module.

## Accepted producer order

| Task | Producer | Original execution path |
|---|---|---|
| B2-A-02 | `verify_source_authority.py` | `runtime_test_logs/B2-A-02/verify_source_authority.py` |
| B2-A-03 | `audit_signature_eligibility.py` | `runtime_test_logs/B2-A-03/audit_signature_eligibility.py` |
| B2-A-04A | `qualify_statistical_background.py` | `runtime_test_logs/B2-A-04A/qualify_statistical_background.py` |
| B2-A-04B | `benchmark_published_signatures.py` | `runtime_test_logs/B2-A-04B/benchmark_published_signatures.py` |
| B2-A-05 | `quantify_ifn_gene_architecture.py` | `runtime_test_logs/B2-A-05/quantify_ifn_gene_architecture.py` |
| B2-A-06A | `qualify_ifn_scoring_inputs.py` | `runtime_test_logs/B2-A-06A/qualify_ifn_scoring_inputs.py` |
| B2-A-06B-R02 | `reconstruct_ifn_sample_scores.py` | `runtime_test_logs/B2-A-06B-R02/reconstruct_ifn_sample_scores.py` |
| B2-A-07 | `audit_scientific_interpretation.py` | `runtime_test_logs/B2-A-07/audit_scientific_interpretation.py` |
| B2-A-08A | `consolidate_block2a_evidence.py` | `runtime_test_logs/B2-A-08A/consolidate_block2a_evidence.py` |

B2-A-01 was a source inventory checkpoint.
The table lists recovered executable producers
rather than every historical checkpoint.

## Integrity verification

From the repository root:

```bash
sha256sum -c provenance/block2a/PRODUCER_SHA256.txt
```

Software versions are recorded in
`provenance/block2a/SOFTWARE_VERSIONS.tsv`.

## Correction provenance

B2-A-CORR-001 resolved ambiguous platform-specific
reference-feature selection by using the exact
previously frozen gene, identifier and probe
membership. The corrected B2-A-06B-R02 producer
is the canonical scoring implementation.

The correction did not change the frozen primary
IFN220 scores or original 170-gene architecture.

## Interpretation boundaries

- Published signature comparisons are descriptive.
- Overlapping cohorts do not constitute independent validation.
- Reference nonmembership does not establish gene novelty.
- IFN224 nonmembership does not establish biological IFN independence.
- IFN scores are standardized separately by platform.
- Conditional differential expression remains a subsequent analysis.

## Data redistribution

Raw datasets, sample-level metadata, expression
matrices, publication supplements and execution
logs are not redistributed in this module.

This module preserves accepted producer code;
fresh-clone execution has not yet been established.
