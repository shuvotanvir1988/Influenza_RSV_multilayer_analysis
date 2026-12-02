# Block 2B: Conditional IFN analysis

## Scope

Platform-specific conditional differential expression,
alternative IFN-score definitions, direct feature
self-exclusion, sample-influence testing, and additional
composition and sex adjustment.

## Execution order

1. B2-B-I: Original model qualification.
2. B2-B-II-R02: Corrected primary limma producer.
3. B2-B-II-R03: Primary comparison and recovery.
4. B2-B-III-A: Alternative IFN sensitivity.
5. B2-B-III-B: Direct feature self-exclusion.
6. B2-B-III-C: Sample influence.
7. B2-B-IV-A: Additional covariates and integration.

The scripts retain their original project-relative paths.
Restore the corresponding runtime_test_logs directories
and prerequisite evidence before execution.

The producer registry identifies original locations and
SHA256 checksums. The historical primary producer is
superseded by the accepted B2-B-II-R02 version.

## Required inputs

- GSE38900 platform-specific expression matrices.
- Original sample mapping and design matrices.
- Block 1 eligibility freeze.
- Block 2A benchmarking and IFN scoring freeze.
- Session 19 MCP-counter estimates and composition PCs.
- Original differential-expression outputs.

This release contains scripts and protocols, not the
complete input datasets or sample-level result tables.

## Interpretation

The original 170-gene architecture is unchanged.
Twelve direct pathogen-associated candidates survive
the evaluated sensitivities separately. Ten satisfy
strict mapping and marker-overlap criteria.

Conditional associations do not establish biological
IFN independence or causal regulation. Conditional
replication on GPL10558 remains limited.
