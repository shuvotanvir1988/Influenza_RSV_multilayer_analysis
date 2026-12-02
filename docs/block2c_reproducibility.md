# Block 2C: External and longitudinal validation

## Scope

GSE73072: seven participant-level primary models and
seven observed-time-weighted sensitivity models.

GSE157240: two exploratory influenza-versus-healthy models.

The deposited expression scale was retained without an
additional transformation. Exact transformation provenance
for GSE157240 remains unresolved. Its results are provisional.

## Execution

Run the producers from the original Influenza_RSV_Project
working directory with the frozen Block 1, Block 2A and
Block 2B dependencies available.

The producers retain historical runtime paths.
The repository alone is not a self-contained runtime bundle.

Use parse_GSE157240.py to reconstruct the parsed input:

python scripts/16_external_validation/parse_GSE157240.py \\
  --output runtime_test_logs/B2-C-II-R01/GSE157240_PARSED_EXPRESSION.tsv.gz

Create runtime_test_logs/B2-C-III before running the
preparation, model and integration producers.

The finalization producer requires the original local
execution and provenance records.

## Interpretation

External infection-associated expression concordance does not
establish pathogen specificity, biological IFN independence,
causal regulation or replication of IFN-adjusted contrasts.

No individual-level expression matrices or clinical metadata
are included in this code release.
