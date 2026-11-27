# Matched interface conservation

The primary analysis yielded 59 protein contrasts across 16 coarse orthogroups. It matched 2,937 interface positions to noninterface positions in the same protein with the same amino acid and isolated-chain solvent-accessible-area bin. Median protein-level matching coverage was 81.25%.

The equal-family mean interface-minus-control entropy difference was -0.0434 bits, with a 95% family-bootstrap interval of [-0.1548, 0.0627]. Seven family contrasts were negative and nine were positive. The data do not establish a general interface-specific conservation difference after matching for amino acid and solvent exposure. This interval does not demonstrate equivalence or exclude family-specific effects.

All fixed sensitivity intervals also included zero:

| Variant | Proteins | Families | Difference, bits | 95% family-bootstrap interval |
|---|---:|---:|---:|---:|
| Primary occupancy at least 0.8 | 59 | 16 | -0.0434 | -0.1548 to 0.0627 |
| Occupancy at least 0.9 | 59 | 16 | -0.0471 | -0.1624 to 0.0642 |
| Exclude any canonical-mismatch protein | 51 | 16 | -0.0238 | -0.1359 to 0.0822 |
| Both strict restrictions | 51 | 16 | -0.0273 | -0.1421 to 0.0830 |

`protocol.md` and `analysis_freeze.json` fix the rules and source hashes before the outcome calculation. The primary denominator retains all 144 structural-cohort proteins, including 49 no-interface monomers. The published-MSA mapping is strict for 103 proteins; unavailable or ambiguous maps remain explicit. Twenty-one source alignments contain 484 sequences and 12,364 columns. Henikoff weights account for sequence redundancy; they do not remove all phylogenetic dependence.

`column_statistics.tsv.gz` and `sequence_weights.tsv` contain the weighted alignment summaries. `residue_eligibility.tsv.gz` preserves all 46,283 observed representative-chain residues and exclusion reasons. `matched_residue_contrasts.tsv.gz` records complete control pools. `protein_contrasts.tsv`, `family_contrasts.tsv`, `summary.tsv`, and `family_bootstrap_draws.tsv.gz` contain every aggregation level and all four fixed variants. Negative differences mean lower interface entropy within this comparison.

Alignment gap fractions are separate descriptive quantities. They are not reconstructed insertions or deletions. Cached UniProt active-site annotations are available for 60 proteins; 98 annotated positions are observed in the representative chains and 21 fall at the geometric interface. These are availability and overlap counts, not an enrichment result. Missing annotations are not evidence of absent active sites.

Four mathematical and matching tests passed. An independent audit recomputed Henikoff weights for all 21 alignments, checked entropy and gap fractions for 420 hash-selected columns, checked all 10,612 matched control pools across variants, verified all 576 protein-variant denominators and 64 family-variant means, and replayed all four bootstrap intervals. `validation_receipt.json` records no failures.

Reproduce from this directory:

```text
python analyze_conservation.py
python validate_conservation.py
python -m unittest discover -p "test*.py" -v
```
