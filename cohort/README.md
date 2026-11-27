# Structural assembly benchmark

This module samples experimental biological assemblies from a published homologous-protein atlas and measures polymer-only interface graphs. It does not infer evolutionary direction or solution oligomerization from deposited chain counts.

`protocol_at_candidate_freeze.md` and `candidate_freeze.json` preserve the initial selection rules and hash-ranked candidates. `protocol.md` records implementation clarifications. The sampling frame is the CC BY 4.0 archive of Abrusán, *Supplementary data and code to Structural variability of multifunctional proteins indicates frequent stochastic evolution of protein oligomers*, Zenodo, [10.5281/zenodo.17513384](https://doi.org/10.5281/zenodo.17513384), associated with [10.1038/s42003-025-09183-5](https://doi.org/10.1038/s42003-025-09183-5). Its ascertainment is inherited; this is a family-balanced benchmark, not a prevalence survey of the PDB.

## Reproduction

Extract the release bundles from the repository root and install `../requirements.txt`. Run these analysis commands from this directory:

```text
python sample_atlas.py --workers 3
python build_outputs.py --workers 3
python validate_outputs.py
python map_published_alignments.py
python assembly_discordance.py
python sasa/isolated_chain_sasa.py --workers 4
python conservation/analyze_conservation.py
python conservation/validate_conservation.py
python -m unittest discover -p "test*.py" -v
python -m unittest discover -s sasa -p "test*.py" -v
```

The required snapshots and accession mapping are bundled. Rebuilding that mapping from the original archive additionally requires Perl with its standard Storable and JSON::PP modules: run `python acquire.py atlas`, `python acquire.py extract`, then `perl read_storable.pl atlas_source/code/str/acc_ID.str accession_to_source_id.json`.

Existing raw snapshots and selection records are reused. Run in a fresh directory to resample current database content, because live records can change. The two optional adapter environment variables in `acquire.py` route requests through an installed database client; ordinary HTTPS requests provide the portable default. Retrieval failures stay unresolved and are retried without replacing earlier failure records.

## Data products

- `assembly_manifest.tsv`: primary inclusion, provenance, completeness, domain architecture, assignment evidence, canonical-sequence concordance, and graph measurements.
- `screening_manifest.tsv`: every evaluated entry decision, including exclusions and unresolved retrievals.
- `source_selection_flow.tsv`: the complete frozen source-protein denominator, including unscreened candidates.
- `entry_selection_flow.tsv`: every hit in each evaluated quality-filtered search, distinguishing evaluated entries from hits outside the stated screening bounds.
- `family_manifest.tsv`: retained family sizes, state diversity, and species counts.
- `sequences/canonical/` and `sequences/construct/`: separate family FASTA files for current UniProt proteins and crystallographic constructs.
- `uniprot_features.tsv` and `pfam_domains.tsv`: attributed source annotations, including their evidence fields.
- `derived/<PDB>-assembly1/`: chain and residue tables, SIFTS position mapping, exact residue-pair minimum heavy-atom distances through 8 Å, and chain-pair edge-birth radii for 3, 5, 10, and 20 residue contacts.
- `downloads.jsonl`: source URLs, retrieval times, sizes, and SHA256 hashes. The published archive additionally passes its supplied MD5 checksum.
- `validation_receipt.json`: dataset accounting, coordinate integrity, and an independent dense-distance check on six hash-selected assemblies.
- `published_msa_mapping.tsv.gz`: canonical positions mapped to published MAFFT-DASH columns; ambiguous, absent, or low-identity mappings are flagged.
- `assembly_discordance_manifest.tsv`: a separate, frozen secondary stratum containing all bounded alternative assemblies of otherwise eligible discordant entries.
- `sasa/isolated_chain_residue_sasa.tsv.gz`: isolated-chain solvent-accessible areas with canonical residue mapping, 200 sphere points, a 1.4 Å probe, and a 960-point sensitivity for ten hash-selected representative chains.
- `conservation/`: Henikoff-weighted column statistics, amino-acid/exposure-matched interface comparisons, family-level bootstrap intervals, and all fixed sensitivity results.

The public release contains final outputs and complete screening records. A failed lookup is not evidence that a protein lacks an annotation.

## Interpretation

Assembly 1 must pass explicit composition, resolution, coverage, mutation-annotation, accession, domain, and membrane filters. All alternate assembly metadata are retained; alternate stoichiometry excludes an entry from the primary cohort. Canonical sequence mismatches can still occur when deposited mutation annotations are zero and are reported explicitly. Recombinant expression is recorded as a construct attribute, not automatically classified as an engineered mutation.

Contacts require a polypeptide entity and a real polymer sequence position, excluding free amino-acid ligands. The analysis uses the first coordinate model, positive-occupancy heavy atoms, and one deterministic alternate conformation per residue. A graph edge requires at least three distinct residue pairs within 5 Å in the primary definition. Threshold changes describe geometric robustness rather than binding energies. Family-level resampling is required for comparisons involving related proteins.

PDB author evidence, software assignment, and independently reviewed solution evidence remain separate. This cohort is labeled `structural_benchmark_only`; a deposited biological assembly is not automatically a verified solution-state measurement. The retained canonical domain and mutation fields support stricter sensitivity analyses without changing the frozen family selection.
