# OligoSwitch Evolution

Structural bioinformatics framework for studying evolutionary changes in homomeric protein oligomeric state.

This release evaluates uncertainty in oligomeric-state inference, interface graphs, conservation, and mass-photometry assignments.

The release contains 144 experimental assemblies from 30 protein families, 40 alternative assemblies from 12 discordant entries, 474 published phylogenetic groups, 3,416 variable-group model fits, 854 ascertainment-conditioned fits, simulations, matched conservation analyses, and a citrate-synthase solution-data case study. Reused data and deposited prediction models are attributed in [DATA_SOURCES.md](DATA_SOURCES.md).

## Reproduce

In an activated Python 3.12 environment, install the pinned dependencies, verify the compressed inputs, and run the checks:

```text
python -m pip install -r requirements.txt
python reproduce.py verify
python reproduce.py check --workdir reproduced --deep
```

Create an environment with `python -m venv .venv` if needed. Activate it before installation and execution, or call its Python executable directly. On Windows that executable is `.venv\Scripts\python.exe`; on Linux/macOS it is `.venv/bin/python`.

The recorded environment is Python 3.12.14 with 28 pinned runtime and test packages. `software_environment.json` records their dependency relationships.

The check command creates a separate scientific working copy, verifies and extracts the bundles, runs the tests and numerical audits, refits four atlas models, and recomputes sequence and mass-photometry checks. It leaves the archived baseline results intact. Full model fitting is available through the commands below and can take substantially longer than validation.

Extract the data into the repository layout and recreate figures:

```text
python reproduce.py unpack
python reproduce.py figures
```

Existing changed files are never silently replaced during extraction. Use a fresh destination when repeating a complete check. `bundle_index.json` contains file-level checksums; bundles are below 95 MB each.

## Modules

| Directory | Analysis |
|---|---|
| `cohort/` | Frozen family selection, RCSB/UniProt acquisition, polymer-only assembly parsing, residue contacts, exact edge births, canonical mapping and complete screening records |
| `graph_analysis/` | Threshold-dependent topology, connectivity thresholds and filtration summaries |
| `math/` | Reversible-tree model, continuous-root sensitivity, full published-atlas fits and ascertainment sensitivity |
| `cohort/sasa/` | Isolated-chain solvent accessibility with a 960-point numerical sensitivity |
| `cohort/conservation/` | Henikoff-weighted entropy, matched controls and family bootstrap intervals |
| `solution_case/` | Published coding sequences, two frozen sequence alignments, PROSITE motif checks and mass-band assignment sensitivity |
| `solution_case/edmond/` | Source-event verification, selection-mask sensitivity, comparator workbooks and published-model confidence |
| `validation/root_math/` | Independent numerical checks, known-history simulations and the retained rare-jump investigation |
| `figures/` | Vector and high-resolution figures generated from the result tables |

## Analysis commands

After extraction, the scripts operate on the frozen source files without requiring service credentials:

```text
python cohort/sample_atlas.py
python cohort/build_outputs.py
python cohort/assembly_discordance.py
python cohort/map_published_alignments.py
python cohort/sasa/isolated_chain_sasa.py
python cohort/conservation/analyze_conservation.py
python graph_analysis/analyse_cohort.py
python graph_analysis/analyse_cohort.py --manifest cohort/assembly_discordance_manifest.tsv --output graph_analysis/discordance_results
python math/run_atlas.py --workers 3
python math/ascertainment_sensitivity.py
python validation/root_math/simulation_validation.py
python validation/root_math/rare_jump_investigation.py
python solution_case/source_identity.py
python solution_case/analyse_sequences.py
python solution_case/analyse_particles.py
python solution_case/edmond/verify_events.py
python solution_case/edmond/analyse_predictions.py
python solution_case/edmond/selected_events.py
```

Acquisition and full-atlas scripts reuse verified caches. To create a new analysis from current online resources, use a separate directory and retain its new retrieval manifest. Current API results can differ from the frozen release.

`retrieve_sources.py` restores missing Edmond source files only after checking their recorded sizes and SHA256 hashes. `cohort/acquire.py atlas` retrieves and checks the original published atlas archive when a full source re-extraction is needed; the archive itself is not distributed here.

## Interpretation

Protein families are the independent units for the conservation analysis. Multiple structures, alternative assemblies, chains, residues and mass-photometry particles are nested observations. Deposited assembly assignments, geometric contacts, solution measurements and prediction confidence remain distinct evidence types.

The matched conservation result and every fixed sensitivity include zero within their family-bootstrap intervals. Those results are retained alongside the other analyses. Root sensitivity, source ascertainment, assignment tolerances, alignment disagreement, and incomplete annotations are quantified rather than treated as resolved biological truth.

The repository contains scientific code and data. Manuscripts, submission documents, publishing helpers, private execution receipts and bundled Python installations are excluded.

## Citation

Patni V (2026). OligoSwitch Evolution, version 2.0.0. Zenodo. [doi:10.5281/zenodo.24606577](https://doi.org/10.5281/zenodo.24606577).

## Previous release

Patni V. OligoSwitch Evolution. Version v1.0.0. Zenodo. Published August 29, 2026. doi:10.5281/zenodo.22162148.
