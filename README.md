# OligoSwitch Evolution

OligoSwitch Evolution is a reproducible reference implementation for auditing and analyzing evolutionary changes in homomeric protein oligomeric state. The repository separates experimentally anchored assembly evidence from structural descriptors, phylogenetic inference, and prediction so that uncertainty in one layer is not mistaken for certainty in another.

## What is included

- a versioned natural manifest containing 14 RCSB biological assemblies from five families
- deterministic biological-assembly acquisition with SHA256 checksums
- a dependency-light PDB parser for protein heavy atoms and C-alpha coordinates
- assembly QC, interface contact, chemistry, and centroid-geometry features
- homolog-aware dimer orientation comparisons using sequence alignment and Kabsch superposition
- conservative residue-mapped interface footprints, contact-pair retention, chemical-class deltas, and assembly principal coordinates
- whole-assembly interface graphs, topology and threshold sensitivity, indel blocks, and ligand proximity
- latent oligomeric-state pruning with soft tips, source-emission matrices, and source-conflict surfaces
- six consolidated multipanel hero figures backed by frozen source tables
- family-aware sequence alignment QC, state-information profiles, k-mer motif discovery, within-family permutation, and false-discovery-rate control
- continuous-time Markov chain simulation, likelihood fitting, independent matrix validation, and endpoint-conditioned stochastic character mapping
- sequence-guided rigid-body geometry, interface chemistry, residue-contact networks, and collective variables
- family-held-out regularized prediction, feature ablation, calibration, and label-permutation controls
- exact and Monte Carlo mutational paths plus replicated free-energy-surface estimation
- provenance-capturing adapters or gated rules for MMseqs2, MAFFT, Clustal Omega, PRANK, IUPred3, trimAl, MEME, IQ-TREE 2, Foldseek, DSSP, AlphaFold or ColabFold, FoldX, RosettaScripts, OpenMM, GROMACS, and R
- full-scale R specifications for stochastic character mapping, mixed-effects inference, and multinomial transition models
- a MATLAB implementation of the two-dimensional free-energy estimator
- Snakemake orchestration, unit tests, provenance records, and release validation

## Scientific scope

The release has three explicitly separated layers. `results/benchmark/` contains the detailed two-family geometry benchmark. `results/next_steps/` contains executed whole-assembly, indel, ligand-proximity, soft-tip, and prospective-infrastructure analyses for the 14-assembly natural cohort. `results/validation/` contains executed controlled simulations and numerical validations. `workflow/rules/`, `R/`, `matlab/`, and the configuration files contain the externally gated full-scale workflow. Simulation recovery is evidence that code behaves as designed, not evidence for the prevalence of a mechanism in nature.

The blueprint traceability matrix in `docs/blueprint_traceability.md` is the authoritative coverage audit. It identifies the implementation, expected output, validation gate, and execution status of every planned component.

## Quick start on Windows PowerShell

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -e .[test]
python scripts\download_assemblies.py
python scripts\run_benchmark.py
python scripts\run_empirical_hero_figures.py
python scripts\run_deep_validation.py
python scripts\run_next_steps_analysis.py
python scripts\build_consolidated_heroes.py
python -m unittest discover -s tests -v
python scripts\verify_release.py
```

With Snakemake installed, the same benchmark is run with:

```powershell
snakemake --cores 1 --configfile config\project.yaml
```

## Outputs

The benchmark writes immutable downloaded coordinates to `data/raw/`, checksum and request provenance to `data/manifests/`, and assembly features to `results/benchmark/`. Natural topology, graph-edit, indel, functional-proximity, latent-model, source-conflict, AlphaFold Database, and freeze-and-reveal outputs are stored in `results/next_steps/`. Residue-mapped empirical contrasts, positional events, sequence-identity matrices, principal coordinates, and figure provenance are stored in `results/empirical_atlas/`. Controlled validation writes complete raw and summary tables to `results/validation/`. Figure images, consolidated heroes, metadata, and source snapshots are stored in `figures/main/` and `figures/data_snapshots/`.

## Full-scale execution

Full-scale rules are intentionally opt-in because they require database snapshots, licensed programs, or substantial compute. Configure `config/full_scale.yaml`, provide the required files under `data/full_scale/`, and run the relevant Snakemake targets with the matching environment. Start by recording the external-tool preflight. Never copy simulated labels or generated feature tables into `results/full_scale/`.

The deep-case order is fixed: empirical transition support, ancestral sequence uncertainty, switch-residue prioritization, reciprocal energetic perturbation, competing stoichiometry prediction, replicate dynamics, and free-energy analysis. A case that fails an upstream gate does not progress merely to produce a figure.

## Reproducibility rules

1. Raw coordinates are never edited in place.
2. Every downloaded file has a URL, retrieval time, byte count, and SHA256 digest.
3. Every stochastic operation requires an explicit seed.
4. Family identifiers, not individual structures or residues, define validation splits.
5. Assembly labels are treated as evidence-backed observations with explicit confidence tiers.
6. Predicted complexes are secondary evidence and are never relabeled as experimental assemblies.

## Citation

Use the metadata in `CITATION.cff`. Add the Zenodo DOI after the first archived release.

## Public release

Run `publish_github_zenodo.ps1` from Windows PowerShell after installing Git and GitHub CLI. The script creates or updates the public GitHub repository, opens the Zenodo GitHub settings page, waits while the repository is enabled, and then creates the release that Zenodo archives.

## License

Code is released under the MIT License. RCSB PDB coordinate data are downloaded from the official archive and remain subject to the RCSB PDB data-use policy.
