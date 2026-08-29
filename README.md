# OligoSwitch Evolution

Structural bioinformatics framework for studying evolutionary changes in homomeric protein oligomeric state.

## Repository contents

- 14 RCSB biological assemblies from five protein families
- assembly, interface, geometry, topology, indel, motif, and ligand-proximity analyses
- uncertainty-aware phylogenetic models and stochastic character mapping
- family-held-out prediction, mutational-path analysis, and free-energy simulations
- six consolidated multipanel figures with frozen source data
- Python, R, MATLAB, and Snakemake implementations
- checksums, provenance records, environment files, and unit tests

## Study scope

`results/benchmark/` contains the two-family structural benchmark. `results/next_steps/` contains analyses of the 14-assembly natural cohort. `results/validation/` contains controlled simulations and numerical validation. Simulated recovery tests validate the implementation and remain separate from natural biological evidence.

## Quick start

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

Run the Snakemake workflow with:

```powershell
snakemake --cores 1 --configfile config\project.yaml
```

## Structure

| Path | Contents |
|---|---|
| `data/` | Manifests and immutable coordinate snapshots |
| `src/oligoswitch/` | Core analysis library |
| `scripts/` | Analysis entry points |
| `results/` | Derived outputs and provenance |
| `figures/` | Figures and frozen source tables |
| `workflow/`, `R/`, `matlab/` | Extended workflows |
| `tests/` | Unit tests |

## Reproducibility

- Raw coordinates are not edited in place.
- Downloads include URLs, timestamps, byte counts, and SHA256 digests.
- Stochastic analyses use explicit seeds.
- Predictive evaluation is split by protein family.
- Experimental, predicted, and simulated evidence remain separate.

## Citation

Use `CITATION.cff`. Add the Zenodo DOI after the archived release is available.

## License

Code is available under the MIT License. RCSB PDB coordinate files remain subject to the RCSB PDB data-use policy.
