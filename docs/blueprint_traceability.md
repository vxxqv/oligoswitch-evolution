# Blueprint Traceability Matrix

This document maps every scientific stage in the supplied research blueprint to code, data products, tests, figures, and execution status. A status of **executed** means that the bundled benchmark or numerical validation was actually run. A status of **implemented, external run required** means that the adapter, schema, workflow rule, validation gate, and provenance contract are present, but the external program or full database snapshot was not available in the local execution environment. No prospective output is represented as an empirical result.

## Evidence and dataset construction

| Blueprint component | Implementation | Required output | Validation gate | Current status |
|---|---|---|---|---|
| Reproducibility bootstrap | `pyproject.toml`, `environment.yml`, `envs/`, CI, release auditor | environment locks, tests, run manifest | imports, versions, checksums, fixed seed | Executed |
| PDB biological-assembly acquisition | `scripts/download_assemblies.py`, `workflow/rules/acquire.smk` | immutable coordinates and download manifest | source URL, byte count, SHA256, expected assembly | Executed for 14 assemblies across five families |
| mmCIF-scale archive acquisition | full-scale configuration and acquisition adapter | `assemblies.parquet`, immutable raw mmCIF | snapshot date, API schema, checksum | Implemented, external archive run required |
| Chain-to-UniProt normalization | SIFTS/UniProt stage contract and schema | `structure_chain_map.parquet` | residue coverage, one-to-many mapping audit | Implemented, external snapshot required |
| Initial assembly QC | `oligoswitch.pdbio`, `oligoswitch.qc`, benchmark runner | chain counts, completeness, construct flags | no silent deletion; explicit reason fields | Executed for benchmark |
| Independent assembly validation | PISA/EPPIC evidence matrix contract | assembly confidence table | Tier A requires independent or repeated support | Implemented, external services required |
| Replicate collapse | nonredundant representative selection contract | one representative per protein-state observation | quality ranking and duplicate audit | Implemented in full-scale plan |
| Sequence clustering | MMseqs2 adapter and sequence workflow | cluster membership at discovery and leakage thresholds | identity and coverage gates, architecture checks | Implemented, external run required |
| Domain architecture control | Pfam/InterPro/CATH/ECOD fields in family schema | compatible family partitions | split incompatible architectures | Implemented, external annotation required |
| Transition-family identification | state-summary and contrast schema | family and transition-candidate tables | at least two supported states; independent proteins | Implemented, full-scale data required |

## Sequence, motif, and evolutionary inference

| Blueprint component | Implementation | Required output | Validation gate | Current status |
|---|---|---|---|---|
| Family-specific MSA | MAFFT adapter and `sequence.smk` | untrimmed and analysis MSAs | equal length, coverage, occupancy, sequence-depth gates | Adapter implemented |
| Alignment uncertainty | `alignment_occupancy`, `trim_alignment`; GUIDANCE2/trimAl contract | site and row confidence tables | sensitivity to trimming and uncertain columns | Numerical functions tested |
| State-information profile | `state_information_profile` | per-column Jensen-Shannon divergence | target and reference states both represented | Executed on 384 simulated proteins |
| Motif discovery | `discover_family_aware_motifs`; MEME adapter | motif occurrence and enrichment tables | family is inferential unit; within-family permutations; BH FDR | Executed on 24-family validation |
| Motif negative controls | within-family state-label permutation | empirical null distribution | observed statistic beyond null; no residue-level pseudoreplication | 3,000 permutations executed |
| Phylogenetic inference | IQ-TREE 2 adapter and `phylogenetics.smk` | model-selected tree and bootstrap set | alignment gate, support distribution, branch-length audit | Implemented, external run required |
| Ancestral oligomeric-state inference | CTMC likelihood module and R/phytools adapter | node state probabilities | do not hard-call diffuse nodes | Core mathematics executed; empirical trees required |
| CTMC model comparison | `ctmc.py`, `ctmc_inference.py` | Q matrices, log likelihood, AICc, BIC, rate ratios | row sums zero, transition rows one, competing models | 3,000-branch simulation executed |
| Independent matrix validation | Wolfram `MatrixExp` and null-space calculation archived in JSON | transition matrix and stationary distribution | row sums, stationary residual, eigenvalue check | Executed |
| Stochastic character mapping | `stochastic_mapping.py` | map draws, transition counts, dwell times | endpoint invariant, dwell-time sum, convergence | 2,500 maps executed |
| Tree uncertainty propagation | bootstrap-tree rule and aggregation contract | across-tree transition posterior | repeat over tree set, not one topology | Implemented, empirical trees required |
| Branch substitution mapping | ancestral sequence and branch schema | branch substitution table | posterior residue uncertainty retained | Implemented, empirical MSA/tree required |
| Coevolution | EVcouplings/plmDCA stage contract | coupling matrix and effective-sequence depth | minimum Meff, occupancy, phylogenetic null | Implemented, external run required |

## Structure, interface, and mechanism

| Blueprint component | Implementation | Required output | Validation gate | Current status |
|---|---|---|---|---|
| Structural correspondence | `alignment.py`, Kabsch superposition | matched coordinates and RMSD | minimum mapped positions, deterministic transform | Executed and unit-tested |
| Rigid-body geometry | `geometry.py`, partner-vector angle and distance | angle, distance, centroid descriptors | analytic rigid-transform tests | Executed on 6 cross-state comparisons |
| Symmetry and topology | `assembly_graphs.py`, `symmetry.py` | complete edge tables, graph digests, edit distances, topology calls | biological assembly, contact-threshold sensitivity | Executed for 14 assemblies and nine contrasts |
| Interface extraction | `interfaces.py` | residue contacts and interface membership | explicit heavy-atom cutoff; strongest interface audit | Executed on 14 assemblies |
| Interface chemistry | residue chemical classes | composition and residue-pair features | missing atoms and modified residues handled explicitly | Executed at benchmark contact level |
| Buried surface area and complementarity | PISA/DSSP adapter contract | BSA, ASA, packing, shape complementarity | independent assembly support and method provenance | External run required |
| Residue-contact networks | `interface_networks.py` | degree, betweenness, hub flags | graph invariants and small-graph tests | Implemented and tested |
| Transition geometry distance | standardized feature contract | distance components and composite | discovery-set scaling only; raw components retained | Implemented in methods, full-scale fit required |
| Switch-residue discovery | score schema integrating branch, structure, conservation, coupling, energy, network | component and total scores | weights frozen before held-out evaluation | Implemented, empirical branch calls required |
| Matched non-transition controls | family/block matching contract | matched control table | divergence and data-quality balance | Implemented, full-scale data required |
| FoldX perturbation | provenance-capturing external adapter | monomer and interface delta-delta-G | repaired structures, reciprocal mutations, controls | Adapter implemented, licensed tool run required |
| Rosetta perturbation | provenance-capturing external adapter | independent energy score | protocol lock and cross-definition sensitivity | Adapter implemented, external run required |

## Prediction, trajectories, and dynamics

| Blueprint component | Implementation | Required output | Validation gate | Current status |
|---|---|---|---|---|
| Mixed-effects transition model | hierarchical simulation and R model specification | coefficients, odds ratios, family variance | family/block effect; standardized predictors | Simulation layer executed |
| Multinomial transition model | external R specification | class probabilities and coefficients | collapse sparse classes; separate inference from prediction | Implemented, empirical data required |
| Family-held-out validation | `prediction.py` | out-of-family probabilities and metrics | group split before scaling; no homolog leakage | 60-family, 480-contrast validation executed |
| Feature ablation | sequence, interface, geometry, evolution, integrated sets | AUROC, average precision, balanced accuracy, calibration | same folds for all feature groups | Executed |
| Prediction negative control | label permutations | null metric distribution | empirical model above null | 100 permutations executed |
| Prospective frozen-family test | `prospective.py` | blind predictions and reveal log | labels hidden until predictions hashed | Hash protocol executed on synthetic records; new empirical families required |
| Exact mutational trajectories | `mutational_paths.py` | every order and intermediate penalty | exact enumeration when factorial is tractable | 7!, or 5,040 paths, executed |
| Monte Carlo mutational trajectories | seeded sampling and convergence table | sampled orders, path accessibility, bottleneck | convergence of target summaries | Sampling validation executed |
| AlphaFold-Multimer focused validation | external adapter contract | competing stoichiometry predictions and interface confidence | multiple seeds; no experimental relabeling | Not executed; GPU/model assets required |
| Explicit-solvent MD | GROMACS/OpenMM adapter contract | replicate trajectories and QC | matched protocol, multiple seeds, equilibration gate | Not executed; GPU-scale run required |
| Collective variables | `collective_variables.py` | distance, opening angle, contact fraction | physically interpretable definitions | Implemented and tested |
| Free-energy surfaces | `free_energy.py` | 1D/2D FES grids and replicate summaries | overlap and convergence; within-basin reporting if needed | 72,000-sample estimator validation executed |
| Absolute binding free energy | deliberately excluded unless a validated binding protocol is used | none | cannot infer from ordinary FES | Correctly not claimed |

## Figures, supplementary information, and reproducibility

| Blueprint requirement | Repository location | Status |
|---|---|---|
| Figure 1 empirical structural atlas | `figures/main/fig01_empirical_structural_atlas.png` | Generated from eight experimental assemblies |
| Figure 2 empirical mechanism atlas | `figures/main/fig02_empirical_mechanism_atlas.png` | Generated from mapped geometry, interface, chemistry, and assembly features |
| Figure 3 residue-interface rewiring | `figures/main/fig03_residue_interface_rewiring.png` | Generated from 744 mapped position events |
| Multiscale architecture | `figures/main/fig01_multiscale_workflow.png` | Generated |
| CTMC and rate-model validation | `figures/main/fig02_ctmc_validation.png` | Generated |
| Stochastic-map uncertainty | `figures/main/fig03_stochastic_mapping.png` | Generated |
| Alignment and motif validation | `figures/main/fig04_sequence_motif_validation.png` | Generated |
| Experimental structural benchmark | `figures/benchmark/benchmark_geometry.png` and contact SVG | Generated |
| Family-held-out prediction | `figures/main/fig06_prediction_validation.png` | Generated |
| Mutational-path landscape | `figures/main/fig07_mutational_paths.png` | Generated |
| Free-energy estimator validation | `figures/main/fig08_free_energy_validation.png` | Generated |
| Frozen figure-source data | `figures/data_snapshots/` | Generated with SHA256 manifests |
| Software/database provenance | manifests, runtime preflight, sidecars | Generated |
| Supplementary tables | raw and summarized CSV files under `results/` | Generated for executed layers |
| Main-figure SVG/PDF export | figure QA contract and vector benchmark SVG | Partial; PNG main figures and SVG structural contact figure present |

## Next-steps modules added

| Requirement | Implementation | Current status |
|---|---|---|
| Natural cohort expansion | `natural_structures.csv`, 14 downloaded RCSB assemblies, candidate-family manifest | Executed for five families; 30 to 60-family confirmatory target remains gated |
| Whole-assembly topology | complete chain-interface graphs, exact or approximate graph edit, threshold sensitivity | Executed |
| Indels as events | block caller, pairwise event tables, binary CTMC, alignment-sensitivity rules | Natural descriptive analysis executed; phylogenetic enrichment gated |
| Functional coupling | ligand-neighborhood mapping and consequence hierarchy | Coordinate proximity executed; curated catalytic annotation gated |
| Orthogonal solution evidence | source vectors, grouped structure evidence, independent-channel combination | Implemented; natural solution datasets not locally ingested |
| Latent oligomeric states | soft pruning, source emission likelihoods, noisy-tip simulation, reliability surface | Executed and unit-tested |
| AlphaFold | AlphaFold Database API records for Q5FAC0 and Q9KCC6 | Monomer metadata executed; multimer prediction gated |
| Prospective validation | canonical prereveal bundle hash and reveal audit | Infrastructure validation executed; true prospective test gated |
| Multipanel hero figures | `figures/main/consolidated/` | Six consolidated figures generated |

## Interpretation boundary

The empirical component now contains five families and 14 deposited biological assemblies. Complete sequence-guided geometry remains limited to the original two-family subset; the five-family cohort has whole-assembly topology, pairwise indels, and ligand proximity. The mathematical and algorithmic component is evaluated with controlled simulations whose generating mechanisms are known. The simulations establish software behavior, not prevalence in nature. Full biological prevalence, cross-family predictive performance, ancestral switch residues, natural source-emission estimates, FoldX or Rosetta perturbation, AlphaFold-Multimer support, and molecular-dynamics evidence require the external data, experimental evidence, software, and compute stages identified above.
