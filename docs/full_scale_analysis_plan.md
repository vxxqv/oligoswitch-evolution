# Full-scale analysis plan

The benchmark release validates the core structural calculations on two historically characterized families. A claim about general evolutionary mechanisms requires the following preregistered expansion.

1. Freeze PDB, SIFTS, UniProt, Pfam, InterPro, CATH or ECOD, PISA, and EPPIC versions and record every query, response checksum, schema version, and retrieval time.
2. Require consensus biological assemblies, reject engineered constructs and ambiguous heteromers, and collapse near-duplicate structures.
3. Cluster proteins into homologous families without allowing structures from the same family to leak across evaluation folds.
4. Infer family phylogenies with model selection and branch-support filtering.
5. Fit continuous-time Markov models for oligomeric-state transitions and integrate uncertainty by stochastic character mapping.
6. Quantify direct interface rewiring, rigid-body geometric change, interface chemistry, symmetry, and non-interface structural perturbation.
7. Nominate switch residues only when phylogenetic convergence, structural coupling, and energetic plausibility agree.
8. Evaluate prediction by nested leave-one-family-out validation, permutation testing within families, calibration, and label-shuffle controls.
9. Reserve FoldX, Rosetta, AlphaFold-Multimer, and molecular dynamics for mechanistic validation of selected transitions rather than primary discovery.
10. Release exact inputs, environment locks, checksums, exclusions, null results, and figure-source tables.

## Stage gates

### Gate A: assembly evidence

Primary records must have a biological-assembly label, compatible homomeric chain composition, sufficient coordinate coverage, construct annotation, and at least Tier B confidence. Tier C records can enter sensitivity analyses but cannot create a confirmatory transition by themselves.

### Gate B: independent family definition

MMseqs2 clusters must meet identity and bidirectional coverage thresholds. Pfam and InterPro architectures must be compatible. The leakage graph is frozen before any model fitting. Every outer prediction fold contains complete connected components of this graph.

### Gate C: alignment and phylogeny

Each family must pass minimum depth, occupancy, and length coverage under untrimmed and trimmed alignments. IQ-TREE model selection, ultrafast bootstrap, and SH-aLRT outputs are retained. Weakly supported regions are collapsed or propagated through alternate tree sets.

### Gate D: transition support

Internal states remain probabilistic. Transition counts and dwell times are summarized across 1,000 to 10,000 stochastic maps per tree and across bootstrap trees. A contrast enters residue analysis only if its state change is supported across label, alignment, and topology sensitivity sets.

### Gate E: mechanistic concordance

Mapped substitutions are evaluated against direct-interface, geometry, network, conservation, coevolution, and energetic evidence. Raw components remain visible beside any composite score. Matched nontransition branches control for divergence, architecture, structure quality, and taxonomic depth.

### Gate F: prediction

Scaling, imputation, feature selection, and tuning occur only inside training families. Primary metrics are average precision and calibration, supplemented by AUROC, balanced accuracy, Brier score, and class-specific recall. Family permutation and a frozen prospective test are mandatory.

### Gate G: deep cases

Only two to four upstream-supported cases progress to reciprocal FoldX and Rosetta perturbation, ancestral and derived complex prediction, explicit-solvent replicate dynamics, and free-energy analysis. Predicted structures never replace experimental assembly labels. Ordinary trajectory histograms are not described as absolute binding free energies.

## Required sensitivity analyses

- assembly-confidence tier and exclusion of polymorphic records
- identity, coverage, and domain-partition thresholds
- untrimmed, occupancy-trimmed, and GUIDANCE2 or trimAl alignments
- IQ-TREE bootstrap topology sets and alternate root treatments
- ER, SYM, ARD, and stepwise CTMC rate families
- 4.5, 5.0, and 5.5 A interface-contact cutoffs
- residue correspondence and symmetry-partner assignments
- alternate switch-score weighting and no-composite reporting
- FoldX versus Rosetta and reciprocal mutation direction
- family-held-out fold assignment and label-permutation seeds
- molecular-dynamics replicate, block length, and collective-variable definitions

Every sensitivity result is retained, including null and discordant results.
