# Data dictionary

## `assembly_features.csv`

- `family_id`: benchmark protein family.
- `pdb_id`, `assembly_id`: RCSB entry and biological assembly.
- `expected_state`, `expected_chain_count`: preregistered benchmark label.
- `observed_chain_count`: chains parsed from the downloaded assembly.
- `qc_pass`, `qc_reasons`: deterministic quality-control result.
- `minimum_chain_length`, `maximum_chain_length`: amino-acid residues represented by CA atoms per chain.
- `ca_completeness_proxy`: fraction of parsed residues with a CA atom.
- `strongest_interface_residue_contacts`: residue pairs within 5.0 A for the most contact-rich chain pair.
- `strongest_interface_residues`: unique residues participating in that interface.
- `radius_of_gyration`: CA-only assembly radius of gyration in Å.
- `centroid_distance_min`, `centroid_distance_mean`, `centroid_distance_max`: pairwise chain-centroid distances in Å.

## `homolog_geometry.csv`

- `reference_pdb`, `mobile_pdb`: structures compared after sequence-guided CA correspondence.
- `anchor_ca_rmsd`: CA RMSD in Å after Kabsch superposition of one subunit.
- `matched_identical_ca`: identical aligned residues used in the superposition.
- `sequence_identity_proxy`: identity across the global sequence alignment.
- `partner_vector_angle_degrees`: angle between anchor-to-partner centroid vectors after anchor superposition.
- `partner_distance_delta`: change in anchor-to-partner centroid distance in Å.

The partner-vector angle is a transparent geometric proxy. It is not numerically interchangeable with sRot or other published rigid-body metrics.

## Controlled validation tables

### `results/validation/ctmc/model_comparison.csv`

- `model`: fitted rate-template family.
- `scale`: maximum-likelihood global rate scale.
- `log_likelihood`, `aicc`, `bic`: model fit and information criteria.

### `results/validation/stochastic_maps/map_draws.csv`

- `draw`: conditional-history replicate.
- transition-count columns: realized directed changes after virtual self transitions are removed.
- dwell columns: time spent in M, D, T, and H; each row sums to branch length.

### `results/validation/motifs/family_aware_motifs.csv`

- `motif`: candidate amino-acid word.
- `family_count`: independent families contributing paired state data.
- `target_mean`, `reference_mean`, `paired_effect`: family-level occurrence summaries.
- `p_value`, `q_value`: within-family permutation P value and Benjamini-Hochberg adjusted value.

### `results/validation/prediction/family_held_out_predictions.csv`

- `family_id`: nonoverlapping outer validation unit.
- `observed`, `probability`, `fold`, `feature_set`: held-out outcome and prediction provenance.

### `results/validation/mutational_paths/all_path_scores.csv`

- `path_id`, `mutation_order`: one of all 5,040 seven-substitution orders.
- `cumulative_penalty`, `bottleneck_penalty`, `accessibility`, `rank`: prespecified trajectory summaries.

### `results/validation/free_energy/collective_variable_samples.csv`

- `system`, `replicate`, `sample`: controlled ensemble provenance.
- `distance_angstrom`, `angle_degrees`: collective-variable observations.

### `results/validation/free_energy/fes_grids.csv`

- distance and angle bin centers, counts, probability, and shifted free energy.

All validation tables are synthetic and must not be merged with empirical or full-scale biological tables.

## Frozen figure sources

Each directory under `figures/data_snapshots/` contains the exact source tables used by one main figure plus `manifest.json` with SHA256 digests. Figure metadata sidecars state the evidence layer, source directory, generation command, and interpretation boundary.

### `results/empirical_atlas/mapped_interface_contrasts.csv`

- `comparison`: reference-to-mobile PDB contrast.
- `angle_degrees`, `distance_delta_A`, `anchor_rmsd_A`: sequence-guided rigid-body descriptors.
- `interface_footprint_jaccard`: overlap of homologous anchor-chain interface positions.
- `mapped_contact_jaccard`: conservative overlap of identical-residue cross-chain contact pairs.
- `retained_interface_positions`, `lost_interface_positions`, `gained_interface_positions`: mapped positional decomposition.
- `delta_*_fraction`: mobile-minus-reference interface chemical-class fraction.
- `mechanism_interpretation`: literature-anchored descriptive label, not a learned class.

### `results/empirical_atlas/residue_position_events.csv`

- `comparison`: cross-state structure contrast.
- `category`: retained, lost, gained, or substitution.
- `reference_position_index`: zero-based index on the reference anchor-chain sequence.
- `reference_length`: denominator used for normalized positional display.

### `results/empirical_atlas/pairwise_sequence_identity.csv`

- `pdb_a`, `pdb_b`: ordered assembly pair.
- `sequence_identity_proxy`: identical global-alignment matches divided by the longer parsed chain length.

### `results/empirical_atlas/assembly_principal_coordinates.csv`

- `pc1`, `pc2`: principal coordinates from standardized assembly descriptors.
- `pc1_variance_share`, `pc2_variance_share`: descriptive variance proportions for the eight-assembly matrix.

## Next-steps natural cohort

### `results/next_steps/assembly_topology.tsv`

- `node_count`, `edge_count`, `component_count`, `cycle_rank`: whole-assembly graph size and topology.
- `degree_sequence`: descending unweighted chain-degree sequence.
- `contact_weight`: total residue-contact count across retained graph edges.
- `topology_class`, `point_group_proxy`, `symmetry_confidence`: conservative graph-derived interpretation.
- `strict_edge_count`, `strict_cycle_rank`, `strict_topology_class`, `strict_point_group_proxy`: sensitivity values at ten residue contacts per edge.
- `topology_stable_at_10_contacts`: whether primary and strict topology classes agree.

### `results/next_steps/topology_contrasts.tsv`

- `graph_edit_distance`: node-permutation-minimized normalized graph disagreement at the primary threshold.
- `strict_graph_edit_distance`: the same descriptor under the strict edge threshold.
- `mechanism`, `strict_mechanism`: topology-derived transition descriptions.
- `reference_hash`, `mobile_hash`: canonical audit digests of graph summaries.

### `results/next_steps/natural_indel_events.tsv`

- `event_type`: insertion in or deletion from the mobile sequence relative to the reference.
- `reference_position`, `mobile_position`: one-based ungapped coordinates at event onset.
- `length`: maximal contiguous gap-block length.

### `results/next_steps/interface_ligand_proximity.tsv`

- `minimum_distance_angstrom`: smallest protein-residue to retained-ligand heavy-atom distance.
- `within_8A`: ligand-neighborhood screening flag.
- `intersubunit_context`: whether the closest ligand has a different chain identifier.

### `results/next_steps/latent_validation.tsv`

- `model`: hard maximum-label or complete soft-tip likelihood.
- `fitted_scale`, `generating_scale`, `absolute_scale_error`: CTMC rate-scale recovery statistics.

### `results/next_steps/latent_paired_improvement_bootstrap.tsv`

- `mean_absolute_error_improvement`: bootstrap mean of hard minus soft absolute error across 60 paired replicates.

### `results/next_steps/evidence_stability_surface.tsv`

- `structure_reliability`, `solution_reliability`: prespecified source reliabilities.
- `posterior_M`, `posterior_D`, `posterior_T`, `posterior_H`: normalized combined evidence vector.
- `maximum_state`, `posterior_entropy_bits`: maximum-evidence state and uncertainty.
