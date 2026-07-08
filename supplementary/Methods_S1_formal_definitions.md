# Supplementary Methods S1: Formal Definitions and Invariants

## Evidence layers

Empirical records are functions of deposited biological-assembly coordinates and immutable manifests. Controlled records are generated from fixed random seeds. Planned records contain schemas and commands but cannot contain result values until their execution gates pass. Every table and figure declares one of these evidence layers.

## Homologous coordinate mapping

For reference sequence A and mobile sequence B, a deterministic Needleman-Wunsch alignment is computed with match, mismatch, and gap scores 2, -1, and -2. The primary coordinate correspondence retains only identical aligned residues with observed C-alpha atoms. This rule is conservative under substitution and prevents residue-number coincidence from being treated as homology.

Given matched coordinate matrices X and Y, the Kabsch rotation is obtained from the singular-value decomposition of the centered cross-covariance matrix. A determinant correction prevents reflection. The rigid transform minimizes the sum of squared distances between matched anchor coordinates.

## Partner-vector rotation

After anchor superposition, u and v are the vectors from anchor-chain C-alpha centroid to partner-chain C-alpha centroid in the reference and mobile assemblies. The reported angle is

theta = arccos[clip((u dot v) / (norm(u) norm(v)), -1, 1)].

For a higher-order mobile assembly, every ordered partner assignment is evaluated and the smallest angle is retained. The selected assignment and all candidate transforms must remain auditable. This metric is a partner-vector rotation proxy and is not sRot.

## Interface and contact definitions

Two residues form a contact when any nonhydrogen protein-atom pair is within 5.0 Angstrom. An interface footprint is the set of residues participating in at least one cross-chain contact. The strongest interface is the chain pair with the greatest number of unique contacting residue pairs.

For mapped anchor-chain footprints I_R and I_M,

J_interface = size(intersection(I_R, I_M)) / size(union(I_R, I_M)).

Cross-chain contact-pair overlap is computed after independent mapping of both chains. Because the primary map includes only identical residues, mapped-contact overlap is a conservative lower bound when interface substitutions occur.

## Chemical-class fractions

Hydrophobic residues are A, V, I, L, M, F, W, and P. Charged residues are D, E, K, R, and H. Polar residues are S, T, N, Q, Y, and C. Aromatic residues are F, W, Y, and H. Categories overlap by design where the chemistry warrants it. Each contrast reports mobile-minus-reference change in the fraction of unique interface residues assigned to each class. These fractions do not estimate buried surface area or binding energy.

## Assembly feature projection

The descriptive assembly matrix contains strongest-interface residue contacts, strongest-interface residue count, radius of gyration, and minimum, mean, and maximum interchain centroid distance. Columns are centered and scaled to unit population standard deviation. Singular-value decomposition yields principal coordinates. With eight observations, coordinates are descriptive and cannot support cluster-significance claims.

## Continuous-time Markov chain

For states M, D, T, and H, every off-diagonal element q_ij is nonnegative and q_ii equals the negative sum of the other elements in row i. The transition matrix over branch length t is P(t) = exp(tQ). Required numerical invariants are zero row sums in Q, unit row sums and nonnegative entries in P(t), and stationary residual pi Q equal to zero. An independent Wolfram calculation verified the archived four-state reference matrix to numerical precision.

## Stochastic mapping

Uniformization uses omega at least the largest exit rate and R = I + Q/omega. Endpoint-conditioned path weights combine the Poisson probability of n virtual events with the corresponding element of R raised to n. Accepted histories must preserve endpoints, have nonnegative dwell times, and sum exactly to the branch duration within numerical tolerance.

## Family-level inference

The family or leakage-connected superfamily is the inferential and validation unit. Scaling, imputation, feature selection, and tuning occur inside training families only. Motif-label permutations are performed within family. Confidence intervals resample families, not residues or PDB entries.

## Free-energy surfaces

For sampled collective variable z, F(z) = -k_B T ln[P(z) + epsilon] + C, where epsilon is recorded and C shifts the minimum to zero. Replicates are summarized separately before aggregation. The resulting surface is conditional on the sampled variables and is not an absolute binding free energy.
