# Bounded interface-conservation analysis

This exploratory extension is fixed after the structural cohort and solvent-accessible areas are available, but before computing conservation contrasts. It is not a preregistered confirmatory analysis. No favorable result is required, and the denominator will not be expanded according to outcomes.

## Inputs and estimand

Use all 144 primary assemblies and identify the 103 proteins passing the existing strict canonical-to-published-MSA mapping rule. Preserve all unavailable and ambiguous mappings as explicit exclusions. Use the lexicographically first representative chain already analyzed for isolated-chain solvent-accessible area. The target is a family-balanced difference in sequence entropy between interface residues and amino-acid/exposure-matched noninterface residues within the same protein. This is an association, not an evolutionary rate or causal effect.

For each published MAFFT-DASH alignment, calculate Henikoff position-based sequence weights over informative columns containing standard amino acids. Each nongap standard amino acid contributes the reciprocal of the product of the number of distinct standard amino acids in that column and its amino-acid count. Sum contributions per sequence and normalize weights to sum to one. Gaps and ambiguous amino-acid symbols contribute no sequence-weight credit. Compute weighted Shannon entropy in bits after renormalizing standard-amino-acid weights within each column. Report weighted gap fraction and ambiguous-residue fraction separately. Unweighted nongap occupancy counts any symbol other than '-' or '.' as nongap.

Primary residue eligibility requires at least 0.8 unweighted nongap occupancy, finite entropy, a SIFTS canonical mapping, an unambiguous global mapping to the source MSA, and exact amino-acid agreement between the observed construct, canonical record, and source MSA row. Thus mismatch positions are not pooled with a different amino acid. Protein-level mismatch flags remain for sensitivity analyses.

## Interface and matched controls

A representative-chain residue is an interface residue if it participates in a polymer-only residue pair at most 5 Å apart in a chain-pair edge supported by at least three distinct residue pairs at that threshold. This reuses the frozen primary geometric graph definition.

For every eligible interface position, use all eligible noninterface positions in the same protein with the same amino acid and the same isolated-chain ASA bin: [0,5), [5,25), [25,50), [50,100), or [100,infinity) Å². An interface position without an available matched control is retained as unmatched and excluded from the protein contrast. No replacement from another protein or wider exposure bin is allowed. Reuse of controls across interface positions is allowed and does not create independent observations.

For protein p, average H(interface position) minus the mean H of its matched control pool over all matched interface positions. Report total observed interface residues, eligible interface residues, matched interface residues, unique control residues, matching coverage relative to eligible interface residues, and coverage relative to all observed interface residues. No arbitrary minimum number of matched residues is imposed. Proteins with no matched interface positions have an undefined contrast; monomers remain explicit no-interface controls.

Average available protein contrasts equally within each coarse orthogroup, then average coarse-orthogroup contrasts equally. Use 5,000 resamples of families with replacement, seed 20261127, and report the percentile 95% bootstrap interval. Residues, chains, and related proteins are not treated as independent replicates. No residue-level p-values are calculated.

## Fixed sensitivities and descriptive annotations

Repeat the analysis with occupancy at least 0.9; with every protein having any construct-to-canonical or source-MSA-to-canonical mismatch excluded; and with both restrictions together. These variants are reported together regardless of direction or interval. The primary exact-residue rule remains in every variant.

Weighted gap fractions are reported separately as descriptive alignment gap burden, including the matched interface-minus-control difference. They are not reconstructed insertions, deletions, or ancestral transitions. Summarize cached UniProt active-site annotations and their availability without further database searches or new functional claims.

Freeze this protocol's hash, input hashes, exact bin edges, weighting definition, and random seed before computing outcomes. Preserve per-column statistics, sequence weights, residue eligibility, matched-control denominators, protein contrasts, family contrasts, bootstrap draws, and exclusions. Null, weak, inconsistent, or low-coverage results remain reportable outcomes.
