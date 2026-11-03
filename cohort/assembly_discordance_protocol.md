# Secondary deposited-assembly uncertainty stratum

Freeze this branch before acquiring its additional coordinates. It is separate from the primary cohort and does not change primary inclusion or the original 45-family screening bound.

Candidate denominator: every unique PDB entry in the completed primary screening ledger whose only metadata exclusion was `alternate_assembly_stoichiometry`. Deduplicate repeated source-protein occurrences by PDB identifier, retaining every source-family mapping. Do not select according to direction, size of disagreement, or contact topology. For each candidate, authenticate the unique mapped canonical UniProt record and apply the same soluble-protein criterion. Preserve retrieval failures and newly identified exclusions.

Download every deposited biological assembly of each surviving entry with one protein entity and 1 to 24 protein-chain instances. Require at least 80% observed polymer coverage in each chain and agreement between the coordinate and metadata chain counts. Assemblies beyond the chain limit, incomplete assemblies, and other composition failures remain in the manifest. Do not replace an invalid assembly with an asymmetric unit or infer missing coordinates.

Apply the same polymer-only heavy-atom parser and exact interchain residue-pair distance extraction through 8 Å. Store all alternate assembly identifiers, symmetry, author and software provenance, and available depositor experimental-support text. Report ranges of deposited subunit count and geometric graph features within each PDB entry. Alternative assemblies of one entry are competing assignments rather than independent observations.

The estimand is sensitivity to deposited assembly selection within the screened candidates. It is not the prevalence of assembly errors across the PDB and does not resolve which assignment is correct in solution. Distinct PDB entries of the same canonical protein remain dependent, and duplicated database assignments are not independent evidence. This branch is descriptive unless an independent solution assay authenticates the particular protein and condition.
