# Contact filtration analysis

27 November 2026. The acquisition rules were fixed independently of new graph outcomes. This specification follows inspection of the four legacy parsing examples and the acquisition metadata, before the expanded-cohort contact summaries are analysed.

Use every strictly eligible assembly in the final acquisition manifest. Nodes are complete declared protein chains, including isolated chains. A residue pair is defined by polymer entity and sequence position; its distance is the minimum separation of accepted heavy atoms. Free amino-acid ligands are not polymer residues. For each chain pair, the kth smallest distinct residue-pair distance is its edge birth b(k), for k=3,5,10,20. Distances beyond 8 A are right censored.

Primary graph: radius 5 A and k=3. Sensitivity radii: 3.5,4,4.5,5,5.5,6,7,8 A, crossed with all four k values. Report node/edge counts, connected components, cycle rank m-n+c, degree variance, transitivity, and exact graph-isomorphism agreement with the primary graph. Do not call a graph hash a canonical identifier or infer a geometric point group from graph connectivity. Cycle rank counts independent graph cycles, not molecular cavities.

Compute the exact connectivity threshold up to the censoring radius using the maximum edge weight in a minimum spanning tree; report censoring when no spanning tree exists. Integrate component count and cycle rank across edge-birth intervals from 3.5 to 8 A. For the primary edge set, record the nearest edge-birth margin to 5 A. If every atom moves by at most delta, every residue-pair minimum and kth order statistic moves by at most 2 delta. A margin greater than 2 delta is therefore a sufficient conditional certificate that the graph is unchanged, assuming the same atom/residue identities. Missing coordinates are a separate uncertainty, not represented by this bound.

Use equal family weights for pooled summaries and preserve monomers separately. Repeat the summary after excluding canonical-versus-construct sequence mismatches. Compare both multi-state and unchanged-state families descriptively; deposited assembly counts are structural annotations, not validated evolutionary transitions. Contact stability does not authenticate a deposited biological assembly.

Source rows, all failed screens, input hashes and acquisition conditions remain available. The source-specified original structures are not an independent experimental validation set. Do not extend the cohort based on favorable graph outcomes.
