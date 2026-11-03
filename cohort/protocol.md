# Expanded cohort protocol

Version 1, 27 November 2026. This is an exploratory expansion protocol, written after inspection of the legacy results and before acquisition or graph analysis of the new cohort. It is not retrospective preregistration. The legacy 14 structures remain an exposed audit set.

## Question and evidence layers

How much variation in homomeric interface topology and oligomeric state survives polymer-aware parsing, assembly-source disagreement, family dependence, and controls for subunit number?

1. The structural benchmark uses deposited experimental biological assemblies. Its assignment is a database annotation, not automatically a verified solution state.
2. The empirical citrate-synthase case uses the complete soluble extant panel in Sendker et al. (2024), DOI 10.1038/s41467-024-54408-6. Published mass-photometry measurements, matching sequences, conditions, and coordinate coverage remain distinct. Ancestral and engineered proteins form separate strata.
3. The exposed legacy panel is retained for reproducibility and correction, not relabelled as independent validation.

No direction of evolution is assigned from chain count, paired endpoint ordering, or an arbitrary root of the global citrate-synthase tree. No raw edge-count difference is interpreted as an independent gain of an interface type.

## Broad candidate source and selection

First inspect the deposited candidate metadata from Abrusan and Zelezniak (2025), DOI 10.1038/s42003-025-09183-5, versioned archive DOI 10.5281/zenodo.17513384. Published conclusions are prior art, not new findings. Reuse requires authenticated candidate identifiers and an explicit provenance chain. If the archive lacks a suitable homology/mapping table, use RCSB queries for the predeclared enzyme groups below and record the amendment before graph outcomes.

Target 30 homologous families and up to 5 eligible distinct protein accessions per family, approximately 150 assemblies. This is a resource target, not an exclusion rule or guarantee. Do not loosen eligibility to reach it. A family-balanced sample is descriptive and not a random sample of all proteins.

For an eligible candidate table, define family using an authenticated homologous-family identifier and consistent ordered Pfam architecture. An EC number or shared protein name alone does not establish homology. Select family identifiers by ascending SHA256 of `oligoswitch-20261127|family_id`, then accessions within each family by ascending SHA256 of `family_id|accession`. Selection does not use graph features, source oligomeric-state differences, or desirable outcomes. Keep up to five distinct accessions. Resolve repeated structures per accession using experimental quality, then release date, then PDB identifier; preserve all excluded/repeated records. Exact sequence duplicates are flagged as dependent even across different accessions.

Implementation clarification before new-cohort metadata screening: the deposited FASTA uses UniProt entry identifiers, with a separate accession-alias map. The within-family hash therefore uses that stable source protein identifier, with every alias retained. Start from groups with at least five source proteins, admit one subgroup per coarse orthogroup, and inspect up to 45 groups in hash order to obtain 30 groups with at least three eligible proteins. Screen at most 30 source proteins per group and ten quality-ranked entries per protein. Require at least 80% canonical reference coverage as well as observed construct coverage. Establish the group's ordered current Pfam architecture from the first otherwise eligible representative, retaining later mismatches in the exclusion record. These limits are computational selection rules, not tests of biological outcomes.

The 2025 source selected representatives with large subunit counts and removed some assembly disagreements. This inherited ascertainment limits claims about prevalence. The new sample recovers current RCSB candidates for every accession alias and ranks entries by resolution and release date, not by subunit number. It does not reuse the source's largest-state representative choice.

Fallback enzyme groups, fixed before outcomes: PyrR; triosephosphate isomerase; methionine adenosyltransferase; TRAP; citrate synthase; cyclohexadienyl dehydratase; geranylgeranylglyceryl phosphate synthase; form-II Rubisco; porphobilinogen synthase; malate dehydrogenase; lactate dehydrogenase; nucleoside diphosphate kinase; adenylate kinase; chorismate mutase; phosphoglucose isomerase; phosphomannose isomerase; soluble inorganic pyrophosphatase; arginase; dihydrofolate reductase; thymidylate synthase; purine nucleoside phosphorylase; phosphoglycerate mutase; phosphoglycerate kinase; enolase; fumarase; aspartate aminotransferase; phosphoribosylanthranilate isomerase; phosphoribosyl isomerase A; shikimate dehydrogenase; glutamate dehydrogenase.

## Structural eligibility

- Experimental X-ray or cryo-EM structure, reported resolution at most 3.5 angstrom. Other methods remain outside the primary coordinate benchmark.
- Biological assembly coordinates, not asymmetric-unit coordinates. Preserve every deposited assembly alternative and its source annotation. Primary representative is assembly 1 only where no conflicting alternative is known; disagreements remain a separate stratum.
- A single protein entity after polymer classification, or multiple entities with identical authenticated sequence and accession. Between 1 and 24 protein chain instances inclusive.
- A unique UniProt mapping and consistent domain architecture. Canonical sequence and observed construct sequence remain separate.
- Exclude explicit designed proteins, artificial oligomerization fusions, antibody complexes, viral capsids, membrane proteins, and documented mutation-containing constructs from the primary natural stratum. Recombinant expression alone is not an engineered-sequence exclusion.
- Require at least 80% observed polymer residues in every retained chain. Missingness near interfaces remains a separate stricter sensitivity because global completeness alone cannot authenticate an absent interface.
- Preserve exclusion reasons, missing metadata, ligand identities, organisms, accession ambiguity, sequence duplicates, and alternate assemblies.

## Parsing and graph measurements

The atom must belong to a polypeptide entity and have a real polymer sequence index. A free amino-acid ligand is not protein even when its three-letter name is TRP, GLY, or another amino acid. Modified polymer residues remain polymer. Use the first coordinate model, heavy atoms with positive occupancy, and a deterministic highest-occupancy alternate-location rule.

Primary interface contact: at least three distinct interchain residue pairs with a heavy-atom separation at most 5 angstrom. Before pilot computation, the requested sensitivity output was expanded to retain every distinct interchain residue-pair minimum heavy-atom distance up to 8 angstrom and exact edge birth radii for minimum pair counts 3, 5, 10, and 20. This supports the full graph filtration over 3.5 to 8 angstrom. These are geometric graph definitions, not measured binding affinities.

Record subunit number, connected components, edges, density, degree distribution, cycle rank, and threshold persistence. Compare topology with controls conditioned on subunit number and, when appropriate, edge count. Retain same-state homolog comparisons. Family is the unit for broad uncertainty; chain pairs and residues are nested observations.

## Evidence grading and publication boundary

Keep separate fields for PDB author assignment, PISA/EPPIC assignment, repeated accession observations, solution evidence, conditions, and conflict. Do not create a Tier A label from duplicated database records. Literature evidence must refer to the particular protein/construct and condition. The 8QWB deposited dimer versus reported solution hexamer is a pre-existing discordance to resolve, not a measurement to average.

The pilot tests 1TIM, 4TIM, 3ZZL, and 8QWB, including the known free-TRP parsing failure. Stop after the protocol and pilot for methodological review before wholesale candidate scaling. Preserve raw files, URLs, UTC retrieval times, byte counts, SHA256 hashes, software versions, and exact commands. Do not publish from this work folder.

If fewer families or solution-supported proteins qualify, report the actual denominator and scope. A source-limited label is unknown, not a negative. Numerical reproducibility is not independent experimental validation.

## Implementation clarification before full-cohort outcomes

The first three-family acquisition pilot returned 15 eligible coordinate assemblies. Before computing their contact graphs or screening the remaining families, canonical UniProt records are now required to authenticate sequences and to exclude annotated transmembrane or intramembrane features. Canonical sequence hashes and primary accessions, rather than construct tags, define within-family duplicate proteins. Original pilot screening records remain in `screened/`; canonical-checked records are in `screened_v2/`. This operationalizes the pre-existing soluble-cohort and unique-protein rules. The original candidate freeze is preserved. Search results are frozen in the API's resolution-then-release-date order; no outcome is used to resolve equal-quality candidates.

The implemented search requires exactly one polymer entity per entry, which is stricter than allowing several sequence-identical entities. It does not independently sort tied search hits by PDB identifier. These two implementation details take precedence over the general rules above and are visible in every saved search request. Once a source protein's canonical record has an annotated membrane segment, remaining structures of that source protein need not be evaluated, because the protein-level exclusion applies to all of them. Unevaluated hits remain in the complete search denominator.
