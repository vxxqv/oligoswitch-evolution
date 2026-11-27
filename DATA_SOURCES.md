# Data sources and reuse

The original analysis code uses the repository's MIT license. Reused data retain their source licenses and attribution. Source files are preserved without altering experimental values. Selected metadata paths are normalized for portability; this is recorded separately from the original checksums.

| Source | Material used | Terms and attribution |
|---|---|---|
| Abrusán and Zelezniak, 2025 | Homologous-group FASTA, published MAFFT-DASH alignments, tip states, rooted/unrooted trees, accession aliases | CC BY 4.0, as recorded in [Zenodo 17513384](https://doi.org/10.5281/zenodo.17513384). Associated study: [10.1038/s42003-025-09183-5](https://doi.org/10.1038/s42003-025-09183-5). |
| Sendker et al., 2024 | Source-data workbooks and supplementary coding-sequence table | CC BY 4.0. [Frequent transitions in self-assembly across the evolution of a central metabolic enzyme](https://doi.org/10.1038/s41467-024-54408-6). Source supplement identifiers and hashes are preserved. |
| Sendker et al., Edmond dataset | 74 exported mass-photometry CSV files, 5 published predicted structures, 2 comparator workbooks | CC0 1.0, recorded in the dataset metadata. [10.17617/3.S0HJ48](https://doi.org/10.17617/3.S0HJ48). The deposited predictions are reused models, not newly generated AlphaFold predictions. |
| wwPDB and RCSB PDB | Experimental biological-assembly mmCIF files, entry/entity/assembly metadata, source query responses | PDB archive data are CC0 1.0. API annotations from external databases retain those providers' terms. [RCSB usage and citation policies](https://www.rcsb.org/pages/policies). Each assembly has a PDB identifier, source URL, and checksum. |
| UniProt Consortium | Canonical sequences, organism and feature annotations, accession mapping | CC BY 4.0. [UniProt license](https://www.uniprot.org/help/license). UniProt attribution also applies to annotations supplied through RCSB. |
| Pfam | Domain annotations obtained through RCSB | CC0, as specified in [Pfam documentation](https://pfam-docs.readthedocs.io/en/dev/). No complete Pfam database is redistributed. |
| PROSITE | The published citrate-synthase pattern PS00480 used in the sequence analysis | [PS00480](https://prosite.expasy.org/PS00480). The full PROSITE database is not redistributed. |

`bundle_index.json` lists every bundled file with its size and SHA256. After extraction, `cohort/downloads.jsonl` records RCSB and UniProt acquisition URLs and hashes. The atlas archive's original SHA256 is `5eadd46ee188ed06c3b7fd3011efc9d5e73b0aca20e1e7e514b61d753a58530c`, and its published MD5 is `08c18182e55be4b5a5eef0021e32ce2a`. Required extracted inputs are bundled; the 356 MB original archive is not.

`solution_case/edmond/all_download_manifest.json` records the public DOI, file IDs, URLs, MD5 checksums, SHA256 checksums, and sizes of the 81 deposited source files. Source scientific identifiers remain intact. Private execution-service account, workspace, and job receipts are excluded.

The frozen MAFFT and Clustal Omega alignments are included with input/output checksums. The MAFFT service did not report its software version, so an identical regeneration from a newly installed MAFFT version is not asserted. All subsequent alignment comparisons and conservation calculations can be reproduced from the deposited alignment files.

Software citations should accompany scientific reuse: the PDB and UniProt resources; Gemmi; NumPy and SciPy; NetworkX; Biopython/Bio.PDB; Shrake and Rupley's solvent-accessibility method; Henikoff and Henikoff's sequence weighting; MAFFT; Clustal Omega; and the source studies above. The exact Python package versions used here are pinned in `requirements.txt`.
