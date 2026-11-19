# Source verification extension

Inspect two deposited event CSVs first, then retrieve every file whose source filename is `MP_*.csv` from Edmond dataset 10.17617/3.S0HJ48. The source metadata determines inclusion, independent of measured mass distributions. Verify each download against the deposited MD5 and byte count; retain a SHA-256 receipt and original filename. Source hashes whose hexadecimal representation omits a leading zero are normalized by left-padding to 32 characters, with the original string retained.

Authenticate available event columns, calibration fields, filtering fields, and any supplied peak-fitting outputs. Compare workbook mass arrays against deposited event arrays by complete ordered equality, sorted equality and explicitly documented subsets where needed. Preserve unmatched files and ambiguous identity mappings. Repeated presentation of a trace is not an independent replicate. Negative and nonpositive calibrated estimates are retained for source/QC accounting, not interpreted as physical protein masses.

Use empirical distributions descriptively. Do not infer biological mixtures from arbitrary integer-mass windows, invent replicate counts, or replace source peak assignments with a convenience classifier. Any alternative-ancestor comparison must first authenticate construct labels and distinguish one recorded measurement from population inference. Downloading raw movies, large ancestral-state likelihood outputs and prediction structures is outside this bounded extension.

## Authorized prediction addendum

After the raw-data verification, retrieve the five deposited AlphaFold-Multimer PDB files selected by their filenames in the metadata. Record their source hashes, chain counts, sequences, per-residue stored confidence and contact-interface summaries at a 5 A heavy-atom cutoff with at least three distinct residue pairs per interchain edge. These are the source authors' published predictions, not newly executed predictions. Do not infer assembly correctness from per-residue confidence alone or download the large ancestral likelihood output.

## Source-sign interpretation

The signed contrast and mass fields distinguish binding and unbinding events. Retain both signs in provenance comparisons and report positive-only distributions separately. Negative signed masses are not automatically measurement failures. Inspect the source selection field directly, without assuming that workbook arrays have already excluded deselected events.
