from __future__ import annotations

import argparse
import hashlib
import json

from acquire import ROOT, stamp
from build_outputs import tabulate
from sample_atlas import fasta_records
from Bio.Align import PairwiseAligner, substitution_matrices


def map_sequence(canonical, aligned):
    source_positions = [(column, aa) for column, aa in enumerate(aligned, 1) if aa not in "-."]
    source = "".join(aa for _, aa in source_positions)
    if canonical == source:
        blocks = [((0, len(canonical)), (0, len(source)))]
        nonunique, score, normalized = False, None, False
    else:
        aligner = PairwiseAligner(mode="global", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                                 open_gap_score=-10.0, extend_gap_score=-0.5)
        alphabet = set(aligner.substitution_matrix.alphabet)
        left = "".join(aa if aa in alphabet else "X" for aa in canonical)
        right = "".join(aa if aa in alphabet else "X" for aa in source)
        normalized = left != canonical or right != source
        alignments = aligner.align(left, right)
        first = alignments[0]
        try:
            alignments[1]
            nonunique = True
        except IndexError:
            nonunique = False
        blocks = list(zip(first.aligned[0], first.aligned[1]))
        score = float(first.score)
    mapped = []
    for (a0, a1), (b0, b1) in blocks:
        if a1 - a0 != b1 - b0:
            raise ValueError("Non-diagonal aligned block")
        for offset in range(a1 - a0):
            cpos, spos = int(a0 + offset + 1), int(b0 + offset + 1)
            column, source_aa = source_positions[spos - 1]
            mapped.append({"canonical_position": cpos, "source_ungapped_position": spos,
                           "msa_column": column, "canonical_aa": canonical[cpos - 1], "source_aa": source_aa,
                           "residue_identical": canonical[cpos - 1] == source_aa})
    identity = sum(row["residue_identical"] for row in mapped) / len(mapped) if mapped else 0.0
    return mapped, {"canonical_length": len(canonical), "source_length": len(source), "msa_columns": len(aligned),
                    "mapped_positions": len(mapped), "canonical_coverage": len(mapped) / len(canonical),
                    "identity_on_mapped_positions": identity, "multiple_optimal_alignments": nonunique,
                    "scoring_normalized_unknown_residues": normalized, "alignment_score": score,
                    "strict_mapping_eligible": not nonunique and identity >= 0.9 and len(mapped) / len(canonical) >= 0.8}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--partial", action="store_true")
    args = parser.parse_args()
    if args.partial:
        settings = json.loads((ROOT / "candidate_freeze.json").read_text())
        selected = []
        for family in settings["families"]:
            path = ROOT / "screened_v2" / f"{family['family_id']}.json"
            if path.exists():
                record = json.loads(path.read_text())
                if len(record["selected"]) >= 3:
                    selected.extend(record["selected"])
    else:
        selected = json.loads((ROOT / "selected_cohort.json").read_text())
    suffix = "_partial" if args.partial else ""
    cache, summaries, positions = {}, [], []
    for row in selected:
        group = row["family_id"]
        if group not in cache:
            path = ROOT / "atlas_source/code/aln_nLB3" / group / "mafft-dash.aln"
            if not path.exists():
                cache[group] = (None, {})
            else:
                cache[group] = (path, {r["source_protein_id"]: r["sequence"] for r in fasta_records(path)})
        path, records = cache[group]
        prefix = {"family_id": group, "pdb_id": row["pdb_id"], "canonical_accession": row["canonical_accession"],
                  "source_protein_id": row["source_protein_id"]}
        aligned = records.get(row["source_protein_id"])
        if aligned is None:
            summaries.append({**prefix, "status": "published_alignment_or_tip_absent"})
            continue
        mapped, report = map_sequence(row["canonical_sequence"], aligned)
        for position in mapped:
            positions.append({**prefix, **position, "strict_mapping_eligible": report["strict_mapping_eligible"]})
        summaries.append({**prefix, **report, "status": "mapped", "msa_path": str(path.relative_to(ROOT)),
                          "msa_sha256": hashlib.sha256(path.read_bytes()).hexdigest()})
    tabulate(ROOT / f"published_msa_mapping{suffix}.tsv.gz", positions)
    tabulate(ROOT / f"published_msa_mapping_summary{suffix}.tsv", summaries)
    receipt = {"utc": stamp(), "partial": args.partial, "proteins": len(selected),
               "mapped_proteins": sum(row["status"] == "mapped" for row in summaries),
               "strict_mapping_eligible": sum(row.get("strict_mapping_eligible", False) for row in summaries),
               "multiple_optimal_alignments": sum(row.get("multiple_optimal_alignments", False) for row in summaries),
               "mapping_rows": len(positions), "alignment_method": "exact match or global BLOSUM62; gap open -10, extension -0.5",
               "strict_rule": "unique optimum, at least 90% mapped identity and at least 80% canonical coverage"}
    (ROOT / f"published_msa_mapping_receipt{suffix}.json").write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    print(json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
