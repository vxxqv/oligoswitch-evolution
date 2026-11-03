from __future__ import annotations

from collections import defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from acquire import stamp
from build_outputs import tabulate
from polymer_graphs import np
from sample_atlas import fasta_records

OUT = ROOT / "conservation"
AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")
VARIANTS = {"primary": (0.8, False), "occupancy_0.9": (0.9, False),
            "exclude_canonical_mismatch": (0.8, True), "strict_combined": (0.9, True)}


def read_table(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def truth(value):
    return str(value).lower() == "true"


def henikoff_statistics(records):
    lengths = {len(record["sequence"]) for record in records}
    if len(lengths) != 1 or not records:
        raise ValueError("MSA rows do not have a common nonempty length")
    matrix = np.array([list(record["sequence"].upper()) for record in records], dtype="U1")
    weights = np.zeros(len(records), dtype=float)
    valid_columns = 0
    for column in matrix.T:
        counts = {aa: int(np.sum(column == aa)) for aa in AMINO_ACIDS if np.any(column == aa)}
        if not counts:
            continue
        valid_columns += 1
        for aa, count in counts.items():
            weights[column == aa] += 1.0 / (len(counts) * count)
    if weights.sum() <= 0:
        raise ValueError("MSA contains no standard amino acids")
    weights /= weights.sum()
    columns = []
    for number, column in enumerate(matrix.T, 1):
        gaps = np.isin(column, ["-", "."])
        standard = np.isin(column, sorted(AMINO_ACIDS))
        masses = np.array([weights[column == aa].sum() for aa in sorted(AMINO_ACIDS)])
        positive = masses[masses > 0]
        probabilities = positive / positive.sum() if positive.size else positive
        entropy = float(-np.sum(probabilities * np.log2(probabilities))) if positive.size else float("nan")
        columns.append({"msa_column": number, "entropy_bits": entropy,
                        "unweighted_nongap_occupancy": float(np.mean(~gaps)),
                        "weighted_nongap_occupancy": float(weights[~gaps].sum()),
                        "weighted_gap_fraction": float(weights[gaps].sum()),
                        "weighted_ambiguous_fraction": float(weights[(~gaps) & (~standard)].sum()),
                        "standard_amino_acid_types": int(positive.size)})
    summary = {"sequences": len(records), "columns": matrix.shape[1], "informative_columns": valid_columns,
               "weight_effective_sequence_count": float(1.0 / np.sum(weights ** 2)), "weight_sum": float(weights.sum())}
    sequence_rows = [{"source_protein_id": record["source_protein_id"], "henikoff_weight": float(weight)}
                     for record, weight in zip(records, weights)]
    return columns, sequence_rows, summary


def interface_positions(row, representative_chain):
    folder = ROOT / "derived" / f"{row['pdb_id']}-assembly{row['assembly_id']}"
    edges = {(item["chain_a"], item["chain_b"]) for item in read_table(folder / "interface_births.tsv")
             if int(item["residue_pairs_le5"]) >= 3}
    positions = set()
    for pair in read_table(folder / "residue_pair_distances.tsv.gz"):
        if (pair["chain_a"], pair["chain_b"]) not in edges or float(pair["minimum_distance"]) > 5.0:
            continue
        for endpoint in ("a", "b"):
            if pair[f"chain_{endpoint}"] == representative_chain:
                positions.add(int(pair[f"seq_id_{endpoint}"]))
    return positions


def residue_records(assembly, sasa_rows, msa_summary, mapping, columns):
    pdb = assembly["pdb_id"]
    representative = sasa_rows[0]["label_chain"]
    interfaces = interface_positions(assembly, representative)
    strict = truth(msa_summary.get("strict_mapping_eligible", False))
    records = []
    for source in sasa_rows:
        label_position = int(source["label_seq_id"])
        canonical_position = int(source["canonical_position"]) if source["canonical_position"] else None
        mapped = mapping.get((pdb, canonical_position))
        reasons = []
        if not strict:
            reasons.append("strict_msa_mapping_unavailable")
        if canonical_position is None:
            reasons.append("sifts_position_unmapped")
        if not truth(source["sequence_match"]):
            reasons.append("construct_canonical_mismatch_or_unmapped")
        if mapped is None:
            reasons.append("source_msa_position_unmapped")
        elif not truth(mapped["residue_identical"]):
            reasons.append("canonical_source_msa_mismatch")
        aa = source["canonical_aa"]
        if aa not in AMINO_ACIDS:
            reasons.append("nonstandard_amino_acid")
        stats = columns.get(int(mapped["msa_column"])) if mapped else None
        if stats is None or not np.isfinite(stats["entropy_bits"]):
            reasons.append("entropy_unavailable")
        area = float(source["sasa_A2_200"])
        if not np.isfinite(area) or area < 0:
            reasons.append("sasa_unavailable")
        records.append({"pdb_id": pdb, "assembly_id": assembly["assembly_id"], "family_id": assembly["family_id"],
                        "canonical_accession": assembly["canonical_accession"], "label_chain": representative,
                        "label_seq_id": label_position, "canonical_position": canonical_position or "",
                        "amino_acid": aa, "construct_aa": source["construct_aa"],
                        "source_msa_aa": mapped["source_aa"] if mapped else "", "is_interface": label_position in interfaces,
                        "sasa_A2": area, "sasa_bin": int(np.searchsorted([5, 25, 50, 100], area, side="right")),
                        "msa_column": int(mapped["msa_column"]) if mapped else "",
                        "entropy_bits": stats["entropy_bits"] if stats else "",
                        "unweighted_nongap_occupancy": stats["unweighted_nongap_occupancy"] if stats else "",
                        "weighted_gap_fraction": stats["weighted_gap_fraction"] if stats else "",
                        "base_eligible": not reasons, "base_exclusion_reasons": reasons})
    return records, interfaces


def protein_contrast(assembly, residues, interfaces, msa_summary, variant):
    occupancy, exclude_mismatch = VARIANTS[variant]
    mismatch = int(assembly["unique_mapped_sequence_mismatches"]) > 0 or (
        msa_summary.get("identity_on_mapped_positions", "") != "" and float(msa_summary["identity_on_mapped_positions"]) < 1.0 - 1e-12)
    strict = truth(msa_summary.get("strict_mapping_eligible", False))
    eligible = [row for row in residues if row["base_eligible"] and row["unweighted_nongap_occupancy"] >= occupancy]
    if exclude_mismatch and mismatch:
        eligible = []
    controls = defaultdict(list)
    for residue in eligible:
        if not residue["is_interface"]:
            controls[(residue["amino_acid"], residue["sasa_bin"])].append(residue)
    interface = [row for row in eligible if row["is_interface"]]
    matched, unique_controls = [], set()
    for residue in interface:
        pool = controls.get((residue["amino_acid"], residue["sasa_bin"]), [])
        if not pool:
            continue
        control_h = float(np.mean([control["entropy_bits"] for control in pool]))
        control_gap = float(np.mean([control["weighted_gap_fraction"] for control in pool]))
        unique_controls.update(control["label_seq_id"] for control in pool)
        matched.append({"variant": variant, "pdb_id": assembly["pdb_id"], "family_id": assembly["family_id"],
                        "canonical_accession": assembly["canonical_accession"], "interface_label_seq_id": residue["label_seq_id"],
                        "canonical_position": residue["canonical_position"], "amino_acid": residue["amino_acid"],
                        "sasa_bin": residue["sasa_bin"], "interface_sasa_A2": residue["sasa_A2"],
                        "control_label_seq_ids": [control["label_seq_id"] for control in pool], "control_count": len(pool),
                        "interface_entropy_bits": residue["entropy_bits"], "matched_control_entropy_bits": control_h,
                        "entropy_difference_bits": residue["entropy_bits"] - control_h,
                        "interface_weighted_gap_fraction": residue["weighted_gap_fraction"],
                        "matched_control_weighted_gap_fraction": control_gap,
                        "weighted_gap_difference": residue["weighted_gap_fraction"] - control_gap})
    if not interfaces:
        status = "no_interface"
    elif not strict:
        status = "strict_msa_mapping_unavailable"
    elif exclude_mismatch and mismatch:
        status = "canonical_mismatch_protein_excluded"
    elif not matched:
        status = "no_matched_interface_positions"
    else:
        status = "included_contrast"
    average = lambda key: float(np.mean([row[key] for row in matched])) if matched else ""
    result = {"variant": variant, "pdb_id": assembly["pdb_id"], "family_id": assembly["family_id"],
              "canonical_accession": assembly["canonical_accession"], "source_protein_id": assembly["source_protein_id"],
              "subunits": int(assembly["subunits"]), "strict_msa_mapping": strict, "canonical_mismatch_protein": mismatch,
              "status": status, "observed_residues": len(residues), "observed_interface_residues": len(interfaces),
              "eligible_residues": len(eligible), "eligible_interface_residues": len(interface),
              "eligible_noninterface_residues": len(eligible) - len(interface), "matched_interface_residues": len(matched),
              "unique_control_residues": len(unique_controls),
              "matching_coverage_eligible": len(matched) / len(interface) if interface else "",
              "matching_coverage_all_interface": len(matched) / len(interfaces) if interfaces else "",
              "mean_interface_entropy_bits": average("interface_entropy_bits"),
              "mean_matched_control_entropy_bits": average("matched_control_entropy_bits"),
              "mean_entropy_difference_bits": average("entropy_difference_bits"),
              "mean_interface_weighted_gap_fraction": average("interface_weighted_gap_fraction"),
              "mean_matched_control_weighted_gap_fraction": average("matched_control_weighted_gap_fraction"),
              "mean_weighted_gap_difference": average("weighted_gap_difference")}
    return result, matched


def active_site_availability(assembly, residues, interfaces):
    canonical = json.loads((ROOT / "raw/uniprot" / f"{assembly['accessions']}.json").read_text())
    features = [feature for feature in canonical.get("features", []) if feature.get("type", "").lower() == "active site"]
    positions = set()
    for feature in features:
        location = feature.get("location", {})
        start, end = location.get("start", {}).get("value"), location.get("end", {}).get("value")
        if isinstance(start, int) and isinstance(end, int) and start <= end:
            positions.update(range(start, end + 1))
    observed = {row["canonical_position"] for row in residues if row["canonical_position"] != ""}
    interface_canonical = {row["canonical_position"] for row in residues if row["label_seq_id"] in interfaces and row["canonical_position"] != ""}
    return {"pdb_id": assembly["pdb_id"], "family_id": assembly["family_id"], "canonical_accession": assembly["canonical_accession"],
            "active_site_annotation_available": bool(features), "active_site_features": len(features),
            "active_site_positions": sorted(positions), "observed_active_site_positions": sorted(positions & observed),
            "interface_active_site_positions": sorted(positions & interface_canonical),
            "annotation_evidence": [feature.get("evidences", []) for feature in features]}


def aggregate(protein_rows):
    families, summaries, draws = [], [], []
    for variant in VARIANTS:
        all_rows = [row for row in protein_rows if row["variant"] == variant]
        grouped = defaultdict(list)
        for row in all_rows:
            if row["status"] == "included_contrast":
                grouped[row["family_id"]].append(row)
        current = []
        for group, rows in sorted(grouped.items()):
            family = {"variant": variant, "family_id": group, "proteins_with_contrast": len(rows),
                      "mean_entropy_difference_bits": float(np.mean([row["mean_entropy_difference_bits"] for row in rows])),
                      "mean_weighted_gap_difference": float(np.mean([row["mean_weighted_gap_difference"] for row in rows])),
                      "mean_matching_coverage": float(np.mean([row["matching_coverage_eligible"] for row in rows])),
                      "matched_interface_residues": sum(row["matched_interface_residues"] for row in rows)}
            current.append(family)
            families.append(family)
        values = np.array([row["mean_entropy_difference_bits"] for row in current])
        if len(values):
            rng = np.random.default_rng(20261127)
            bootstrap = np.mean(values[rng.integers(0, len(values), size=(5000, len(values)))], axis=1)
            interval = np.percentile(bootstrap, [2.5, 97.5])
            draws.extend({"variant": variant, "draw": i + 1, "equal_family_entropy_difference_bits": float(value)} for i, value in enumerate(bootstrap))
        else:
            bootstrap, interval = np.array([]), [None, None]
        included = [row for row in all_rows if row["status"] == "included_contrast"]
        summaries.append({"variant": variant, "proteins_in_denominator": len(all_rows),
                          "strict_mapped_proteins": sum(row["strict_msa_mapping"] for row in all_rows),
                          "proteins_with_contrast": len(included), "families_with_contrast": len(values),
                          "no_interface_proteins": sum(row["status"] == "no_interface" for row in all_rows),
                          "matched_interface_residues": sum(row["matched_interface_residues"] for row in included),
                          "eligible_interface_residues": sum(row["eligible_interface_residues"] for row in all_rows),
                          "median_matching_coverage": float(np.median([row["matching_coverage_eligible"] for row in included])) if included else None,
                          "equal_family_entropy_difference_bits": float(np.mean(values)) if len(values) else None,
                          "bootstrap_95ci_lower_bits": float(interval[0]) if interval[0] is not None else None,
                          "bootstrap_95ci_upper_bits": float(interval[1]) if interval[1] is not None else None,
                          "equal_family_weighted_gap_difference": float(np.mean([row["mean_weighted_gap_difference"] for row in current])) if current else None,
                          "negative_family_contrasts": sum(row["mean_entropy_difference_bits"] < 0 for row in current),
                          "positive_family_contrasts": sum(row["mean_entropy_difference_bits"] > 0 for row in current),
                          "bootstrap_draws": len(bootstrap), "seed": 20261127})
    return families, summaries, draws


def main():
    assemblies = read_table(ROOT / "assembly_manifest.tsv")
    msa_summary = {row["pdb_id"]: row for row in read_table(ROOT / "published_msa_mapping_summary.tsv")}
    mapping = {(row["pdb_id"], int(row["canonical_position"])): row for row in read_table(ROOT / "published_msa_mapping.tsv.gz")}
    sasa = defaultdict(list)
    for row in read_table(ROOT / "sasa/isolated_chain_residue_sasa.tsv.gz"):
        sasa[row["pdb_id"]].append(row)
    msa_paths = {row["family_id"]: ROOT / row["msa_path"].replace('\\', '/') for row in msa_summary.values() if truth(row.get("strict_mapping_eligible", False))}
    inputs = [ROOT / "assembly_manifest.tsv", ROOT / "published_msa_mapping_summary.tsv", ROOT / "published_msa_mapping.tsv.gz",
              ROOT / "sasa/isolated_chain_residue_sasa.tsv.gz", *msa_paths.values()]
    frozen = {"utc": stamp(), "protocol_sha256": hashlib.sha256((OUT / "protocol.md").read_bytes()).hexdigest(),
              "variants": VARIANTS, "bootstrap_seed": 20261127, "bootstrap_draws": 5000,
              "input_sha256": {str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest() for path in inputs}}
    freeze = OUT / "analysis_freeze.json"
    if freeze.exists():
        previous = json.loads(freeze.read_text())
        if {key.replace(chr(92), "/"): value for key, value in previous["input_sha256"].items()} != {key.replace(chr(92), "/"): value for key, value in frozen["input_sha256"].items()} or previous["protocol_sha256"] != frozen["protocol_sha256"]:
            raise ValueError("Conservation protocol or input changed after freeze")
    else:
        freeze.write_text(json.dumps(frozen, indent=2), encoding="utf-8")
    statistics, alignment_rows, column_rows, weight_rows = {}, [], [], []
    for group, path in sorted(msa_paths.items()):
        columns, weights, summary = henikoff_statistics(fasta_records(path))
        statistics[group] = {row["msa_column"]: row for row in columns}
        alignment_rows.append({"family_id": group, "path": str(path.relative_to(ROOT)), **summary})
        column_rows.extend({"family_id": group, **row} for row in columns)
        weight_rows.extend({"family_id": group, **row} for row in weights)
    residue_rows, protein_rows, match_rows, active_rows = [], [], [], []
    for assembly in assemblies:
        pdb, group = assembly["pdb_id"], assembly["family_id"]
        summary = msa_summary[pdb]
        residues, interfaces = residue_records(assembly, sasa[pdb], summary, mapping, statistics.get(group, {}))
        residue_rows.extend(residues)
        active_rows.append(active_site_availability(assembly, residues, interfaces))
        for variant in VARIANTS:
            protein, matched = protein_contrast(assembly, residues, interfaces, summary, variant)
            protein_rows.append(protein)
            match_rows.extend(matched)
    families, summaries, draws = aggregate(protein_rows)
    for filename, rows in [("alignment_summary.tsv", alignment_rows), ("column_statistics.tsv.gz", column_rows),
                           ("sequence_weights.tsv", weight_rows), ("residue_eligibility.tsv.gz", residue_rows),
                           ("matched_residue_contrasts.tsv.gz", match_rows), ("protein_contrasts.tsv", protein_rows),
                           ("family_contrasts.tsv", families), ("summary.tsv", summaries),
                           ("family_bootstrap_draws.tsv.gz", draws), ("active_site_availability.tsv", active_rows)]:
        tabulate(OUT / filename, rows)
    (OUT / "summary.json").write_text(json.dumps(summaries, indent=2), encoding="utf-8")
    receipt = {"completed_utc": stamp(), "proteins": len(assemblies), "alignments": len(alignment_rows),
               "alignment_sequences": len(weight_rows), "alignment_columns": len(column_rows),
               "observed_residues": len(residue_rows), "active_site_annotated_proteins": sum(row["active_site_annotation_available"] for row in active_rows),
               "active_site_positions_observed": sum(len(row["observed_active_site_positions"]) for row in active_rows),
               "active_site_positions_at_interface": sum(len(row["interface_active_site_positions"]) for row in active_rows),
               "freeze_sha256": hashlib.sha256(freeze.read_bytes()).hexdigest(), "summaries": summaries}
    (OUT / "receipt.json").write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    print(json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
