from collections import Counter, defaultdict
import hashlib
import json
import math
from statistics import fmean

from analyze_conservation import AMINO_ACIDS, OUT, ROOT, VARIANTS, np, read_table, stamp, truth


def main():
    failures = []
    residues = read_table(OUT / "residue_eligibility.tsv.gz")
    matches = read_table(OUT / "matched_residue_contrasts.tsv.gz")
    proteins = read_table(OUT / "protein_contrasts.tsv")
    families = read_table(OUT / "family_contrasts.tsv")
    summary = read_table(OUT / "summary.tsv")
    weights = {(row["family_id"], row["source_protein_id"]): float(row["henikoff_weight"]) for row in read_table(OUT / "sequence_weights.tsv")}
    columns = {(row["family_id"], int(row["msa_column"])): row for row in read_table(OUT / "column_statistics.tsv.gz")}
    checked_columns = 0
    for alignment in read_table(OUT / "alignment_summary.tsv"):
        group = alignment["family_id"]
        sequences, name = {}, None
        for line in (ROOT / alignment["path"].replace(chr(92), "/")).read_text().splitlines():
            if line.startswith(">"):
                name = line[1:].split()[0]
                sequences[name] = ""
            elif name is not None:
                sequences[name] += line.strip().upper()
        totals = {name: 0.0 for name in sequences}
        length = len(next(iter(sequences.values())))
        for position in range(length):
            counts = Counter(sequence[position] for sequence in sequences.values() if sequence[position] in AMINO_ACIDS)
            if counts:
                for name, sequence in sequences.items():
                    aa = sequence[position]
                    if aa in counts:
                        totals[name] += 1 / (len(counts) * counts[aa])
        denominator = sum(totals.values())
        independent_weights = {name: total / denominator for name, total in totals.items()}
        if any(abs(independent_weights[name] - weights[(group, name)]) > 1e-12 for name in sequences):
            failures.append({"family": group, "check": "independent_henikoff_weights"})
        selected = sorted(range(length), key=lambda position: hashlib.sha256(f"{group}|{position}".encode()).hexdigest())[:20]
        for position in selected:
            observed = columns[(group, position + 1)]
            mass = defaultdict(float)
            gap_weight, nongap = 0.0, 0
            for name, sequence in sequences.items():
                aa = sequence[position]
                if aa in "-.":
                    gap_weight += independent_weights[name]
                else:
                    nongap += 1
                    if aa in AMINO_ACIDS:
                        mass[aa] += independent_weights[name]
            total = sum(mass.values())
            entropy = -sum((value / total) * math.log2(value / total) for value in mass.values()) if total else math.nan
            stored = float(observed["entropy_bits"])
            if (math.isfinite(entropy) != math.isfinite(stored)) or (math.isfinite(entropy) and abs(entropy - stored) > 1e-12):
                failures.append({"family": group, "column": position + 1, "check": "independent_entropy"})
            if abs(gap_weight - float(observed["weighted_gap_fraction"])) > 1e-12 or abs(nongap / len(sequences) - float(observed["unweighted_nongap_occupancy"])) > 1e-12:
                failures.append({"family": group, "column": position + 1, "check": "independent_gap_occupancy"})
            checked_columns += 1
    by_protein, index = defaultdict(list), {}
    for residue in residues:
        pdb = residue["pdb_id"]
        by_protein[pdb].append(residue)
        index[(pdb, int(residue["label_seq_id"]))] = residue
    matched_by_protein = defaultdict(list)
    for matched in matches:
        variant, pdb = matched["variant"], matched["pdb_id"]
        interface = index[(pdb, int(matched["interface_label_seq_id"]))]
        control_ids = json.loads(matched["control_label_seq_ids"])
        occupancy = VARIANTS[variant][0]
        expected = [row for row in by_protein[pdb] if truth(row["base_eligible"]) and not truth(row["is_interface"])
                    and float(row["unweighted_nongap_occupancy"]) >= occupancy
                    and row["amino_acid"] == interface["amino_acid"] and row["sasa_bin"] == interface["sasa_bin"]]
        if set(control_ids) != {int(row["label_seq_id"]) for row in expected} or not truth(interface["is_interface"]):
            failures.append({"pdb": pdb, "variant": variant, "check": "same_protein_complete_control_pool"})
        expected_h = fmean(float(row["entropy_bits"]) for row in expected)
        expected_difference = float(interface["entropy_bits"]) - expected_h
        if abs(expected_difference - float(matched["entropy_difference_bits"])) > 1e-12:
            failures.append({"pdb": pdb, "variant": variant, "check": "matched_entropy_contrast"})
        matched_by_protein[(variant, pdb)].append(expected_difference)
    protein_by_family = defaultdict(list)
    for protein in proteins:
        key = protein["variant"], protein["pdb_id"]
        values = matched_by_protein[key]
        if len(values) != int(protein["matched_interface_residues"]):
            failures.append({"pdb": key[1], "variant": key[0], "check": "matched_denominator"})
        if values:
            contrast = fmean(values)
            if abs(contrast - float(protein["mean_entropy_difference_bits"])) > 1e-12:
                failures.append({"pdb": key[1], "variant": key[0], "check": "protein_contrast"})
            protein_by_family[(key[0], protein["family_id"])].append(contrast)
    family_by_variant = defaultdict(list)
    for family in families:
        expected = fmean(protein_by_family[(family["variant"], family["family_id"])])
        if abs(expected - float(family["mean_entropy_difference_bits"])) > 1e-12:
            failures.append({"family": family["family_id"], "variant": family["variant"], "check": "equal_protein_family_mean"})
        family_by_variant[family["variant"]].append((family["family_id"], expected))
    for row in summary:
        values = np.array([value for _, value in sorted(family_by_variant[row["variant"]])])
        rng = np.random.default_rng(20261127)
        samples = np.mean(values[rng.integers(0, len(values), size=(5000, len(values)))], axis=1)
        lower, upper = np.percentile(samples, [2.5, 97.5])
        if abs(fmean(values) - float(row["equal_family_entropy_difference_bits"])) > 1e-12:
            failures.append({"variant": row["variant"], "check": "equal_family_mean"})
        if abs(lower - float(row["bootstrap_95ci_lower_bits"])) > 1e-12 or abs(upper - float(row["bootstrap_95ci_upper_bits"])) > 1e-12:
            failures.append({"variant": row["variant"], "check": "bootstrap_replay"})
    receipt = {"completed_utc": stamp(), "independently_recomputed_weight_families": len(read_table(OUT / "alignment_summary.tsv")),
               "independent_entropy_and_gap_columns": checked_columns, "matched_control_pools_checked": len(matches),
               "protein_variant_denominators_checked": len(proteins), "family_variant_means_checked": len(families),
               "bootstrap_variants_replayed": len(summary), "failures": failures, "passed": not failures}
    (OUT / "validation_receipt.json").write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    print(json.dumps(receipt), flush=True)
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
