from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

from acquire import ROOT, stamp
from polymer_graphs import np, parse_polymer


def table(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def brute_force_pair(left, right):
    minima = {}
    right_xyz = np.array([atom["xyz"] for atom in right])
    for atom in left:
        distances = np.sqrt(np.sum((right_xyz - atom["xyz"]) ** 2, axis=1))
        for index in np.flatnonzero(distances <= 8.0):
            key = atom["seq_id"], right[index]["seq_id"]
            minima[key] = min(minima.get(key, float("inf")), float(distances[index]))
    return minima


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--partial", action="store_true")
    parser.add_argument("--stratum", choices=["primary", "alternate"], default="primary")
    args = parser.parse_args()
    suffix = "_alternate" if args.stratum == "alternate" else ("_partial" if args.partial else "")
    manifest = table(ROOT / ("assembly_discordance_manifest.tsv" if args.stratum == "alternate" else f"assembly_manifest{suffix}.tsv"))
    failures, checked_pairs, checks = [], [], 0
    label_of = lambda row: f"{row['pdb_id']}-assembly{row['assembly_id']}"
    brute_candidates = sorted(manifest, key=lambda row: hashlib.sha256(label_of(row).encode()).hexdigest())
    brute_ids = set([label_of(row) for row in brute_candidates if 1 < int(row["subunits"]) <= 4][:6])
    seen = set()
    for row in manifest:
        pdb, assembly = row["pdb_id"], row["assembly_id"]
        label = f"{pdb}-assembly{assembly}"
        folder = ROOT / "derived" / label
        coordinate = ROOT / "raw/assemblies" / f"{label}.cif.gz"
        report = json.loads((folder / "summary.json").read_text())
        births = table(folder / "interface_births.tsv")
        pairs = table(folder / "residue_pair_distances.tsv.gz")
        maps = table(folder / "residue_sequence_mapping.tsv")
        pair_dict = {(p["chain_a"], p["chain_b"], int(p["seq_id_a"]), int(p["seq_id_b"])): float(p["minimum_distance"]) for p in pairs}
        local = []
        if report["input_sha256"] != hashlib.sha256(coordinate.read_bytes()).hexdigest():
            local.append("coordinate_hash")
        if len(pair_dict) != len(pairs):
            local.append("duplicate_residue_pair")
        if any(not 0 <= d <= 8 for d in pair_dict.values()):
            local.append("distance_range")
        expected_pairs = int(row["subunits"]) * (int(row["subunits"]) - 1) // 2
        if len(births) != expected_pairs:
            local.append("chain_pair_denominator")
        if len(maps) != sum(chain["observed_residues"] for chain in report["chains"]):
            local.append("residue_mapping_denominator")
        if any(chain["coverage"] < 0.8 for chain in report["chains"]):
            local.append("coverage_rule")
        if row["canonical_accession"] in seen and args.stratum == "primary":
            local.append("cross_family_accession_duplicate")
        seen.add(row["canonical_accession"])
        for birth in births:
            ds = sorted(d for (a, b, i, j), d in pair_dict.items() if (a, b) == (birth["chain_a"], birth["chain_b"]))
            if len(ds) != int(birth["residue_pairs_le8"]) or sum(d <= 5 for d in ds) != int(birth["residue_pairs_le5"]):
                local.append("contact_pair_accounting")
            for k in (3, 5, 10, 20):
                expected = ds[k - 1] if len(ds) >= k else None
                stored = float(birth[f"birth_k{k}"]) if birth[f"birth_k{k}"] else None
                if stored != expected:
                    local.append("order_statistic_birth")
        if label in brute_ids:
            chains, _, _ = parse_polymer(coordinate)
            labels = sorted(chains)
            left, right = labels[:2]
            expected = brute_force_pair(chains[left], chains[right])
            stored = {(i, j): d for (a, b, i, j), d in pair_dict.items() if (a, b) == (left, right)}
            if expected.keys() != stored.keys() or any(abs(expected[key] - stored[key]) > 1e-10 for key in expected):
                local.append("independent_dense_distance_check")
            checked_pairs.append({"pdb": pdb, "assembly_id": assembly, "chain_a": left, "chain_b": right, "contact_pairs": len(expected)})
        failures.extend({"pdb": pdb, "check": failure} for failure in sorted(set(local)))
        checks += 1
    result = {"utc": stamp(), "partial": args.partial, "stratum": args.stratum, "assemblies_checked": checks,
              "independent_dense_distance_checks": checked_pairs, "failures": failures, "passed": not failures}
    (ROOT / f"validation_receipt{suffix}.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps(result), flush=True)
    if failures:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
