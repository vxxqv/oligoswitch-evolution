from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from acquire import stamp
from build_outputs import tabulate
from polymer_graphs import np, parse_polymer
from Bio.PDB import Atom, Chain, Model, Residue, Structure
from Bio.PDB.SASA import ATOMIC_RADII, ShrakeRupley

OUT = ROOT / "sasa"


def read_table(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def make_chain(atoms):
    structure = Structure.Structure("isolated")
    model = Model.Model(0)
    chain = Chain.Chain("A")
    structure.add(model)
    model.add(chain)
    residues = {}
    for serial, record in enumerate(atoms, 1):
        position = record["seq_id"]
        if position not in residues:
            residue = Residue.Residue((" ", position, " "), record["residue"], " ")
            chain.add(residue)
            residues[position] = residue
        atom = Atom.Atom(record["atom"], np.array(record["xyz"], dtype=np.float64), 0.0,
                         record["occupancy"], " ", record["atom"].rjust(4), serial,
                         element=record["element"].upper())
        residues[position].add(atom)
    return chain, residues


def surface(atoms, points):
    chain, residues = make_chain(atoms)
    ShrakeRupley(probe_radius=1.4, n_points=points).compute(chain, level="R")
    return {position: float(residue.sasa) for position, residue in residues.items()}


def compute_one(payload):
    row, sensitivity = payload
    pdb, assembly = row["pdb_id"], row["assembly_id"]
    key = f"{pdb}-assembly{assembly}"
    target = OUT / "per_assembly" / f"{key}.json"
    coordinate = ROOT / "raw/assemblies" / f"{key}.cif.gz"
    coordinate_hash = hashlib.sha256(coordinate.read_bytes()).hexdigest()
    if target.exists():
        previous = json.loads(target.read_text())
        if previous["summary"]["coordinate_sha256"] == coordinate_hash and previous["summary"]["sensitivity_computed"] == sensitivity:
            return previous
    started = time.perf_counter()
    chains, _, report = parse_polymer(coordinate)
    chain_label = sorted(chains)[0]
    atoms = chains[chain_label]
    unusual = sorted({atom["element"].upper() for atom in atoms if atom["element"].upper() not in ATOMIC_RADII})
    if unusual:
        raise ValueError(f"Unsupported atomic radii for {key}: {unusual}")
    sasa200 = surface(atoms, 200)
    sasa960 = surface(atoms, 960) if sensitivity else {}
    mapping = {int(record["seq_id"]): record for record in read_table(ROOT / "derived" / key / "residue_sequence_mapping.tsv")
               if record["label_chain"] == chain_label}
    output = []
    for position in sorted(sasa200):
        mapped = mapping[position]
        output.append({"pdb_id": pdb, "assembly_id": assembly, "family_id": row["family_id"],
                       "canonical_accession": row["canonical_accession"], "source_protein_id": row["source_protein_id"],
                       "label_chain": chain_label, "auth_chain": mapped["auth_chain"], "label_seq_id": position,
                       "auth_seq_id": mapped["auth_seq_id"], "auth_ins_code": mapped.get("auth_ins_code", ""),
                       "residue": mapped["residue"], "canonical_position": mapped["uniprot_position"],
                       "canonical_aa": mapped["canonical_aa"], "construct_aa": mapped["construct_aa"],
                       "sequence_match": mapped["sequence_match"], "mapping_source": mapped["mapping_source"],
                       "sasa_A2_200": sasa200[position], "sasa_A2_960": sasa960.get(position, ""),
                       "sasa_difference_200_minus_960": sasa200[position] - sasa960[position] if sensitivity else ""})
    delta = np.array([sasa200[p] - sasa960[p] for p in sorted(sasa200)]) if sensitivity else np.array([])
    total200 = sum(sasa200.values())
    total960 = sum(sasa960.values()) if sensitivity else None
    summary = {"pdb_id": pdb, "assembly_id": assembly, "family_id": row["family_id"],
               "canonical_accession": row["canonical_accession"], "label_chain": chain_label,
               "residue_count": len(sasa200), "heavy_atom_count": len(atoms), "sensitivity_computed": sensitivity,
               "total_sasa_A2_200": total200, "total_sasa_A2_960": total960,
               "total_relative_difference": (total200 - total960) / total960 if sensitivity else None,
               "residue_RMSE_A2": float(np.sqrt(np.mean(delta ** 2))) if sensitivity else None,
               "residue_mean_absolute_difference_A2": float(np.mean(np.abs(delta))) if sensitivity else None,
               "residue_max_absolute_difference_A2": float(np.max(np.abs(delta))) if sensitivity else None,
               "coordinate_sha256": coordinate_hash, "coordinate_model": report["coordinate_model"],
               "mapped_residues": sum(bool(record["canonical_position"]) for record in output),
               "sequence_mismatch_residues": sum(record["sequence_match"] == "False" for record in output),
               "runtime_seconds": time.perf_counter() - started}
    result = {"summary": summary, "residues": output}
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps({"pdb": pdb, "chain": chain_label, "residues": len(output), "sensitivity": sensitivity,
                      "seconds": summary["runtime_seconds"]}), flush=True)
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--pilot", type=int, default=0)
    args = parser.parse_args()
    manifest = read_table(ROOT / "assembly_manifest.tsv")
    ranked = sorted(manifest, key=lambda row: hashlib.sha256(f"{row['pdb_id']}-assembly{row['assembly_id']}".encode()).hexdigest())
    selected = {f"{row['pdb_id']}-assembly{row['assembly_id']}" for row in ranked[:10]}
    protocol = {"frozen_utc": stamp(), "probe_radius_A": 1.4, "primary_points": 200, "sensitivity_points": 960,
                "chain_selection": "lexicographically first label_asym_id after polymer-only atom selection",
                "sensitivity_selection": "first ten SHA256(PDB-assemblyID) ranked assemblies",
                "sensitivity_assemblies": sorted(selected), "context": "isolated chain; no ligands, waters, or other chains",
                "atomic_radii_A": dict(ATOMIC_RADII),
                "assembly_manifest_sha256": hashlib.sha256((ROOT / "assembly_manifest.tsv").read_bytes()).hexdigest()}
    freeze = OUT / "protocol.json"
    if freeze.exists():
        prior = json.loads(freeze.read_text())
        if prior["assembly_manifest_sha256"] != protocol["assembly_manifest_sha256"]:
            raise ValueError("Primary manifest changed after SASA freeze")
    else:
        freeze.write_text(json.dumps(protocol, indent=2), encoding="utf-8")
    rows = ranked[:args.pilot] if args.pilot else manifest
    payload = [(row, f"{row['pdb_id']}-assembly{row['assembly_id']}" in selected) for row in rows]
    with ProcessPoolExecutor(max_workers=args.workers) as executor:
        results = list(executor.map(compute_one, payload))
    suffix = "_pilot" if args.pilot else ""
    residues = [row for result in results for row in result["residues"]]
    summaries = [result["summary"] for result in results]
    tabulate(OUT / f"isolated_chain_residue_sasa{suffix}.tsv.gz", residues)
    tabulate(OUT / f"isolated_chain_sasa_summary{suffix}.tsv", summaries)
    delta = np.array([row["sasa_difference_200_minus_960"] for row in residues if row["sasa_A2_960"] != ""])
    receipt = {"completed_utc": stamp(), "pilot": bool(args.pilot), "assemblies": len(results),
               "residues": len(residues), "sensitivity_assemblies": sum(row["sensitivity_computed"] for row in summaries),
               "sensitivity_residues": len(delta), "pooled_residue_RMSE_A2": float(np.sqrt(np.mean(delta ** 2))),
               "pooled_residue_mean_absolute_difference_A2": float(np.mean(np.abs(delta))),
               "maximum_absolute_total_relative_difference": max(abs(row["total_relative_difference"]) for row in summaries if row["sensitivity_computed"]),
               "nonnegative_and_finite": all(np.isfinite(row["sasa_A2_200"]) and row["sasa_A2_200"] >= 0 for row in residues),
               "protocol_sha256": hashlib.sha256(freeze.read_bytes()).hexdigest()}
    (OUT / f"sasa_receipt{suffix}.json").write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    print(json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
