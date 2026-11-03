from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "dependencies"))
import gemmi
import networkx as nx
import numpy as np
from scipy.spatial import cKDTree


def write_table(path, rows, columns):
    path.parent.mkdir(parents=True, exist_ok=True)
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def parse_polymer(path):
    block = gemmi.cif.read(str(path)).sole_block()
    poly = block.get_mmcif_category("_entity_poly.")
    lengths = {entity: len(seq.replace("\n", "")) for entity, kind, seq in
               zip(poly["entity_id"], poly["type"], poly["pdbx_seq_one_letter_code_can"])
               if kind in ("polypeptide(L)", "polypeptide(D)")}
    if not lengths:
        raise ValueError("No polypeptide entity")
    atoms = block.get_mmcif_category("_atom_site.")
    n = len(atoms["id"])
    models = atoms.get("pdbx_PDB_model_num", ["1"] * n)
    insertion_codes = atoms.get("pdbx_PDB_ins_code", [""] * n)
    model = min(int(m) for m in models)
    selected = defaultdict(list)
    excluded = Counter()
    nonpoly_residues = set()
    for i in range(n):
        if int(models[i]) != model:
            excluded["other_model_atoms"] += 1
            continue
        entity, seqid = atoms["label_entity_id"][i], atoms["label_seq_id"][i]
        if entity not in lengths or not seqid:
            excluded["nonpolymer_atoms"] += 1
            nonpoly_residues.add((atoms["label_asym_id"][i], atoms["auth_seq_id"][i], atoms["label_comp_id"][i]))
            continue
        if atoms["type_symbol"][i].upper() in ("H", "D"):
            excluded["hydrogen_atoms"] += 1
            continue
        occ = float(atoms["occupancy"][i])
        if occ <= 0:
            excluded["zero_occupancy_atoms"] += 1
            continue
        xyz = np.array([float(atoms[k][i]) for k in ("Cartn_x", "Cartn_y", "Cartn_z")])
        if not np.isfinite(xyz).all():
            raise ValueError("Nonfinite coordinate")
        chain, seqid = atoms["label_asym_id"][i], int(seqid)
        selected[(chain, seqid)].append({"entity_id": entity, "seq_id": seqid,
            "auth_seq_id": atoms["auth_seq_id"][i], "residue": atoms["label_comp_id"][i],
            "auth_ins_code": insertion_codes[i] or "",
            "atom": atoms["label_atom_id"][i], "alt": atoms["label_alt_id"][i] or "",
            "occupancy": occ, "xyz": xyz, "element": atoms["type_symbol"][i],
            "auth_chain": atoms["auth_asym_id"][i], "label_chain": chain})
    chains = defaultdict(list)
    residues = []
    for (chain, seqid), candidates in sorted(selected.items()):
        alternate = defaultdict(list)
        for atom in candidates:
            if atom["alt"]:
                alternate[atom["alt"]].append(atom["occupancy"])
        chosen_alt = min(alternate, key=lambda a: (-np.mean(alternate[a]), a)) if alternate else ""
        keep = {}
        for atom in candidates:
            if atom["alt"] not in ("", chosen_alt):
                excluded["alternate_atoms"] += 1
                continue
            old = keep.get(atom["atom"])
            if old is None or (atom["occupancy"], atom["alt"] == "") > (old["occupancy"], old["alt"] == ""):
                keep[atom["atom"]] = atom
        unique = list(keep.values())
        chains[chain].extend(unique)
        first = unique[0]
        residues.append({k: first[k] for k in ("label_chain", "auth_chain", "entity_id", "seq_id", "auth_seq_id", "auth_ins_code", "residue")})
    chain_rows = []
    for chain, records in sorted(chains.items()):
        entities = sorted({a["entity_id"] for a in records})
        if len(entities) != 1:
            raise ValueError("Chain maps to multiple entities")
        count = len({a["seq_id"] for a in records})
        chain_rows.append({"label_chain": chain, "auth_chain": records[0]["auth_chain"],
                           "entity_id": entities[0], "observed_residues": count,
                           "declared_residues": lengths[entities[0]],
                           "coverage": count / lengths[entities[0]], "heavy_atoms": len(records)})
    report = {"coordinate_model": model, "entity_lengths": lengths, "exclusions": dict(excluded),
              "nonpolymer_residue_counts": dict(Counter(r[2] for r in nonpoly_residues)),
              "chains": chain_rows}
    return chains, residues, report


def residue_distances(chains, radius=8.0):
    labels = sorted(chains)
    arrays = {c: np.array([a["xyz"] for a in chains[c]]) for c in labels}
    trees = {c: cKDTree(x) for c, x in arrays.items()}
    rows, births = [], []
    for ai, left in enumerate(labels):
        for right in labels[ai + 1:]:
            matrix = trees[left].sparse_distance_matrix(trees[right], radius, output_type="coo_matrix")
            minima = {}
            for a, b, d in zip(matrix.row, matrix.col, matrix.data):
                la, rb = chains[left][a], chains[right][b]
                key = la["seq_id"], rb["seq_id"]
                if key not in minima or d < minima[key][0]:
                    minima[key] = (float(d), la, rb)
            distances = sorted(v[0] for v in minima.values())
            row = {"chain_a": left, "chain_b": right, "residue_pairs_le8": len(minima),
                   "residue_pairs_le5": sum(d <= 5.0 for d in distances),
                   "minimum_distance": distances[0] if distances else ""}
            for k in (3, 5, 10, 20):
                row[f"birth_k{k}"] = distances[k - 1] if len(distances) >= k else ""
            births.append(row)
            for (a, b), (distance, aa, bb) in sorted(minima.items()):
                rows.append({"chain_a": left, "chain_b": right, "seq_id_a": a, "seq_id_b": b,
                             "entity_a": aa["entity_id"], "entity_b": bb["entity_id"],
                             "auth_seq_id_a": aa["auth_seq_id"], "auth_seq_id_b": bb["auth_seq_id"],
                             "residue_a": aa["residue"], "residue_b": bb["residue"],
                             "atom_a": aa["atom"], "atom_b": bb["atom"],
                             "minimum_distance": distance})
    return rows, births


def compute(path, output):
    output.mkdir(parents=True, exist_ok=True)
    chains, residues, report = parse_polymer(path)
    pairs, births = residue_distances(chains)
    graph = nx.Graph()
    graph.add_nodes_from(chains)
    graph.add_edges_from((r["chain_a"], r["chain_b"]) for r in births if r["residue_pairs_le5"] >= 3)
    report.update({"input_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
                   "parser_schema_version": 2,
                   "subunits": graph.number_of_nodes(), "edges_r5_k3": graph.number_of_edges(),
                   "components_r5_k3": nx.number_connected_components(graph),
                   "cycle_rank_r5_k3": graph.number_of_edges() - graph.number_of_nodes() + nx.number_connected_components(graph),
                   "density_r5_k3": nx.density(graph),
                   "residue_contacts_r5": sum(r["residue_pairs_le5"] for r in births)})
    write_table(output / "residues.tsv", residues, ["label_chain", "auth_chain", "entity_id", "seq_id", "auth_seq_id", "auth_ins_code", "residue"])
    write_table(output / "chains.tsv", report["chains"], ["label_chain", "auth_chain", "entity_id", "observed_residues", "declared_residues", "coverage", "heavy_atoms"])
    write_table(output / "residue_pair_distances.tsv.gz", pairs,
                ["chain_a", "chain_b", "seq_id_a", "seq_id_b", "entity_a", "entity_b", "auth_seq_id_a", "auth_seq_id_b", "residue_a", "residue_b", "atom_a", "atom_b", "minimum_distance"])
    write_table(output / "interface_births.tsv", births,
                ["chain_a", "chain_b", "residue_pairs_le8", "residue_pairs_le5", "minimum_distance", "birth_k3", "birth_k5", "birth_k10", "birth_k20"])
    (output / "summary.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    inputs = [args.input] if args.input else sorted((ROOT / "raw/assemblies").glob("*.cif.gz"))
    for path in inputs:
        output = args.output or ROOT / "derived" / path.name.removesuffix(".cif.gz")
        result = compute(path, output)
        print(json.dumps({"file": path.name, "subunits": result["subunits"],
                          "edges": result["edges_r5_k3"], "contacts": result["residue_contacts_r5"],
                          "minimum_coverage": min(x["coverage"] for x in result["chains"])}), flush=True)
