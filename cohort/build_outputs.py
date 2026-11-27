from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path

from acquire import ROOT, stamp
from polymer_graphs import compute, gemmi, parse_polymer, write_table


def serial(value):
    return json.dumps(value, sort_keys=True) if isinstance(value, (dict, list)) else value


def tabulate(path, rows):
    columns = sorted({key for row in rows for key in row})
    write_table(path, [{key: serial(row.get(key, "")) for key in columns} for row in rows], columns)


def fasta(path, records):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        for name, sequence in records:
            handle.write(f">{name}\n")
            handle.write("\n".join(sequence[i:i + 80] for i in range(0, len(sequence), 80)) + "\n")


def selection_flow(settings, results, selected, suffix):
    queries = {}
    for request_path in (ROOT / "raw/search").glob("*.request.json"):
        request = json.loads(request_path.read_text())
        query = request["query"]
        if query.get("type") != "group":
            continue
        aliases = tuple(query["nodes"][0]["parameters"]["value"])
        response_path = request_path.with_name(request_path.name.replace(".request.json", ".json"))
        hits = json.loads(response_path.read_text()).get("result_set", []) if response_path.exists() else None
        queries[aliases] = (request_path.stem.removesuffix(".request"), hits)
    screened = {result["family_id"]: result for result in results}
    chosen = {(row["family_id"], row["source_protein_id"], row["pdb_id"]) for row in selected}
    source_rows, entry_rows = [], []
    for family_rank, family in enumerate(settings["families"], 1):
        group = family["family_id"]
        family_rows = screened.get(group, {}).get("screened", [])
        for protein_rank, protein in enumerate(family["proteins"], 1):
            name = protein["source_protein_id"]
            metadata = [row for row in family_rows if row["source_protein_id"] == name]
            request_id, hits = queries.get(tuple(protein["accession_aliases"]), ("", None))
            status = "not_screened_family_outside_bound" if family_rank > settings["max_screened_families"] else "not_screened_family_quota_or_protein_bound"
            if metadata:
                status = "screened"
            included = any(key[0] == group and key[1] == name for key in chosen)
            source_rows.append({"family_id": group, "source_protein_id": name, "family_rank": family_rank,
                                "protein_rank": protein_rank, "selection_hash": protein["selection_hash"],
                                "source_accession_aliases": protein["accession_aliases"], "screening_status": status,
                                "search_request_sha256": request_id if metadata else "",
                                "search_hits": len(hits) if hits is not None and metadata else "",
                                "metadata_decisions": len(metadata), "included": included})
            if not metadata or hits is None:
                continue
            for hit_rank, hit in enumerate(hits, 1):
                pdb, entity = hit["identifier"].split("_")
                decisions = [row for row in metadata if row.get("pdb_id") == pdb]
                state = decisions[-1]["status"] if decisions else "not_evaluated_after_quota_or_entry_bound"
                entry_rows.append({"family_id": group, "source_protein_id": name, "pdb_id": pdb,
                                   "entity_id": entity, "quality_search_rank": hit_rank,
                                   "search_request_sha256": request_id, "status": state,
                                   "included": (group, name, pdb) in chosen,
                                   "exclusion_reasons": decisions[-1].get("exclusion_reasons", []) if decisions else []})
    tabulate(ROOT / f"source_selection_flow{suffix}.tsv", source_rows)
    tabulate(ROOT / f"entry_selection_flow{suffix}.tsv", entry_rows)


def feature_tables(selected, suffix):
    features, domains, seen = [], [], set()
    for row in selected:
        accession = row["accessions"]
        if accession not in seen:
            record = json.loads((ROOT / "raw/uniprot" / f"{accession}.json").read_text())
            for number, feature in enumerate(record.get("features", []), 1):
                location = feature.get("location", {})
                features.append({"accession": row["canonical_accession"], "family_id": row["family_id"],
                                 "feature_number": number, "type": feature.get("type", ""),
                                 "description": feature.get("description", ""), "start": location.get("start", {}),
                                 "end": location.get("end", {}), "evidences": feature.get("evidences", [])})
            seen.add(accession)
        entity = json.loads((ROOT / f"raw/metadata/core_polymer_entity_{row['pdb_id']}_{row['entity_id']}.json").read_text())
        for feature in entity.get("rcsb_polymer_entity_feature", []):
            if feature.get("type") == "Pfam":
                domains.append({"family_id": row["family_id"], "accession": row["canonical_accession"],
                                "pdb_id": row["pdb_id"], "entity_id": row["entity_id"],
                                "pfam_id": feature.get("feature_id", ""), "name": feature.get("name", ""),
                                "feature_positions": feature.get("feature_positions", []),
                                "provenance_source": feature.get("provenance_source", ""),
                                "assignment_version": feature.get("assignment_version", "")})
    tabulate(ROOT / f"uniprot_features{suffix}.tsv", features)
    tabulate(ROOT / f"pfam_domains{suffix}.tsv", domains)


def build_one(row):
    pdb, assembly = row["pdb_id"], row["assembly_id"]
    label = f"{pdb}-assembly{assembly}"
    coordinate = ROOT / "raw/assemblies" / f"{label}.cif.gz"
    output = ROOT / "derived" / label
    summary_file = output / "summary.json"
    if summary_file.exists():
        report = json.loads(summary_file.read_text(encoding="utf-8"))
        if report["input_sha256"] != hashlib.sha256(coordinate.read_bytes()).hexdigest():
            raise ValueError(f"Coordinate changed for {label}")
        if report.get("parser_schema_version") != 2:
            report = compute(coordinate, output)
    else:
        report = compute(coordinate, output)
    entity = json.loads((ROOT / f"raw/metadata/core_polymer_entity_{pdb}_{row['entity_id']}.json").read_text())
    assembly_json = json.loads((ROOT / f"raw/metadata/core_assembly_{pdb}_{assembly}.json").read_text())
    mapping, ambiguous = {}, set()
    for alignment in entity.get("rcsb_polymer_entity_align", []):
        if alignment.get("reference_database_name") != "UniProt" or alignment.get("reference_database_accession") != row["accessions"]:
            continue
        for region in alignment.get("aligned_regions", []):
            for offset in range(region["length"]):
                entity_position = region["entity_beg_seq_id"] + offset
                reference_position = region["ref_beg_seq_id"] + offset
                if entity_position in mapping and mapping[entity_position] != reference_position:
                    ambiguous.add(entity_position)
                mapping[entity_position] = reference_position
    for position in ambiguous:
        del mapping[position]
    chains, residues, _ = parse_polymer(coordinate)
    canonical, construct = row["canonical_sequence"], row["sequence"]
    positions = []
    for residue in residues:
        position = residue["seq_id"]
        reference = mapping.get(position)
        canonical_aa = canonical[reference - 1] if reference is not None and 0 < reference <= len(canonical) else ""
        construct_aa = construct[position - 1] if 0 < position <= len(construct) else ""
        positions.append({**residue, "uniprot_accession": row["canonical_accession"],
                          "uniprot_position": reference or "", "canonical_aa": canonical_aa,
                          "construct_aa": construct_aa, "mapping_source": "SIFTS" if reference else "unmapped",
                          "sequence_match": canonical_aa == construct_aa if canonical_aa else ""})
    tabulate(output / "residue_sequence_mapping.tsv", positions)
    block = gemmi.cif.read(str(coordinate)).sole_block()
    annotations = {category: block.get_mmcif_category(category) for category in
                   ("_entity.", "_entity_src_gen.", "_entity_src_nat.", "_pdbx_entity_src_syn.", "_pdbx_struct_assembly.")}
    (output / "construct_annotations.json").write_text(json.dumps(annotations, indent=2), encoding="utf-8")
    assignment = assembly_json.get("pdbx_struct_assembly", {})
    source_path = ROOT / "atlas_source/code/aln" / row["family_id"] / f"{row['family_id']}.QS"
    source_states = dict(line.split()[:2] for line in source_path.read_text().splitlines() if line.strip())
    source_state = source_states.get(row["source_protein_id"], "")
    result = {**{k: v for k, v in row.items() if k not in {"sequence", "canonical_sequence"}},
              "source_atlas_state": source_state,
              "source_atlas_state_matches_current_assignment": source_state == f"chains:{row['declared_subunits']}" if source_state else "",
              "assembly_method_details": assignment.get("method_details", ""),
              "assembly_author_evidence": assembly_json.get("pdbx_struct_assembly_auth_evidence", []),
              "coordinate_sha256": report["input_sha256"],
              "coordinate_url": f"https://files.rcsb.org/download/{label}.cif.gz",
              "coordinate_model": report["coordinate_model"],
              "construct_length": len(construct), "nonpolymer_residue_counts": report["nonpolymer_residue_counts"],
              "minimum_observed_coverage": min(c["coverage"] for c in report["chains"]),
              "mapping_ambiguous_positions": len(ambiguous),
              "mapped_residue_fraction": sum(bool(p["uniprot_position"]) for p in positions) / len(positions),
              "mapped_sequence_mismatches": sum(p["sequence_match"] is False for p in positions),
              "unique_mapped_sequence_mismatches": len({(p["entity_id"], p["seq_id"]) for p in positions if p["sequence_match"] is False}),
              "construct_mismatch_positions": sorted({p["seq_id"] for p in positions if p["sequence_match"] is False}),
              **{key: report[key] for key in ("subunits", "edges_r5_k3", "components_r5_k3", "cycle_rank_r5_k3", "density_r5_k3", "residue_contacts_r5")}}
    (output / "assembly_metadata.json").write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps({"pdb": pdb, "n": report["subunits"], "edges": report["edges_r5_k3"],
                      "contacts": report["residue_contacts_r5"]}), flush=True)
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--partial", action="store_true")
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    settings = json.loads((ROOT / "candidate_freeze.json").read_text())
    if args.partial:
        results = []
        for family in settings["families"]:
            path = ROOT / "screened_v2" / f"{family['family_id']}.json"
            if path.exists():
                results.append(json.loads(path.read_text()))
        eligible = [family for family in results if len(family["selected"]) >= 3][:settings["family_target"]]
        selected = [row for family in eligible for row in family["selected"]]
    else:
        selected = json.loads((ROOT / "selected_cohort.json").read_text())
        results = json.loads((ROOT / "screened_cohort.json").read_text())
    with ThreadPoolExecutor(max_workers=args.workers) as executor:
        summaries = list(executor.map(build_one, selected))
    suffix = "_partial" if args.partial else ""
    tabulate(ROOT / f"assembly_manifest{suffix}.tsv", summaries)
    chosen = {(row["family_id"], row["source_protein_id"], row["pdb_id"]) for row in selected}
    all_screened = []
    families = []
    for result in results:
        group = result["family_id"]
        for row in result["screened"]:
            row = {**row, "family_id": group}
            row["included_in_final_cohort"] = (group, row["source_protein_id"], row.get("pdb_id")) in chosen
            all_screened.append(row)
        kept = [row for row in selected if row["family_id"] == group]
        states = Counter(row["declared_subunits"] for row in kept)
        families.append({"family_id": group, "superfamily_id": result["superfamily_id"],
                         "screened_entries": len(result["screened"]), "eligible_proteins": len(result["selected"]),
                         "retained_proteins": len(kept), "distinct_states": len(states), "state_counts": dict(states),
                         "example_description": kept[0]["description"] if kept else "",
                         "pfam_architecture": kept[0]["domain_architecture"] if kept else "",
                         "source_species_count": len({row["source_taxa"] for row in kept})})
        if kept:
            fasta(ROOT / "sequences/canonical" / f"{group}.fasta", [(r["canonical_accession"], r["canonical_sequence"]) for r in kept])
            fasta(ROOT / "sequences/construct" / f"{group}.fasta", [(r["pdb_id"] + "_" + r["entity_id"], r["sequence"]) for r in kept])
    tabulate(ROOT / f"screening_manifest{suffix}.tsv", all_screened)
    tabulate(ROOT / f"family_manifest{suffix}.tsv", families)
    selection_flow(settings, results, selected, suffix)
    feature_tables(selected, suffix)
    reasons = Counter(reason for row in all_screened for reason in row.get("exclusion_reasons", []))
    receipt = {"completed_utc": stamp(), "partial": args.partial,
               "selected_assemblies": len(selected), "selected_families": len({r["family_id"] for r in selected}),
               "selected_accessions": len({r["canonical_accession"] for r in selected}),
               "selected_canonical_sequence_hashes": len({r["canonical_sequence_sha256"] for r in selected}),
               "screened_families": len(results), "screened_entry_decisions": len(all_screened),
               "screened_proteins": len({(r["family_id"], r["source_protein_id"]) for r in all_screened}),
               "exclusion_reason_counts": dict(reasons),
               "family_state_count_distribution": dict(Counter(r["distinct_states"] for r in families if r["retained_proteins"])),
               "subunit_count_distribution": dict(Counter(r["subunits"] for r in summaries)),
               "disconnected_at_r5_k3": sum(r["components_r5_k3"] > 1 for r in summaries),
               "total_contact_pairs_r5": sum(r["residue_contacts_r5"] for r in summaries),
               "minimum_observed_coverage": min(r["minimum_observed_coverage"] for r in summaries),
               "protocol_sha256": hashlib.sha256((ROOT / "protocol.md").read_bytes()).hexdigest(),
               "candidate_freeze_sha256": hashlib.sha256((ROOT / "candidate_freeze.json").read_bytes()).hexdigest()}
    (ROOT / f"cohort_receipt{suffix}.json").write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    print(json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
