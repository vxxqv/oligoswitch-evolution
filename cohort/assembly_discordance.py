from __future__ import annotations

from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json

from acquire import ROOT, fetch, rest, stamp, uniprot
from build_outputs import build_one, tabulate
from polymer_graphs import parse_polymer
from sample_atlas import digest


def freeze():
    path = ROOT / "assembly_discordance_freeze.json"
    if path.exists():
        return json.loads(path.read_text())
    candidates = {}
    for family in json.loads((ROOT / "screened_cohort.json").read_text()):
        for row in family["screened"]:
            if set(row.get("exclusion_reasons", [])) != {"alternate_assembly_stoichiometry"}:
                continue
            pdb = row["pdb_id"]
            if pdb not in candidates:
                candidates[pdb] = {**row, "source_mappings": []}
            candidates[pdb]["source_mappings"].append({"family_id": family["family_id"], "source_protein_id": row["source_protein_id"]})
    result = {"frozen_utc": stamp(), "protocol_sha256": hashlib.sha256((ROOT / "assembly_discordance_protocol.md").read_bytes()).hexdigest(),
              "screening_manifest_sha256": hashlib.sha256((ROOT / "screened_cohort.json").read_bytes()).hexdigest(),
              "candidates": [candidates[pdb] for pdb in sorted(candidates)]}
    path.write_text(json.dumps(result, indent=2), encoding="utf-8")
    return result


def process(candidate):
    pdb = candidate["pdb_id"]
    records, summaries = [], []
    try:
        canonical = uniprot(candidate["accessions"])
        membrane = [f for f in canonical.get("features", []) if f.get("type") in {"Transmembrane", "Intramembrane"}]
        sequence = canonical.get("sequence", {}).get("value", "")
        if membrane or not sequence:
            records.append({**candidate, "secondary_status": "excluded", "secondary_reasons": ["canonical_membrane_feature" if membrane else "missing_canonical_sequence"]})
            return records, summaries
        row = {**candidate, "canonical_accession": canonical.get("primaryAccession", ""),
               "canonical_sequence": sequence, "canonical_length": len(sequence), "canonical_sequence_sha256": digest(sequence),
               "canonical_reviewed": canonical.get("entryType", ""), "canonical_protein_existence": canonical.get("proteinExistence", ""),
               "canonical_membrane_features": membrane, "evidence_tier": "deposited_assembly_uncertainty", "status": "secondary_selected"}
        entry = rest("entry", pdb)
        for assembly_id in entry["rcsb_entry_container_identifiers"]["assembly_ids"]:
            metadata = rest("assembly", pdb, assembly_id)
            info = metadata.get("rcsb_assembly_info", {})
            n = info.get("polymer_entity_instance_count_protein", 0)
            current = {**row, "assembly_id": assembly_id, "declared_subunits": n,
                       "assembly_assignment": metadata.get("pdbx_struct_assembly", {}).get("details", ""),
                       "symmetry": ";".join(x.get("symbol", "") for x in metadata.get("rcsb_struct_symmetry", []) if x.get("kind") == "Global Symmetry"),
                       "secondary_status": "excluded", "secondary_reasons": []}
            if info.get("polymer_entity_count_protein") != 1 or info.get("polymer_entity_count") != 1:
                current["secondary_reasons"].append("polymer_composition")
            if not 1 <= n <= 24:
                current["secondary_reasons"].append("subunit_count_range")
            if not current["secondary_reasons"]:
                try:
                    coordinates = fetch(f"https://files.rcsb.org/download/{pdb}-assembly{assembly_id}.cif.gz",
                                        f"raw/assemblies/{pdb}-assembly{assembly_id}.cif.gz", 100_000_000)
                    chains, _, report = parse_polymer(coordinates)
                    current["minimum_observed_coverage"] = min(c["coverage"] for c in report["chains"])
                    current["observed_subunits"] = len(chains)
                    if len(chains) != n:
                        current["secondary_reasons"].append("coordinate_count_mismatch")
                    if current["minimum_observed_coverage"] < 0.8:
                        current["secondary_reasons"].append("incomplete_polymer")
                    if not current["secondary_reasons"]:
                        current["secondary_status"] = "included"
                        summaries.append(build_one(current))
                except Exception as error:
                    current["secondary_status"] = "unresolved"
                    current["secondary_reasons"].append("coordinate_or_processing_failure")
                    current["error"] = str(error)[:1500]
            records.append(current)
    except Exception as error:
        records.append({**candidate, "secondary_status": "unresolved", "secondary_reasons": ["canonical_or_metadata_failure"], "error": str(error)[:1500]})
    return records, summaries


def main():
    frozen = freeze()
    with ThreadPoolExecutor(max_workers=3) as executor:
        outputs = list(executor.map(process, frozen["candidates"]))
    records = [row for result, summaries in outputs for row in result]
    summaries = [row for result, summaries in outputs for row in summaries]
    tabulate(ROOT / "assembly_discordance_screen.tsv", records)
    tabulate(ROOT / "assembly_discordance_manifest.tsv", summaries)
    (ROOT / "assembly_discordance_screen.json").write_text(json.dumps(records, indent=2), encoding="utf-8")
    proteins = []
    for candidate in frozen["candidates"]:
        kept = [row for row in summaries if row["pdb_id"] == candidate["pdb_id"]]
        proteins.append({"pdb_id": candidate["pdb_id"], "family_id": candidate["family_id"], "accession": candidate["accessions"],
                         "retained_assemblies": len(kept), "retained_subunit_counts": sorted({row["subunits"] for row in kept}),
                         "retained_edge_counts_r5_k3": sorted({row["edges_r5_k3"] for row in kept}),
                         "retained_component_counts_r5_k3": sorted({row["components_r5_k3"] for row in kept}),
                         "retained_cycle_ranks_r5_k3": sorted({row["cycle_rank_r5_k3"] for row in kept})})
    tabulate(ROOT / "assembly_discordance_entry_summary.tsv", proteins)
    receipt = {"completed_utc": stamp(), "candidate_entries": len(frozen["candidates"]),
               "retained_entries": len({row["pdb_id"] for row in summaries}), "retained_assemblies": len(summaries),
               "retained_accessions": len({row["canonical_accession"] for row in summaries}),
               "retained_families": len({row["family_id"] for row in summaries}),
               "screened_records": len(records), "secondary_status_counts": dict(Counter(row["secondary_status"] for row in records)),
               "exclusion_reasons": dict(Counter(reason for row in records for reason in row["secondary_reasons"])),
               "entries_with_multiple_retained_states": sum(len(row["retained_subunit_counts"]) > 1 for row in proteins),
               "disconnected_assemblies_r5_k3": sum(row["components_r5_k3"] > 1 for row in summaries),
               "protocol_sha256": frozen["protocol_sha256"]}
    (ROOT / "assembly_discordance_receipt.json").write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    print(json.dumps(receipt), flush=True)


if __name__ == "__main__":
    main()
