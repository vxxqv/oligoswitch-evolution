from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import re

from acquire import ROOT, fetch, rest, search, stamp, uniprot
from polymer_graphs import parse_polymer


def digest(text):
    return hashlib.sha256(text.encode()).hexdigest()


def fasta_records(path):
    records = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            parts = line[1:].split()
            records.append({"source_protein_id": parts[0], "source_domains": parts[1] if len(parts) > 1 else "", "sequence": ""})
        elif records:
            records[-1]["sequence"] += line.strip()
    return records


def freeze():
    output = ROOT / "candidate_freeze.json"
    if output.exists():
        return json.loads(output.read_text(encoding="utf-8"))
    aliases = defaultdict(list)
    for accession, name in json.loads((ROOT / "accession_to_source_id.json").read_text()).items():
        aliases[name].append(accession)
    families = []
    for path in sorted((ROOT / "atlas_source/code/aln").glob("*/*.fa")):
        if path.stem != path.parent.name:
            continue
        records = fasta_records(path)
        if len(records) < 5:
            continue
        group = path.parent.name
        for record in records:
            record["accession_aliases"] = sorted(aliases.get(record["source_protein_id"], []))
            record["selection_hash"] = digest(group + "|" + record["source_protein_id"])
        records.sort(key=lambda x: x["selection_hash"])
        families.append({"family_id": group, "superfamily_id": group.split(".")[0],
                         "selection_hash": digest("oligoswitch-20261127|" + group),
                         "source_fasta_sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "proteins": records})
    families.sort(key=lambda x: x["selection_hash"])
    seen, selected = set(), []
    for family in families:
        if family["superfamily_id"] in seen:
            continue
        seen.add(family["superfamily_id"])
        selected.append(family)
    result = {"frozen_utc": stamp(), "protocol_sha256": hashlib.sha256((ROOT / "protocol.md").read_bytes()).hexdigest(),
              "candidate_families": len(families), "distinct_superfamilies": len(selected),
              "families": selected, "family_target": 30, "proteins_per_family_target": 5,
              "max_screened_families": 45, "max_proteins_per_family": 30, "max_entries_per_protein": 10}
    (ROOT / "protocol_at_candidate_freeze.md").write_bytes((ROOT / "protocol.md").read_bytes())
    output.write_text(json.dumps(result, indent=2), encoding="utf-8")
    return result


def eligible_metadata(pdb, entity_id, aliases):
    entry, entity = rest("entry", pdb), rest("polymer_entity", pdb, entity_id)
    assembly_ids = entry.get("rcsb_entry_container_identifiers", {}).get("assembly_ids", [])
    assemblies = {i: rest("assembly", pdb, i) for i in assembly_ids}
    info = entry.get("rcsb_entry_info", {})
    poly = entity.get("entity_poly", {})
    ids = entity.get("rcsb_polymer_entity_container_identifiers", {})
    assembly = assemblies.get("1", {})
    ai = assembly.get("rcsb_assembly_info", {})
    reasons = []
    methods = [x.get("method", "") for x in entry.get("exptl", [])]
    resolution = min(info.get("resolution_combined", [999]))
    accessions = ids.get("uniprot_ids", [])
    if len(accessions) != 1 or not set(accessions).intersection(aliases):
        reasons.append("uniprot_mapping")
    if not set(methods).intersection({"X-RAY DIFFRACTION", "ELECTRON MICROSCOPY"}):
        reasons.append("experimental_method")
    if resolution > 3.5:
        reasons.append("resolution")
    if poly.get("rcsb_mutation_count") != 0:
        reasons.append("mutation_or_missing_mutation_annotation")
    if info.get("polymer_entity_count") != 1 or ai.get("polymer_entity_count_protein") != 1:
        reasons.append("polymer_composition")
    n = ai.get("polymer_entity_instance_count_protein", 0)
    if not 1 <= n <= 24:
        reasons.append("subunit_count_range")
    other_counts = sorted({a.get("rcsb_assembly_info", {}).get("polymer_entity_instance_count_protein", 0) for a in assemblies.values()})
    if len(other_counts) > 1:
        reasons.append("alternate_assembly_stoichiometry")
    description = entity.get("rcsb_polymer_entity", {}).get("pdbx_description", "")
    title = entry.get("struct", {}).get("title", "")
    if re.search(r"mutant|mutation|fusion|designed|de novo|artificial|antibody|capsid|transmembrane|membrane protein|receptor|channel", title + " " + description, re.I):
        reasons.append("construct_or_membrane_title_flag")
    features = entity.get("rcsb_polymer_entity_feature", [])
    domains = sorted((min(p.get("beg_seq_id", 0) for p in f.get("feature_positions", [{"beg_seq_id": 0}])), f["feature_id"])
                     for f in features if f.get("type") == "Pfam")
    if not domains:
        reasons.append("missing_domain_mapping")
    reference = [x for x in ids.get("reference_sequence_identifiers", []) if x.get("database_name") == "UniProt"]
    canonical_coverage = min([x.get("reference_sequence_coverage", 0) for x in reference] or [0])
    if canonical_coverage < 0.8:
        reasons.append("construct_coverage")
    organisms = entity.get("rcsb_entity_source_organism", [])
    if any(x.get("ncbi_taxonomy_id") == 32630 for x in organisms):
        reasons.append("synthetic_source")
    row = {"pdb_id": pdb, "entity_id": entity_id, "assembly_id": "1", "accessions": ";".join(accessions),
           "resolution": resolution, "methods": ";".join(methods), "description": description,
           "title": title, "canonical_coverage": canonical_coverage, "declared_subunits": n,
           "alternate_subunit_counts": ";".join(map(str, other_counts)), "assembly_count": len(assemblies),
           "domain_architecture": ";".join(x[1] for x in domains),
           "release_date": entry.get("rcsb_accession_info", {}).get("initial_release_date", ""),
           "source_organisms": ";".join(x.get("ncbi_scientific_name", "") for x in organisms),
           "source_taxa": ";".join(str(x.get("ncbi_taxonomy_id", "")) for x in organisms),
           "assembly_assignment": assembly.get("pdbx_struct_assembly", {}).get("details", ""),
           "symmetry": ";".join(x.get("symbol", "") for x in assembly.get("rcsb_struct_symmetry", []) if x.get("kind") == "Global Symmetry"),
           "mutation_count": poly.get("rcsb_mutation_count"), "exclusion_reasons": reasons,
           "sequence": poly.get("pdbx_seq_one_letter_code_can", ""),
           "solution_evidence": "not_audited", "evidence_tier": "structural_benchmark_only"}
    return row


def family_run(family, settings):
    group = family["family_id"]
    cache = ROOT / "screened_v2" / f"{group}.json"
    if cache.exists():
        previous = json.loads(cache.read_text(encoding="utf-8"))
        if not any(row.get("status") == "unresolved" for row in previous["screened"]):
            return previous
        archive = ROOT / "screened_retries" / (group + "." + digest(cache.read_text())[:12] + ".json")
        archive.parent.mkdir(exist_ok=True)
        archive.write_bytes(cache.read_bytes())
    screened, selected, seen_sequences, seen_accessions = [], [], set(), set()
    architecture = None
    for protein in family["proteins"][:settings["max_proteins_per_family"]]:
        name, aliases = protein["source_protein_id"], protein["accession_aliases"]
        if not aliases:
            screened.append({"source_protein_id": name, "status": "unresolved", "exclusion_reasons": ["no_source_accession_mapping"]})
            continue
        try:
            hits = search(aliases, quality=True)
        except Exception as error:
            screened.append({"source_protein_id": name, "status": "unresolved", "exclusion_reasons": ["search_failed"], "error": str(error)[:1500]})
            continue
        if not hits:
            screened.append({"source_protein_id": name, "status": "excluded", "exclusion_reasons": ["no_entry_passes_search_filters"]})
        for hit in hits[:settings["max_entries_per_protein"]]:
            pdb, entity = hit["identifier"].split("_")
            try:
                row = eligible_metadata(pdb, entity, aliases)
                row.update({"family_id": group, "superfamily_id": family["superfamily_id"], "source_protein_id": name,
                            "source_search_hits": len(hits), "source_domains": protein["source_domains"], "status": "excluded"})
                if not row["exclusion_reasons"]:
                    canonical = uniprot(row["accessions"])
                    sequence = canonical.get("sequence", {}).get("value", "")
                    row["canonical_accession"] = canonical.get("primaryAccession", "")
                    row["canonical_sequence"] = sequence
                    row["canonical_length"] = len(sequence)
                    row["canonical_sequence_sha256"] = digest(sequence)
                    row["canonical_reviewed"] = canonical.get("entryType", "")
                    row["canonical_protein_existence"] = canonical.get("proteinExistence", "")
                    membrane = [f for f in canonical.get("features", []) if f.get("type") in {"Transmembrane", "Intramembrane"}]
                    row["canonical_membrane_features"] = membrane
                    row["canonical_subcellular_locations"] = [c for c in canonical.get("comments", []) if c.get("commentType") == "SUBCELLULAR LOCATION"]
                    if membrane:
                        row["exclusion_reasons"].append("uniprot_membrane_feature")
                    if not sequence:
                        row["exclusion_reasons"].append("canonical_sequence_unavailable")
                if not row["exclusion_reasons"]:
                    seqhash = digest(row["sequence"])
                    if row["canonical_sequence_sha256"] in seen_sequences or row["canonical_accession"] in seen_accessions:
                        row["exclusion_reasons"].append("duplicate_sequence_or_accession")
                    if architecture is not None and row["domain_architecture"] != architecture:
                        row["exclusion_reasons"].append("domain_architecture_mismatch")
                    if not row["exclusion_reasons"]:
                        path = fetch(f"https://files.rcsb.org/download/{pdb}-assembly1.cif.gz", f"raw/assemblies/{pdb}-assembly1.cif.gz", 100_000_000)
                        chains, residues, report = parse_polymer(path)
                        row["minimum_observed_coverage"] = min(x["coverage"] for x in report["chains"])
                        row["observed_subunits"] = len(chains)
                        if len(chains) != row["declared_subunits"]:
                            row["exclusion_reasons"].append("assembly_coordinate_count_mismatch")
                        if row["minimum_observed_coverage"] < 0.8:
                            row["exclusion_reasons"].append("incomplete_polymer")
                        if not row["exclusion_reasons"]:
                            row["status"] = "selected"
                            row["sequence_sha256"] = seqhash
                            architecture = row["domain_architecture"]
                            seen_sequences.add(row["canonical_sequence_sha256"])
                            seen_accessions.add(row["canonical_accession"])
                            selected.append(row)
                screened.append(row)
                if row["status"] == "selected":
                    break
                if "uniprot_membrane_feature" in row["exclusion_reasons"]:
                    break
            except Exception as error:
                screened.append({"source_protein_id": name, "pdb_id": pdb, "status": "unresolved", "exclusion_reasons": ["metadata_or_coordinate_failure"], "error": str(error)[:1500]})
        if len(selected) >= settings["proteins_per_family_target"]:
            break
    result = {"family_id": group, "superfamily_id": family["superfamily_id"], "selected": selected, "screened": screened}
    cache.parent.mkdir(exist_ok=True)
    cache.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(json.dumps({"family": group, "selected": len(selected), "screened": len(screened)}), flush=True)
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--pilot-families", type=int, default=0)
    parser.add_argument("--workers", type=int, default=3)
    args = parser.parse_args()
    settings = freeze()
    candidates = settings["families"][:args.pilot_families or settings["max_screened_families"]]
    results = []
    for offset in range(0, len(candidates), args.workers):
        batch = candidates[offset:offset + args.workers]
        with ThreadPoolExecutor(max_workers=args.workers) as executor:
            results.extend(executor.map(lambda f: family_run(f, settings), batch))
        usable = [r for r in results if len(r["selected"]) >= 3]
        if not args.pilot_families and len(usable) >= settings["family_target"]:
            break
    eligible = [r for r in results if len(r["selected"]) >= 3][:settings["family_target"]]
    chosen = [row for family in eligible for row in family["selected"]]
    (ROOT / "selected_cohort.json").write_text(json.dumps(chosen, indent=2), encoding="utf-8")
    (ROOT / "screened_cohort.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
    print(json.dumps({"selected_assemblies": len(chosen), "selected_families": len(eligible), "screened_families": len(results)}), flush=True)


if __name__ == "__main__":
    main()
