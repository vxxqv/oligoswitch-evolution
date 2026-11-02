from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import tarfile
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "dependencies"))
import requests

REST_SCRIPT = Path(os.environ["OLIGOSWITCH_RCSB_ADAPTER"]) if os.environ.get("OLIGOSWITCH_RCSB_ADAPTER") else None
UNIPROT_SCRIPT = Path(os.environ["OLIGOSWITCH_UNIPROT_ADAPTER"]) if os.environ.get("OLIGOSWITCH_UNIPROT_ADAPTER") else None


def stamp():
    return datetime.now(timezone.utc).isoformat()


def provenance(path, url, kind, extra=None):
    record = {"path": str(path.relative_to(ROOT)), "url": url, "kind": kind,
              "retrieved_utc": stamp(), "bytes": path.stat().st_size,
              "sha256": hashlib.sha256(path.read_bytes()).hexdigest(), **(extra or {})}
    with (ROOT / "downloads.jsonl").open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(record) + "\n")
    return record


def fetch(url, relative, max_bytes=600_000_000):
    path = ROOT / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        return path
    temp = path.with_suffix(path.suffix + ".part")
    with requests.get(url, stream=True, timeout=(30, 90)) as response:
        response.raise_for_status()
        total = 0
        with temp.open("wb") as handle:
            for chunk in response.iter_content(1024 * 1024):
                total += len(chunk)
                if total > max_bytes:
                    raise ValueError("Download exceeds declared limit")
                handle.write(chunk)
    temp.replace(path)
    print(json.dumps(provenance(path, url, "download")), flush=True)
    return path


def rest(resource, pdb, suffix=None):
    remote = f"core/{resource}/{pdb}" + (f"/{suffix}" if suffix is not None else "")
    local = ROOT / "raw" / "metadata" / (remote.replace("/", "_") + ".json")
    if local.exists():
        return json.loads(local.read_text(encoding="utf-8"))
    local.parent.mkdir(parents=True, exist_ok=True)
    payload = {"base_url": "https://data.rcsb.org/rest/v1", "path": remote,
                             "max_depth": 2, "max_items": 2, "save_raw": True,
                             "raw_output_path": str(local), "timeout_sec": 60}
    if REST_SCRIPT:
        spec = importlib.util.spec_from_file_location("rcsb_skill_client", REST_SCRIPT)
        client = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(client)
        result = client.execute(payload)
        if not result.get("ok"):
            raise RuntimeError(json.dumps(result))
    else:
        response = requests.get("https://data.rcsb.org/rest/v1/" + remote, timeout=60)
        response.raise_for_status()
        local.write_text(response.text, encoding="utf-8")
    provenance(local, "https://data.rcsb.org/rest/v1/" + remote, "RCSB skill REST")
    return json.loads(local.read_text(encoding="utf-8"))


def search(accessions, quality=False):
    accession_query = {"type": "terminal", "service": "text", "parameters": {
             "attribute": "rcsb_polymer_entity_container_identifiers.reference_sequence_identifiers.database_accession",
             "operator": "in", "value": sorted(accessions)}}
    query = {"query": accession_query, "return_type": "polymer_entity",
             "request_options": {"return_all_hits": True, "results_content_type": ["experimental"]}}
    if quality:
        conditions = [accession_query]
        for attribute, operator, value in [
            ("rcsb_entry_info.resolution_combined", "less_or_equal", 3.5),
            ("rcsb_entry_info.polymer_entity_count", "equals", 1),
            ("entity_poly.rcsb_mutation_count", "equals", 0)]:
            conditions.append({"type": "terminal", "service": "text", "parameters": {
                "attribute": attribute, "operator": operator, "value": value}})
        query["query"] = {"type": "group", "logical_operator": "and", "nodes": conditions}
        query["request_options"]["sort"] = [{"sort_by": "rcsb_entry_info.resolution_combined", "direction": "asc"},
                                             {"sort_by": "rcsb_accession_info.initial_release_date", "direction": "asc"}]
    digest = hashlib.sha256(json.dumps(query, sort_keys=True).encode()).hexdigest()
    target = ROOT / "raw/search" / f"{digest}.json"
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.exists():
        return json.loads(target.read_text(encoding="utf-8")).get("result_set", [])
    (target.parent / f"{digest}.request.json").write_text(json.dumps(query, indent=2), encoding="utf-8")
    if REST_SCRIPT:
        spec = importlib.util.spec_from_file_location("rcsb_skill_search", REST_SCRIPT)
        client = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(client)
        result = client.execute({"base_url": "https://search.rcsb.org/rcsbsearch/v2", "path": "query",
                                 "params": {"json": json.dumps(query)}, "max_items": 2,
                                 "response_format": "text",
                                 "save_raw": True, "raw_output_path": str(target), "timeout_sec": 60})
        if not result.get("ok"):
            raise RuntimeError(json.dumps(result))
        if result.get("status_code") == 204:
            target.replace(target.with_suffix(".http204.txt"))
            target.write_text('{"result_set": []}', encoding="utf-8")
        (target.parent / f"{digest}.response.json").write_text(json.dumps({
            "status_code": result.get("status_code"), "normalized_empty_response": result.get("status_code") == 204}), encoding="utf-8")
    else:
        response = requests.get("https://search.rcsb.org/rcsbsearch/v2/query", params={"json": json.dumps(query)}, timeout=60)
        response.raise_for_status()
        target.write_text(response.text if response.status_code != 204 else '{"result_set": []}', encoding="utf-8")
    provenance(target, "https://search.rcsb.org/rcsbsearch/v2/query", "RCSB Search", {"request_sha256": digest})
    return json.loads(target.read_text(encoding="utf-8")).get("result_set", [])


def uniprot(accession):
    target = ROOT / "raw/uniprot" / f"{accession}.json"
    if target.exists():
        return json.loads(target.read_text(encoding="utf-8"))
    target.parent.mkdir(parents=True, exist_ok=True)
    url = f"https://rest.uniprot.org/uniprotkb/{accession}"
    if UNIPROT_SCRIPT:
        spec = importlib.util.spec_from_file_location("uniprot_skill_client", UNIPROT_SCRIPT)
        client = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(client)
        result = client.execute({"base_url": "https://rest.uniprot.org", "path": f"uniprotkb/{accession}",
                                 "params": {"format": "json"}, "save_raw": True, "raw_output_path": str(target),
                                 "timeout_sec": 60, "max_items": 2, "max_depth": 2})
        if not result.get("ok"):
            raise RuntimeError(json.dumps(result))
    else:
        response = requests.get(url, params={"format": "json"}, timeout=60)
        response.raise_for_status()
        target.write_text(response.text, encoding="utf-8")
    provenance(target, url, "UniProt record")
    return json.loads(target.read_text(encoding="utf-8"))


def atlas():
    fetch("https://zenodo.org/api/records/17513384", "raw/atlas_record.json", 2_000_000)
    archive = fetch("https://zenodo.org/records/17513384/files/code.tar.bz2?download=1",
                    "raw/code.tar.bz2")
    md5 = hashlib.md5(archive.read_bytes()).hexdigest()
    if md5 != "08c18182e55be4b5a5eef0021e32ce2a":
        raise ValueError(f"Archive MD5 mismatch: {md5}")
    inventory = []
    with tarfile.open(archive, "r:bz2") as bundle:
        for member in bundle:
            inventory.append({"name": member.name, "bytes": member.size,
                              "regular_file": member.isfile()})
    (ROOT / "atlas_inventory.json").write_text(json.dumps(inventory, indent=2), encoding="utf-8")
    print(json.dumps({"members": len(inventory), "md5_verified": md5,
                      "text_candidates": [m for m in inventory if m["name"].lower().endswith((".csv", ".tsv", ".txt", ".r", ".py", ".md"))][:60]}), flush=True)


def pilot():
    receipt = {"protocol_sha256": hashlib.sha256((ROOT / "protocol.md").read_bytes()).hexdigest(),
               "started_utc": stamp(), "pdb_ids": ["1TIM", "4TIM", "3ZZL", "8QWB"]}
    freeze = ROOT / "pilot_freeze.json"
    if not freeze.exists():
        freeze.write_text(json.dumps(receipt, indent=2), encoding="utf-8")
    for pdb in receipt["pdb_ids"]:
        entry = rest("entry", pdb)
        ids = entry.get("rcsb_entry_container_identifiers", {})
        for entity in ids.get("polymer_entity_ids", []):
            rest("polymer_entity", pdb, entity)
        for assembly in ids.get("assembly_ids", []):
            rest("assembly", pdb, assembly)
        fetch(f"https://files.rcsb.org/download/{pdb}-assembly1.cif.gz",
              f"raw/assemblies/{pdb}-assembly1.cif.gz", 100_000_000)
        print(json.dumps({"pdb": pdb, "entities": ids.get("polymer_entity_ids"),
                          "assemblies": ids.get("assembly_ids")}), flush=True)


def extract():
    target = ROOT / "atlas_source"
    target.mkdir(exist_ok=True)
    records = []
    prefixes = ("code/aln/", "code/aln_nLB3/", "code/other/", "code/sequences/", "code/clusters/", "code/str/")
    suffixes = (".fa", ".fasta", ".QS", ".QS2", ".contree", ".treefile", ".rooted", ".aln", ".str", ".txt", ".tsv", ".pl", ".iqtree")
    exact = {"code/eggNOG/out.emapper.annotations", "code/eggNOG/out.emapper.pfam",
             "code/eggNOG2/out.emapper.annotations", "code/eggNOG2/out.emapper.pfam",
             "code/Figures/TableS1.txt", "code/Figures/TableS2.txt", "code/Figures/TableS3.txt"}
    with tarfile.open(ROOT / "raw/code.tar.bz2", "r:bz2") as bundle:
        for member in bundle:
            if not member.isfile() or member.name.endswith(".DS_Store"):
                continue
            include = member.name in exact or (member.name.count("/") == 1) or (member.name.startswith(prefixes) and member.name.endswith(suffixes))
            if not include:
                continue
            dest = (target / member.name).resolve()
            if not dest.is_relative_to(target.resolve()):
                raise ValueError("Unsafe archive path")
            data = bundle.extractfile(member).read()
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(data)
            records.append({"member": member.name, "bytes": len(data), "sha256": hashlib.sha256(data).hexdigest()})
    (ROOT / "extraction_manifest.json").write_text(json.dumps(records, indent=2), encoding="utf-8")
    print(json.dumps({"extracted": len(records), "bytes": sum(r["bytes"] for r in records), "folder": str(target)}), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=["atlas", "pilot", "extract"])
    args = parser.parse_args()
    {"atlas": atlas, "pilot": pilot, "extract": extract}[args.mode]()
