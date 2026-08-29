#!/usr/bin/env python3
"""Download frozen RCSB biological-assembly files with checksums."""

from __future__ import annotations

import argparse
import csv
import hashlib
import os
import tempfile
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def fetch(url: str, destination: Path, retries: int = 3) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.exists() and destination.stat().st_size > 0:
        return
    headers = {"User-Agent": "oligoswitch/0.1.0 (structural-bioinformatics benchmark)"}
    last_error: Exception | None = None
    for attempt in range(retries):
        temporary_handle, temporary_name = tempfile.mkstemp(
            prefix=destination.name + ".", suffix=".part", dir=destination.parent
        )
        os.close(temporary_handle)
        temporary = Path(temporary_name)
        try:
            request = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(request, timeout=60) as response, temporary.open("wb") as output:
                while block := response.read(1024 * 1024):
                    output.write(block)
            if temporary.stat().st_size == 0:
                raise RuntimeError(f"Empty response from {url}")
            temporary.replace(destination)
            return
        except Exception as error:
            last_error = error
            temporary.unlink(missing_ok=True)
            if attempt + 1 < retries:
                time.sleep(2**attempt)
    raise RuntimeError(f"Failed to retrieve {url}") from last_error


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--manifest", default="data/manifests/benchmark_structures.csv")
    parser.add_argument("--raw-dir", default="data/raw")
    parser.add_argument("--output-manifest", default="data/manifests/download_manifest.csv")
    args = parser.parse_args()
    source = Path(args.manifest)
    raw_dir = Path(args.raw_dir)
    records: list[dict[str, str]] = []
    with source.open(newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            pdb_id = row["pdb_id"].upper()
            assembly_id = row["assembly_id"]
            url = f"https://files.rcsb.org/download/{pdb_id}.pdb{assembly_id}"
            destination = raw_dir / f"{pdb_id}-assembly{assembly_id}.pdb"
            fetch(url, destination)
            records.append(
                {
                    "pdb_id": pdb_id,
                    "assembly_id": assembly_id,
                    "url": url,
                    "retrieved_utc": datetime.now(timezone.utc).isoformat(),
                    "bytes": str(destination.stat().st_size),
                    "sha256": sha256(destination),
                    "local_path": destination.as_posix(),
                }
            )
    output = Path(args.output_manifest)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]))
        writer.writeheader()
        writer.writerows(records)
    print(f"Downloaded or verified {len(records)} assemblies; manifest: {output}")


if __name__ == "__main__":
    main()
