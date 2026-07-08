"""Checksums and compact provenance records."""

from __future__ import annotations

import hashlib
import json
import platform
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def git_commit(root: str | Path) -> str | None:
    try:
        return subprocess.check_output(
            ["git", "-C", str(root), "rev-parse", "HEAD"],
            text=True,
            stderr=subprocess.DEVNULL,
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        return None


def provenance_record(inputs: list[str | Path], root: str | Path) -> dict[str, object]:
    root_path = Path(root).resolve()

    def portable_path(path: str | Path) -> str:
        resolved = Path(path).resolve()
        try:
            return resolved.relative_to(root_path).as_posix()
        except ValueError:
            return resolved.name

    return {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "git_commit": git_commit(root),
        "inputs": [
            {"path": portable_path(path), "sha256": sha256_file(path), "bytes": Path(path).stat().st_size}
            for path in inputs
        ],
    }


def write_json(path: str | Path, payload: dict[str, object]) -> None:
    Path(path).write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
