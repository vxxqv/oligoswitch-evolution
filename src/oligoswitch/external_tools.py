"""Fail-fast, provenance-capturing adapters for external bioinformatics tools."""

from __future__ import annotations

import hashlib
import json
import shutil
import subprocess
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Sequence


@dataclass(frozen=True)
class ToolSpec:
    name: str
    executable: str
    version_arguments: tuple[str, ...]
    purpose: str
    required_for: str


@dataclass(frozen=True)
class ToolStatus:
    name: str
    executable: str
    available: bool
    resolved_path: str | None
    version_text: str | None
    purpose: str
    required_for: str


TOOL_REGISTRY = (
    ToolSpec("MMseqs2", "mmseqs", ("version",), "leakage-safe sequence clustering", "full-scale"),
    ToolSpec("MAFFT", "mafft", ("--version",), "family multiple sequence alignment", "full-scale"),
    ToolSpec("Clustal Omega", "clustalo", ("--version",), "independent multiple-alignment sensitivity analysis", "full-scale"),
    ToolSpec("PRANK", "prank", ("-help",), "indel-aware alignment sensitivity analysis", "indel analysis"),
    ToolSpec("IQ-TREE 2", "iqtree2", ("--version",), "maximum-likelihood phylogenetics", "full-scale"),
    ToolSpec("Foldseek", "foldseek", ("version",), "structural homology search", "full-scale"),
    ToolSpec("DSSP", "mkdssp", ("--version",), "secondary structure and accessibility", "full-scale"),
    ToolSpec("MEME", "meme", ("-version",), "protein motif discovery", "full-scale"),
    ToolSpec("IUPred3", "iupred3.py", ("--help",), "intrinsic-disorder and context annotation", "mechanism analysis"),
    ToolSpec("R", "Rscript", ("--version",), "mixed models, phylogenetic sensitivity, and publication graphics", "inference"),
    ToolSpec("AlphaFold/ColabFold", "colabfold_batch", ("--help",), "competing-stoichiometry structure prediction", "deep cases"),
    ToolSpec("OpenMM", "openmm", ("--help",), "replicate molecular simulation alternative", "deep cases"),
    ToolSpec("FoldX", "foldx", ("--help",), "targeted stability and interface perturbation", "deep cases"),
    ToolSpec("RosettaScripts", "rosetta_scripts", ("-help",), "independent energetic perturbation", "deep cases"),
    ToolSpec("GROMACS", "gmx", ("--version",), "explicit-solvent molecular dynamics", "deep cases"),
)


def sha256(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def preflight(specs: Sequence[ToolSpec] = TOOL_REGISTRY) -> list[ToolStatus]:
    statuses = []
    for spec in specs:
        resolved = shutil.which(spec.executable)
        version = None
        if resolved:
            completed = subprocess.run(
                [resolved, *spec.version_arguments], capture_output=True, text=True, check=False, timeout=30
            )
            version = (completed.stdout or completed.stderr).strip().splitlines()[0][:500] if (completed.stdout or completed.stderr) else None
        statuses.append(
            ToolStatus(spec.name, spec.executable, bool(resolved), resolved, version, spec.purpose, spec.required_for)
        )
    return statuses


def run_captured(
    command: Sequence[str],
    log_path: str | Path,
    provenance_path: str | Path,
    inputs: Sequence[str | Path] = (),
    outputs: Sequence[str | Path] = (),
    timeout_seconds: int | None = None,
) -> None:
    if not command or not shutil.which(command[0]):
        raise FileNotFoundError(f"required executable is unavailable: {command[0] if command else '<empty>'}")
    started = datetime.now(timezone.utc).isoformat()
    completed = subprocess.run(command, capture_output=True, text=True, check=False, timeout=timeout_seconds)
    Path(log_path).parent.mkdir(parents=True, exist_ok=True)
    Path(log_path).write_text(completed.stdout + "\n[stderr]\n" + completed.stderr, encoding="utf-8")
    payload = {
        "command": list(command),
        "started_utc": started,
        "finished_utc": datetime.now(timezone.utc).isoformat(),
        "exit_code": completed.returncode,
        "input_sha256": {str(path): sha256(path) for path in inputs},
        "output_sha256": {str(path): sha256(path) for path in outputs if Path(path).exists()},
    }
    Path(provenance_path).parent.mkdir(parents=True, exist_ok=True)
    Path(provenance_path).write_text(json.dumps(payload, indent=2), encoding="utf-8")
    if completed.returncode != 0:
        raise RuntimeError(f"external command failed with exit code {completed.returncode}: {command[0]}")


def write_preflight(path: str | Path, specs: Sequence[ToolSpec] = TOOL_REGISTRY) -> None:
    payload = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "tools": [asdict(status) for status in preflight(specs)],
    }
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(payload, indent=2), encoding="utf-8")
