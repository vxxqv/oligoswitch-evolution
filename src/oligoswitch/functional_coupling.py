"""Chain-aware distances between interface changes and functional residues."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable

import numpy as np

from .pdbio import Atom


@dataclass(frozen=True)
class FunctionalSite:
    chain_id: str
    residue_number: int
    insertion_code: str = ""
    category: str = "functional"
    evidence_source: str = "curated"


def residue_centroids(atoms: Iterable[Atom]) -> dict[tuple[str, int, str], np.ndarray]:
    grouped: dict[tuple[str, int, str], list[np.ndarray]] = {}
    for atom in atoms:
        grouped.setdefault(atom.residue_key, []).append(atom.coordinate)
    return {key: np.mean(values, axis=0) for key, values in grouped.items()}


def proximity_table(
    atoms: list[Atom],
    changed_residues: Iterable[tuple[str, int, str]],
    functional_sites: Iterable[FunctionalSite],
) -> list[dict[str, object]]:
    centroids = residue_centroids(atoms)
    sites = list(functional_sites)
    rows = []
    for changed in changed_residues:
        if changed not in centroids:
            continue
        for site in sites:
            key = (site.chain_id, site.residue_number, site.insertion_code)
            if key not in centroids:
                continue
            rows.append({
                "changed_chain": changed[0],
                "changed_residue": changed[1],
                "functional_chain": site.chain_id,
                "functional_residue": site.residue_number,
                "functional_category": site.category,
                "evidence_source": site.evidence_source,
                "distance_angstrom": float(np.linalg.norm(centroids[changed] - centroids[key])),
                "intersubunit": changed[0] != site.chain_id,
            })
    return rows


def classify_functional_consequence(rows: list[dict[str, object]]) -> str:
    if not rows:
        return "no known functional coupling"
    minimum = min(float(row["distance_angstrom"]) for row in rows)
    near = [row for row in rows if float(row["distance_angstrom"]) <= 8.0]
    categories = {str(row["functional_category"]).lower() for row in near}
    if any("catal" in category or "active" in category for category in categories):
        if any(bool(row["intersubunit"]) for row in near):
            return "direct intersubunit active-site formation"
        return "direct active-site proximity"
    if any("ligand" in category or "metal" in category for category in categories):
        return "ligand-site remodeling"
    if minimum <= 15.0:
        return "allosteric or network proximity"
    return "structural stabilization only"

