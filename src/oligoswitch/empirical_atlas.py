"""Residue-mapped empirical descriptors for oligomeric-state contrasts.

The functions in this module deliberately operate on deposited biological
assemblies and expose every mapping decision.  They are intended for compact
mechanistic pilots and regression tests, not for assigning solution-state
stoichiometry from coordinates alone.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .alignment import needleman_wunsch
from .interfaces import InterfaceFeatures, all_interfaces
from .pdbio import Atom, atoms_by_chain, ca_trace


ResidueKey = tuple[int, str]


@dataclass(frozen=True)
class InterfaceFootprint:
    chain_a: str
    chain_b: str
    residues_a: frozenset[ResidueKey]
    residues_b: frozenset[ResidueKey]
    contact_pairs: frozenset[tuple[ResidueKey, ResidueKey]]


def strongest_interface(atoms: list[Atom]) -> InterfaceFeatures:
    interfaces = all_interfaces(atoms)
    if not interfaces:
        raise ValueError("assembly has no chain interfaces")
    return interfaces[0]


def interface_footprint(
    atoms: list[Atom], chain_a: str, chain_b: str, cutoff: float = 5.0
) -> InterfaceFootprint:
    grouped = atoms_by_chain(atoms)
    first = grouped[chain_a]
    second = grouped[chain_b]
    xyz_second = np.vstack([atom.coordinate for atom in second])
    cutoff_squared = cutoff * cutoff
    residues_a: set[ResidueKey] = set()
    residues_b: set[ResidueKey] = set()
    pairs: set[tuple[ResidueKey, ResidueKey]] = set()
    for start in range(0, len(first), 512):
        block = first[start : start + 512]
        xyz_first = np.vstack([atom.coordinate for atom in block])
        squared = np.sum((xyz_first[:, None, :] - xyz_second[None, :, :]) ** 2, axis=2)
        rows, columns = np.where(squared <= cutoff_squared)
        for row, column in zip(rows.tolist(), columns.tolist(), strict=True):
            atom_a = block[row]
            atom_b = second[column]
            key_a = (atom_a.residue_number, atom_a.insertion_code)
            key_b = (atom_b.residue_number, atom_b.insertion_code)
            residues_a.add(key_a)
            residues_b.add(key_b)
            pairs.add((key_a, key_b))
    return InterfaceFootprint(
        chain_a=chain_a,
        chain_b=chain_b,
        residues_a=frozenset(residues_a),
        residues_b=frozenset(residues_b),
        contact_pairs=frozenset(pairs),
    )


def _sequence_position_map(atoms: list[Atom], chain: str) -> tuple[str, list[ResidueKey]]:
    sequence, _, keys = ca_trace(atoms, chain)
    return sequence, keys


def global_alignment_pairs(
    first: str, second: str, match: int = 2, mismatch: int = -1, gap: int = -2
) -> list[tuple[int, int]]:
    """Return all residue-residue pairs from a deterministic global alignment."""
    rows, columns = len(first) + 1, len(second) + 1
    score = np.zeros((rows, columns), dtype=int)
    trace = np.zeros((rows, columns), dtype=np.int8)
    score[:, 0] = np.arange(rows) * gap
    score[0, :] = np.arange(columns) * gap
    trace[1:, 0] = 1
    trace[0, 1:] = 2
    for i in range(1, rows):
        for j in range(1, columns):
            candidates = (
                score[i - 1, j - 1] + (match if first[i - 1] == second[j - 1] else mismatch),
                score[i - 1, j] + gap,
                score[i, j - 1] + gap,
            )
            trace[i, j] = int(np.argmax(candidates))
            score[i, j] = candidates[trace[i, j]]
    pairs: list[tuple[int, int]] = []
    i, j = len(first), len(second)
    while i or j:
        direction = trace[i, j]
        if i and j and direction == 0:
            pairs.append((i - 1, j - 1))
            i -= 1
            j -= 1
        elif i and (j == 0 or direction == 1):
            i -= 1
        else:
            j -= 1
    return list(reversed(pairs))


def mapped_interface_comparison(
    reference_atoms: list[Atom],
    reference_chains: tuple[str, str],
    mobile_atoms: list[Atom],
    mobile_chains: tuple[str, str],
    cutoff: float = 5.0,
) -> dict[str, object]:
    """Compare homologous interface footprints using identical aligned residues.

    Mapping is performed independently for the anchor and partner chains.  Only
    identical residue matches are used, which makes contact retention a
    conservative lower bound when substitutions occur at the interface.
    """
    ref_a, ref_b = reference_chains
    mob_a, mob_b = mobile_chains
    ref_fp = interface_footprint(reference_atoms, ref_a, ref_b, cutoff=cutoff)
    mob_fp = interface_footprint(mobile_atoms, mob_a, mob_b, cutoff=cutoff)
    ref_seq_a, ref_keys_a = _sequence_position_map(reference_atoms, ref_a)
    ref_seq_b, ref_keys_b = _sequence_position_map(reference_atoms, ref_b)
    mob_seq_a, mob_keys_a = _sequence_position_map(mobile_atoms, mob_a)
    mob_seq_b, mob_keys_b = _sequence_position_map(mobile_atoms, mob_b)
    matches_a = needleman_wunsch(ref_seq_a, mob_seq_a)
    matches_b = needleman_wunsch(ref_seq_b, mob_seq_b)
    map_a = {ref_keys_a[i]: mob_keys_a[j] for i, j in matches_a}
    map_b = {ref_keys_b[i]: mob_keys_b[j] for i, j in matches_b}

    ref_anchor_mapped = {key for key in ref_fp.residues_a if key in map_a}
    mobile_anchor_as_ref = {key for key, mapped in map_a.items() if mapped in mob_fp.residues_a}
    union = ref_anchor_mapped | mobile_anchor_as_ref
    intersection = ref_anchor_mapped & mobile_anchor_as_ref

    mapped_ref_contacts = {
        (map_a[first], map_b[second])
        for first, second in ref_fp.contact_pairs
        if first in map_a and second in map_b
    }
    contact_union = mapped_ref_contacts | set(mob_fp.contact_pairs)
    contact_intersection = mapped_ref_contacts & set(mob_fp.contact_pairs)

    ref_positions = {key: index for index, key in enumerate(ref_keys_a)}
    retained = sorted(ref_positions[key] for key in intersection if key in ref_positions)
    lost = sorted(ref_positions[key] for key in ref_anchor_mapped - intersection if key in ref_positions)
    gained = sorted(ref_positions[key] for key in mobile_anchor_as_ref - intersection if key in ref_positions)
    substitutions = sorted(
        i for i, j in global_alignment_pairs(ref_seq_a, mob_seq_a)
        if ref_seq_a[i] != mob_seq_a[j]
    )

    return {
        "mapped_anchor_positions": len(map_a),
        "mapped_partner_positions": len(map_b),
        "reference_interface_positions": len(ref_anchor_mapped),
        "mobile_interface_positions": len(mobile_anchor_as_ref),
        "retained_interface_positions": len(intersection),
        "lost_interface_positions": len(ref_anchor_mapped - intersection),
        "gained_interface_positions": len(mobile_anchor_as_ref - intersection),
        "interface_footprint_jaccard": len(intersection) / max(1, len(union)),
        "mapped_contact_jaccard": len(contact_intersection) / max(1, len(contact_union)),
        "retained_positions": retained,
        "lost_positions": lost,
        "gained_positions": gained,
        "substitution_positions": substitutions,
        "reference_length": len(ref_seq_a),
    }


def pairwise_sequence_identity(sequences: list[str]) -> np.ndarray:
    matrix = np.eye(len(sequences), dtype=float)
    for first in range(len(sequences)):
        for second in range(first + 1, len(sequences)):
            matches = needleman_wunsch(sequences[first], sequences[second])
            value = len(matches) / max(len(sequences[first]), len(sequences[second]), 1)
            matrix[first, second] = matrix[second, first] = value
    return matrix


def principal_coordinates(features: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Return standardized two-axis principal coordinates and variance shares."""
    values = np.asarray(features, dtype=float)
    if values.ndim != 2 or values.shape[0] < 2:
        raise ValueError("features must contain at least two observations")
    scale = values.std(axis=0)
    scale[scale == 0] = 1.0
    standardized = (values - values.mean(axis=0)) / scale
    _, singular, right = np.linalg.svd(standardized, full_matrices=False)
    coordinates = standardized @ right[:2].T
    variance = singular**2
    shares = variance[:2] / max(float(variance.sum()), np.finfo(float).eps)
    return coordinates, shares
