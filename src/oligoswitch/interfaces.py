"""Protein-chain interface features computed from biological assemblies."""

from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations

import numpy as np

from .pdbio import Atom, atoms_by_chain


HYDROPHOBIC = {"ALA", "VAL", "ILE", "LEU", "MET", "PHE", "TRP", "PRO"}
CHARGED = {"ASP", "GLU", "LYS", "ARG", "HIS"}
POLAR = {"SER", "THR", "ASN", "GLN", "TYR", "CYS"}
AROMATIC = {"PHE", "TRP", "TYR", "HIS"}


@dataclass(frozen=True)
class InterfaceFeatures:
    chain_a: str
    chain_b: str
    atom_contacts: int
    residue_contacts: int
    interface_residues_a: int
    interface_residues_b: int
    minimum_atom_distance: float
    hydrophobic_fraction: float
    charged_fraction: float
    polar_fraction: float
    aromatic_fraction: float


def _residue_id(atom: Atom) -> tuple[str, int, str, str]:
    return atom.chain_id, atom.residue_number, atom.insertion_code, atom.residue_name


def interface_features(
    chain_a_atoms: list[Atom],
    chain_b_atoms: list[Atom],
    cutoff: float = 5.0,
    block_size: int = 512,
) -> InterfaceFeatures:
    if cutoff <= 0:
        raise ValueError("Contact cutoff must be positive")
    coordinates_b = np.vstack([atom.coordinate for atom in chain_b_atoms])
    residues_a: set[tuple[str, int, str, str]] = set()
    residues_b: set[tuple[str, int, str, str]] = set()
    residue_pairs: set[tuple[tuple[str, int, str, str], tuple[str, int, str, str]]] = set()
    atom_contacts = 0
    minimum_distance = float("inf")
    cutoff_squared = cutoff * cutoff
    for start in range(0, len(chain_a_atoms), block_size):
        block = chain_a_atoms[start : start + block_size]
        coordinates_a = np.vstack([atom.coordinate for atom in block])
        squared = np.sum((coordinates_a[:, None, :] - coordinates_b[None, :, :]) ** 2, axis=2)
        minimum_distance = min(minimum_distance, float(np.sqrt(squared.min())))
        rows, columns = np.where(squared <= cutoff_squared)
        atom_contacts += len(rows)
        for row, column in zip(rows.tolist(), columns.tolist(), strict=True):
            residue_a = _residue_id(block[row])
            residue_b = _residue_id(chain_b_atoms[column])
            residues_a.add(residue_a)
            residues_b.add(residue_b)
            residue_pairs.add((residue_a, residue_b))
    all_residues = residues_a | residues_b
    denominator = max(len(all_residues), 1)
    residue_names = [residue[-1] for residue in all_residues]
    return InterfaceFeatures(
        chain_a=chain_a_atoms[0].chain_id,
        chain_b=chain_b_atoms[0].chain_id,
        atom_contacts=atom_contacts,
        residue_contacts=len(residue_pairs),
        interface_residues_a=len(residues_a),
        interface_residues_b=len(residues_b),
        minimum_atom_distance=minimum_distance,
        hydrophobic_fraction=sum(name in HYDROPHOBIC for name in residue_names) / denominator,
        charged_fraction=sum(name in CHARGED for name in residue_names) / denominator,
        polar_fraction=sum(name in POLAR for name in residue_names) / denominator,
        aromatic_fraction=sum(name in AROMATIC for name in residue_names) / denominator,
    )


def all_interfaces(atoms: list[Atom], cutoff: float = 5.0) -> list[InterfaceFeatures]:
    grouped = atoms_by_chain(atoms)
    features = [
        interface_features(grouped[first], grouped[second], cutoff=cutoff)
        for first, second in combinations(sorted(grouped), 2)
    ]
    return sorted(features, key=lambda item: item.residue_contacts, reverse=True)
