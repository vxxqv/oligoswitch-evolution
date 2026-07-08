"""Minimal, deterministic reader for RCSB biological-assembly PDB files."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np


AMINO_ACIDS = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "SEC": "U", "PYL": "O",
}


@dataclass(frozen=True)
class Atom:
    serial: int
    name: str
    residue_name: str
    chain_id: str
    residue_number: int
    insertion_code: str
    coordinate: np.ndarray
    element: str

    @property
    def residue_key(self) -> tuple[str, int, str]:
        return self.chain_id, self.residue_number, self.insertion_code


def parse_pdb(path: str | Path) -> list[Atom]:
    atoms: list[Atom] = []
    seen_altloc: set[tuple[str, int, str, str]] = set()
    current_model: str | None = None
    with Path(path).open("r", encoding="ascii", errors="replace") as handle:
        for line in handle:
            if line.startswith("MODEL"):
                current_model = line[10:14].strip() or "1"
                continue
            if not line.startswith(("ATOM  ", "HETATM")):
                continue
            residue_name = line[17:20].strip().upper()
            if residue_name not in AMINO_ACIDS:
                continue
            altloc = line[16:17]
            if altloc not in (" ", "A", "1"):
                continue
            base_chain_id = line[21:22].strip() or "_"
            chain_id = f"{base_chain_id}:{current_model}" if current_model is not None else base_chain_id
            residue_number = int(line[22:26])
            insertion_code = line[26:27].strip()
            atom_name = line[12:16].strip()
            altloc_key = (chain_id, residue_number, insertion_code, atom_name)
            if altloc_key in seen_altloc:
                continue
            seen_altloc.add(altloc_key)
            element = line[76:78].strip().upper() or atom_name[0].upper()
            if element == "H":
                continue
            atoms.append(
                Atom(
                    serial=int(line[6:11]),
                    name=atom_name,
                    residue_name=residue_name,
                    chain_id=chain_id,
                    residue_number=residue_number,
                    insertion_code=insertion_code,
                    coordinate=np.array(
                        [float(line[30:38]), float(line[38:46]), float(line[46:54])],
                        dtype=float,
                    ),
                    element=element,
                )
            )
    if not atoms:
        raise ValueError(f"No protein atoms were parsed from {path}")
    return atoms


def chain_ids(atoms: list[Atom]) -> list[str]:
    return sorted({atom.chain_id for atom in atoms})


def atoms_by_chain(atoms: list[Atom]) -> dict[str, list[Atom]]:
    grouped: dict[str, list[Atom]] = {}
    for atom in atoms:
        grouped.setdefault(atom.chain_id, []).append(atom)
    return grouped


def ca_trace(atoms: list[Atom], chain_id: str) -> tuple[str, np.ndarray, list[tuple[int, str]]]:
    residues: dict[tuple[int, str], Atom] = {}
    for atom in atoms:
        if atom.chain_id == chain_id and atom.name == "CA":
            residues[(atom.residue_number, atom.insertion_code)] = atom
    ordered = sorted(residues.items(), key=lambda item: (item[0][0], item[0][1]))
    if not ordered:
        raise ValueError(f"Chain {chain_id} contains no C-alpha atoms")
    sequence = "".join(AMINO_ACIDS[atom.residue_name] for _, atom in ordered)
    coordinates = np.vstack([atom.coordinate for _, atom in ordered])
    keys = [key for key, _ in ordered]
    return sequence, coordinates, keys
