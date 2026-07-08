"""Transparent assembly-quality checks."""

from __future__ import annotations

from dataclasses import asdict, dataclass

from .interfaces import InterfaceFeatures
from .pdbio import Atom, atoms_by_chain


@dataclass(frozen=True)
class AssemblyQC:
    chain_count: int
    minimum_chain_length: int
    maximum_chain_length: int
    ca_completeness_proxy: float
    strongest_interface_residues: int
    pass_primary_qc: bool
    reasons: str

    def as_dict(self) -> dict[str, object]:
        return asdict(self)


def score_assembly(
    atoms: list[Atom],
    interfaces: list[InterfaceFeatures],
    expected_chain_count: int,
    minimum_chain_length: int = 30,
    minimum_interface_residues: int = 5,
) -> AssemblyQC:
    grouped = atoms_by_chain(atoms)
    lengths = []
    completeness = []
    for chain_atoms in grouped.values():
        residues = {(atom.residue_number, atom.insertion_code) for atom in chain_atoms}
        ca_residues = {
            (atom.residue_number, atom.insertion_code) for atom in chain_atoms if atom.name == "CA"
        }
        lengths.append(len(residues))
        completeness.append(len(ca_residues) / max(len(residues), 1))
    strongest = interfaces[0].interface_residues_a + interfaces[0].interface_residues_b if interfaces else 0
    reasons: list[str] = []
    if len(grouped) != expected_chain_count:
        reasons.append("chain_count_mismatch")
    if min(lengths) < minimum_chain_length:
        reasons.append("short_chain")
    if min(completeness) < 0.80:
        reasons.append("low_ca_completeness")
    if strongest < minimum_interface_residues:
        reasons.append("weak_or_missing_interface")
    return AssemblyQC(
        chain_count=len(grouped),
        minimum_chain_length=min(lengths),
        maximum_chain_length=max(lengths),
        ca_completeness_proxy=min(completeness),
        strongest_interface_residues=strongest,
        pass_primary_qc=not reasons,
        reasons="pass" if not reasons else ";".join(reasons),
    )
