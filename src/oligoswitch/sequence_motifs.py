"""Alignment QC and family-aware protein motif discovery."""

from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np

from .statistics import benjamini_hochberg


AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"


@dataclass(frozen=True)
class SequenceRecord:
    sequence_id: str
    family_id: str
    state: str
    sequence: str


@dataclass(frozen=True)
class MotifResult:
    motif: str
    family_count: int
    target_mean: float
    reference_mean: float
    paired_effect: float
    p_value: float
    q_value: float


def read_fasta(path: str | Path) -> dict[str, str]:
    records: dict[str, str] = {}
    identifier: str | None = None
    chunks: list[str] = []
    for raw in Path(path).read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if identifier is not None:
                records[identifier] = "".join(chunks).upper()
            identifier = line[1:].split()[0]
            if not identifier or identifier in records:
                raise ValueError("FASTA identifiers must be non-empty and unique")
            chunks = []
        elif identifier is None:
            raise ValueError("Sequence encountered before FASTA header")
        else:
            chunks.append(line)
    if identifier is not None:
        records[identifier] = "".join(chunks).upper()
    return records


def alignment_occupancy(alignment: Sequence[str]) -> np.ndarray:
    if not alignment or len({len(sequence) for sequence in alignment}) != 1:
        raise ValueError("alignment must contain equal-length sequences")
    array = np.array([list(sequence) for sequence in alignment])
    return np.mean((array != "-") & (array != "X"), axis=0)


def trim_alignment(alignment: Sequence[str], minimum_occupancy: float = 0.7) -> list[str]:
    if not 0 <= minimum_occupancy <= 1:
        raise ValueError("minimum occupancy must lie in [0, 1]")
    occupancy = alignment_occupancy(alignment)
    keep = occupancy >= minimum_occupancy
    return ["".join(np.asarray(list(sequence))[keep]) for sequence in alignment]


def shannon_entropy(column: Iterable[str], pseudocount: float = 0.5) -> float:
    counts = Counter(residue for residue in column if residue in AMINO_ACIDS)
    values = np.array([counts[residue] + pseudocount for residue in AMINO_ACIDS], dtype=float)
    probability = values / values.sum()
    return float(-np.sum(probability * np.log2(probability)))


def state_information_profile(
    alignment: Sequence[str], states: Sequence[str], target_state: str, pseudocount: float = 0.5
) -> np.ndarray:
    """Jensen-Shannon divergence between target and non-target residue profiles."""
    if len(alignment) != len(states) or not alignment:
        raise ValueError("alignment and states must be non-empty and aligned")
    if len({len(sequence) for sequence in alignment}) != 1:
        raise ValueError("alignment sequences must have equal length")
    array = np.array([list(sequence) for sequence in alignment])
    mask = np.asarray(states) == target_state
    if not np.any(mask) or np.all(mask):
        raise ValueError("target and reference sequences are both required")
    result = np.zeros(array.shape[1], dtype=float)
    for position in range(array.shape[1]):
        p_counts = Counter(array[mask, position])
        q_counts = Counter(array[~mask, position])
        p = np.array([p_counts[a] + pseudocount for a in AMINO_ACIDS], dtype=float)
        q = np.array([q_counts[a] + pseudocount for a in AMINO_ACIDS], dtype=float)
        p /= p.sum()
        q /= q.sum()
        midpoint = 0.5 * (p + q)
        result[position] = 0.5 * np.sum(p * np.log2(p / midpoint)) + 0.5 * np.sum(
            q * np.log2(q / midpoint)
        )
    return result


def _kmers(sequence: str, width: int) -> set[str]:
    clean = sequence.replace("-", "")
    return {
        clean[index : index + width]
        for index in range(max(0, len(clean) - width + 1))
        if set(clean[index : index + width]) <= set(AMINO_ACIDS)
    }


def discover_family_aware_motifs(
    records: Sequence[SequenceRecord],
    target_state: str,
    reference_state: str,
    width: int = 5,
    permutations: int = 2000,
    seed: int = 1,
    minimum_families: int = 3,
) -> list[MotifResult]:
    """Test k-mer association using one paired summary per family.

    Sequence labels are permuted within family, preserving family size and state counts.
    This retains the dependence structure and avoids treating residues as independent.
    """
    if width < 2 or permutations < 100:
        raise ValueError("width must be at least two and permutations at least 100")
    by_family: dict[str, list[SequenceRecord]] = defaultdict(list)
    for record in records:
        if record.state in {target_state, reference_state}:
            by_family[record.family_id].append(record)
    eligible = {
        family: members
        for family, members in by_family.items()
        if {member.state for member in members} == {target_state, reference_state}
    }
    motif_families: Counter[str] = Counter()
    encoded: dict[str, list[tuple[str, set[str]]]] = {}
    for family, members in eligible.items():
        encoded[family] = [(member.state, _kmers(member.sequence, width)) for member in members]
        for motif in set().union(*(motifs for _, motifs in encoded[family])):
            motif_families[motif] += 1
    candidates = sorted(motif for motif, count in motif_families.items() if count >= minimum_families)
    if not candidates:
        return []
    observed = np.zeros(len(candidates), dtype=float)
    target_means = np.zeros(len(candidates), dtype=float)
    reference_means = np.zeros(len(candidates), dtype=float)
    family_effects: list[np.ndarray] = []
    for members in encoded.values():
        target_sets = [motifs for state, motifs in members if state == target_state]
        reference_sets = [motifs for state, motifs in members if state == reference_state]
        target = np.array([np.mean([motif in values for values in target_sets]) for motif in candidates])
        reference = np.array([np.mean([motif in values for values in reference_sets]) for motif in candidates])
        family_effects.append(target - reference)
        target_means += target
        reference_means += reference
    effects = np.vstack(family_effects)
    observed[:] = effects.mean(axis=0)
    target_means /= len(encoded)
    reference_means /= len(encoded)
    generator = np.random.default_rng(seed)
    exceed = np.zeros(len(candidates), dtype=int)
    for _ in range(permutations):
        null_family_effects = []
        for members in encoded.values():
            labels = np.array([state for state, _ in members], dtype=object)
            shuffled = generator.permutation(labels)
            target_sets = [members[index][1] for index in range(len(members)) if shuffled[index] == target_state]
            reference_sets = [members[index][1] for index in range(len(members)) if shuffled[index] == reference_state]
            target = np.array([np.mean([motif in values for values in target_sets]) for motif in candidates])
            reference = np.array([np.mean([motif in values for values in reference_sets]) for motif in candidates])
            null_family_effects.append(target - reference)
        null_effect = np.vstack(null_family_effects).mean(axis=0)
        exceed += np.abs(null_effect) >= np.abs(observed)
    p_values = (exceed + 1) / (permutations + 1)
    q_values = benjamini_hochberg(p_values)
    results = [
        MotifResult(
            motif=motif,
            family_count=motif_families[motif],
            target_mean=float(target_means[index]),
            reference_mean=float(reference_means[index]),
            paired_effect=float(observed[index]),
            p_value=float(p_values[index]),
            q_value=float(q_values[index]),
        )
        for index, motif in enumerate(candidates)
    ]
    return sorted(results, key=lambda result: (result.q_value, -abs(result.paired_effect), result.motif))
