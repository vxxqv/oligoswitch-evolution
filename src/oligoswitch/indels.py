"""Indel-block calling and branch-aware enrichment utilities."""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Mapping, Sequence

import numpy as np


@dataclass(frozen=True)
class IndelBlock:
    start: int
    end: int
    present_sequences: tuple[str, ...]
    absent_sequences: tuple[str, ...]
    length: int


def global_alignment_strings(
    first: str, second: str, match: int = 2, mismatch: int = -1, gap: int = -2
) -> tuple[str, str]:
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
    aligned_first, aligned_second = [], []
    i, j = len(first), len(second)
    while i or j:
        direction = trace[i, j]
        if i and j and direction == 0:
            aligned_first.append(first[i - 1])
            aligned_second.append(second[j - 1])
            i -= 1
            j -= 1
        elif i and (j == 0 or direction == 1):
            aligned_first.append(first[i - 1])
            aligned_second.append("-")
            i -= 1
        else:
            aligned_first.append("-")
            aligned_second.append(second[j - 1])
            j -= 1
    return "".join(reversed(aligned_first)), "".join(reversed(aligned_second))


def pairwise_indel_blocks(first: str, second: str) -> list[dict[str, int | str]]:
    aligned_first, aligned_second = global_alignment_strings(first, second)
    rows = []
    position_first = position_second = 0
    index = 0
    while index < len(aligned_first):
        a, b = aligned_first[index], aligned_second[index]
        if a != "-":
            position_first += 1
        if b != "-":
            position_second += 1
        if (a == "-") == (b == "-"):
            index += 1
            continue
        event_type = "insertion_in_second" if a == "-" else "deletion_in_second"
        start_first, start_second = position_first, position_second
        length = 0
        while index < len(aligned_first) and ((aligned_first[index] == "-") != (aligned_second[index] == "-")):
            if aligned_first[index] != "-" and length:
                position_first += 1
            if aligned_second[index] != "-" and length:
                position_second += 1
            length += 1
            index += 1
        rows.append({
            "event_type": event_type,
            "reference_position": max(start_first, 1),
            "mobile_position": max(start_second, 1),
            "length": length,
        })
    return rows


def call_indel_blocks(alignment: Mapping[str, str], minimum_length: int = 1) -> list[IndelBlock]:
    if not alignment:
        return []
    lengths = {len(sequence) for sequence in alignment.values()}
    if len(lengths) != 1:
        raise ValueError("All aligned sequences must have equal length")
    names = tuple(sorted(alignment))
    patterns = []
    width = next(iter(lengths))
    for column in range(width):
        absent = tuple(name for name in names if alignment[name][column] in "-.")
        present = tuple(name for name in names if alignment[name][column] not in "-.")
        patterns.append((present, absent))
    blocks = []
    start = 0
    while start < width:
        pattern = patterns[start]
        end = start + 1
        while end < width and patterns[end] == pattern:
            end += 1
        if pattern[0] and pattern[1] and end - start >= minimum_length:
            blocks.append(IndelBlock(start + 1, end, pattern[0], pattern[1], end - start))
        start = end
    return blocks


def alignment_sensitivity(primary: Sequence[IndelBlock], alternate: Sequence[IndelBlock]) -> dict[str, float]:
    first = {(x.start, x.end, x.absent_sequences) for x in primary}
    second = {(x.start, x.end, x.absent_sequences) for x in alternate}
    union = first | second
    return {
        "primary_blocks": len(first),
        "alternate_blocks": len(second),
        "exact_jaccard": len(first & second) / len(union) if union else 1.0,
    }


def binary_transition_probability(rate_gain: float, rate_loss: float, time: float) -> np.ndarray:
    if rate_gain <= 0 or rate_loss <= 0 or time < 0:
        raise ValueError("rates must be positive and time nonnegative")
    total = rate_gain + rate_loss
    decay = math.exp(-total * time)
    p1 = rate_gain / total
    return np.array(
        [[1 - p1 * (1 - decay), p1 * (1 - decay)],
         [(1 - p1) * (1 - decay), p1 + (1 - p1) * decay]], dtype=float
    )


def family_paired_log_odds(transition_events: Sequence[int], control_events: Sequence[int], pseudocount: float = 0.5) -> float:
    a, b = sum(transition_events), len(transition_events) - sum(transition_events)
    c, d = sum(control_events), len(control_events) - sum(control_events)
    return math.log((a + pseudocount) * (d + pseudocount) / ((b + pseudocount) * (c + pseudocount)))


def classify_indel_location(
    minimum_interface_distance: float,
    relative_sasa: float,
    secondary_structure: str,
    terminal: bool = False,
) -> str:
    if terminal:
        return "terminus"
    if minimum_interface_distance <= 0.0:
        return "direct interface"
    if minimum_interface_distance <= 8.0:
        return "interface-adjacent loop"
    if secondary_structure.lower() in {"hinge", "linker"}:
        return secondary_structure.lower()
    if relative_sasa < 0.15:
        return "core"
    return "exposed background"
