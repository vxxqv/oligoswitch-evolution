"""Global sequence alignment and coordinate matching."""

from __future__ import annotations

import numpy as np


def needleman_wunsch(
    first: str,
    second: str,
    match: int = 2,
    mismatch: int = -1,
    gap: int = -2,
) -> list[tuple[int, int]]:
    rows, columns = len(first) + 1, len(second) + 1
    score = np.zeros((rows, columns), dtype=int)
    trace = np.zeros((rows, columns), dtype=np.int8)
    score[:, 0] = np.arange(rows) * gap
    score[0, :] = np.arange(columns) * gap
    trace[1:, 0] = 1
    trace[0, 1:] = 2
    for i in range(1, rows):
        for j in range(1, columns):
            diagonal = score[i - 1, j - 1] + (match if first[i - 1] == second[j - 1] else mismatch)
            up = score[i - 1, j] + gap
            left = score[i, j - 1] + gap
            candidates = (diagonal, up, left)
            trace[i, j] = int(np.argmax(candidates))
            score[i, j] = candidates[trace[i, j]]
    pairs: list[tuple[int, int]] = []
    i, j = len(first), len(second)
    while i or j:
        direction = trace[i, j]
        if i and j and direction == 0:
            if first[i - 1] == second[j - 1]:
                pairs.append((i - 1, j - 1))
            i -= 1
            j -= 1
        elif i and (j == 0 or direction == 1):
            i -= 1
        else:
            j -= 1
    pairs.reverse()
    return pairs
