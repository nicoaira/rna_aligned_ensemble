from __future__ import annotations

import random
from typing import Iterable, List, Sequence, Set, Tuple

from .edit_script import WC_PAIRS


def _sample_fraction(mean: float, sd: float, rng: random.Random) -> float:
    if sd <= 0:
        return max(0.0, min(1.0, mean))
    for _ in range(100):
        val = rng.gauss(mean, sd)
        if 0.0 <= val <= 1.0:
            return val
    return max(0.0, min(1.0, mean))


def mutate_conserved_pairs(
    sequence: str,
    conserved_pairs: Sequence[Tuple[int, int]],
    mean: float,
    sd: float,
    rng: random.Random,
) -> str:
    if not conserved_pairs:
        return sequence
    frac = _sample_fraction(mean, sd, rng)
    n_mut = int(round(frac * len(conserved_pairs)))
    n_mut = min(n_mut, len(conserved_pairs))
    if n_mut <= 0:
        return sequence
    pairs = rng.sample(list(conserved_pairs), n_mut)

    seq_list = list(sequence)
    for left, right in pairs:
        current = (seq_list[left], seq_list[right])
        options = [p for p in WC_PAIRS if p != current]
        if not options:
            continue
        new_pair = rng.choice(options)
        seq_list[left] = new_pair[0]
        seq_list[right] = new_pair[1]
    return "".join(seq_list)


def mutate_unpaired_positions(
    sequence: str,
    positions: Sequence[int],
    mean: float,
    sd: float,
    rng: random.Random,
) -> str:
    if not positions:
        return sequence
    frac = _sample_fraction(mean, sd, rng)
    n_mut = int(round(frac * len(positions)))
    n_mut = min(n_mut, len(positions))
    if n_mut <= 0:
        return sequence
    to_mutate = rng.sample(list(positions), n_mut)
    seq_list = list(sequence)
    for idx in to_mutate:
        base = seq_list[idx]
        choices = [b for b in ["A", "C", "G", "U"] if b != base]
        if choices:
            seq_list[idx] = rng.choice(choices)
    return "".join(seq_list)
