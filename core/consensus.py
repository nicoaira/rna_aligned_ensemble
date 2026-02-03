from __future__ import annotations

from collections import Counter
from typing import Dict, Iterable, List, Set, Tuple

from .dotbracket import pairs_as_set, unpaired_positions


def consensus_pairs(structures: Iterable[str], threshold: float) -> List[Tuple[int, int]]:
    structures = list(structures)
    if not structures:
        return []
    total = len(structures)
    counts: Counter[Tuple[int, int]] = Counter()
    for struct in structures:
        counts.update(pairs_as_set(struct))
    min_count = total * (threshold / 100.0)
    pairs = [pair for pair, count in counts.items() if count >= min_count]
    pairs.sort()
    return pairs


def consensus_unpaired(structures: Iterable[str], threshold: float) -> List[int]:
    structures = list(structures)
    if not structures:
        return []
    total = len(structures)
    counts: Counter[int] = Counter()
    for struct in structures:
        counts.update(unpaired_positions(struct))
    min_count = total * (threshold / 100.0)
    positions = [pos for pos, count in counts.items() if count >= min_count]
    positions.sort()
    return positions


def intersect_pairs(structures: Iterable[str]) -> Set[Tuple[int, int]]:
    structures = list(structures)
    if not structures:
        return set()
    pair_sets = [pairs_as_set(s) for s in structures]
    return set.intersection(*pair_sets) if pair_sets else set()


def intersect_unpaired(structures: Iterable[str]) -> Set[int]:
    structures = list(structures)
    if not structures:
        return set()
    sets = [unpaired_positions(s) for s in structures]
    return set.intersection(*sets) if sets else set()
