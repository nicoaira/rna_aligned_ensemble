from __future__ import annotations

from typing import Dict, Iterable, List, Set, Tuple


def parse_pairs(structure: str) -> Dict[int, int]:
    stack: List[int] = []
    pair_map: Dict[int, int] = {}
    for idx, ch in enumerate(structure):
        if ch == "(":
            stack.append(idx)
        elif ch == ")":
            if stack:
                left = stack.pop()
                pair_map[left] = idx
                pair_map[idx] = left
    return pair_map


def pairs_as_set(structure: str) -> Set[Tuple[int, int]]:
    pair_map = parse_pairs(structure)
    pairs: Set[Tuple[int, int]] = set()
    for left, right in pair_map.items():
        if left < right:
            pairs.add((left, right))
    return pairs


def unpaired_positions(structure: str) -> Set[int]:
    return {idx for idx, ch in enumerate(structure) if ch == "."}


def has_pairs(structure: str, pairs: Iterable[Tuple[int, int]]) -> bool:
    pair_set = pairs_as_set(structure)
    return all(pair in pair_set for pair in pairs)


def is_dot_bracket(structure: str) -> bool:
    if not structure:
        return False
    valid = set(".()")
    return all(ch in valid for ch in structure)


def stem_blocks(structure: str) -> List[Tuple[int, int]]:
    """Return contiguous stem ranges as (leftmost, rightmost) pairs."""
    pairs = sorted(pairs_as_set(structure))
    blocks: List[Tuple[int, int]] = []
    if not pairs:
        return blocks
    i = 0
    while i < len(pairs):
        left, right = pairs[i]
        start_left = left
        start_right = right
        j = i + 1
        while j < len(pairs) and pairs[j] == (left + (j - i), right - (j - i)):
            j += 1
        end_left = pairs[j - 1][0]
        end_right = pairs[j - 1][1]
        blocks.append((start_left, end_right))
        i = j
    return blocks
