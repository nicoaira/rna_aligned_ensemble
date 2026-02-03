from __future__ import annotations

from typing import Callable, Optional

from .dotbracket import parse_pairs

try:  # Optional ViennaRNA python bindings
    import RNA  # type: ignore
except ModuleNotFoundError:  # pragma: no cover
    RNA = None


def _fallback_shape(structure: str) -> str:
    """Approximate Level-5 abstract shape by collapsing stems and removing dots."""
    pair_map = parse_pairs(structure)
    if not pair_map:
        return ""

    # Identify stem blocks by contiguous base-pairs.
    pairs = sorted((i, j) for i, j in pair_map.items() if i < j)
    stem_lefts = set()
    stem_rights = set()
    idx = 0
    while idx < len(pairs):
        left, right = pairs[idx]
        stem_lefts.add(left)
        stem_rights.add(right)
        j = idx + 1
        while j < len(pairs) and pairs[j] == (left + (j - idx), right - (j - idx)):
            j += 1
        idx = j

    shape_chars = []
    for pos in range(len(structure)):
        if pos in stem_lefts:
            shape_chars.append("(")
        if pos in stem_rights:
            shape_chars.append(")")
    return "".join(shape_chars)


def abstract_shape(structure: str, level: int = 5, method: str = "auto") -> str:
    if method not in {"auto", "vienna", "fallback"}:
        raise ValueError(f"Unknown shape method: {method}")

    if method in {"auto", "vienna"} and RNA is not None:
        try:
            # ViennaRNA exposes abstract_shapes(structure, level)
            shape = RNA.abstract_shapes(structure, level)
            if isinstance(shape, (list, tuple)):
                return shape[-1] if shape else ""
            return str(shape)
        except Exception:
            if method == "vienna":
                raise

    return _fallback_shape(structure)
