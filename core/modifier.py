from __future__ import annotations

from dataclasses import dataclass
import random
from typing import List, Optional, Tuple

from .types import EditOp


@dataclass
class AlignmentPlan:
    """Alignment coordinate system induced by a global edit script.

    `columns` defines the global alignment columns after applying *insertions*.
    - `columns[a] = i` means alignment column `a` corresponds to original index `i` (0-based)
    - `columns[a] = None` means this is an inserted column

    Deletions do not remove columns. They are represented as gaps in the positive.
    """

    columns: List[Optional[int]]
    deleted_original: set[int]
    # For a gapless positive sequence/structure position p, where does it land in the alignment?
    pos_index_to_align: List[int]
    # For each alignment column, which gapless positive index sits there (None for gaps)?
    align_to_pos_index: List[Optional[int]]


def build_alignment_plan(
    original_length: int,
    script: List[EditOp],
) -> Tuple[AlignmentPlan, List[Optional[str]]]:
    """Return an alignment plan and per-column inserted structure chars.

    Inserted structure chars are:
    - '.' for ins_unpaired
    - '(' / ')' for ins_pair_inside (left/right insertions)
    - None for original columns
    """
    deleted_original: set[int] = set()
    for op in script:
        if op.op == "del_unpaired":
            deleted_original.add(op.left)
        elif op.op == "del_pair" and op.right is not None:
            deleted_original.add(op.left)
            deleted_original.add(op.right)

    cols: List[Optional[int]] = list(range(original_length))
    ins_struct: List[Optional[str]] = [None] * original_length

    def _orig_to_pos() -> dict[int, int]:
        return {orig: idx for idx, orig in enumerate(cols) if orig is not None}

    for op in script:
        if op.op == "ins_unpaired":
            pos = _orig_to_pos().get(op.left)
            if pos is None:
                continue
            cols.insert(pos, None)
            ins_struct.insert(pos, ".")
        elif op.op == "ins_pair_inside":
            if op.right is None:
                continue
            pos_map = _orig_to_pos()
            left_pos = pos_map.get(op.left)
            right_pos = pos_map.get(op.right)
            if left_pos is None or right_pos is None:
                continue
            cols.insert(left_pos + 1, None)
            ins_struct.insert(left_pos + 1, "(")
            pos_map = _orig_to_pos()
            right_pos = pos_map.get(op.right)
            if right_pos is None:
                continue
            cols.insert(right_pos, None)
            ins_struct.insert(right_pos, ")")

    align_to_pos: List[Optional[int]] = [None] * len(cols)
    pos_to_align: List[int] = []
    p = 0
    for a, orig in enumerate(cols):
        if orig is not None and orig in deleted_original:
            continue
        # Not a deleted original column; it has a positive character.
        align_to_pos[a] = p
        pos_to_align.append(a)
        p += 1

    plan = AlignmentPlan(
        columns=cols,
        deleted_original=deleted_original,
        pos_index_to_align=pos_to_align,
        align_to_pos_index=align_to_pos,
    )
    return plan, ins_struct


def build_aligned_sequences(
    original_sequence: str,
    script: List[EditOp],
    plan: AlignmentPlan,
    rng: random.Random,
) -> Tuple[str, str, str]:
    """Return (anchor_aligned, pos_aligned_pre_mutation, pos_ungapped_pre_mutation)."""
    # Resolve insertion bases (materialize_insert_bases should normally do this).

    def _orig_to_pos(current_cols: List[Optional[int]]) -> dict[int, int]:
        return {orig: idx for idx, orig in enumerate(current_cols) if orig is not None}

    # Build per-column insertion bases by replaying insertion ops on a local column list.
    current_cols: List[Optional[int]] = list(range(len(original_sequence)))
    base_map: List[Optional[str]] = [None] * len(current_cols)
    for op in script:
        if op.op == "ins_unpaired":
            pos = _orig_to_pos(current_cols).get(op.left)
            if pos is None:
                continue
            base = op.base or rng.choice(["A", "C", "G", "U"])
            current_cols.insert(pos, None)
            base_map.insert(pos, base)
        elif op.op == "ins_pair_inside":
            if op.right is None:
                continue
            pair = op.pair_bases or ("G", "C")
            pos_map = _orig_to_pos(current_cols)
            left_pos = pos_map.get(op.left)
            right_pos = pos_map.get(op.right)
            if left_pos is None or right_pos is None:
                continue
            current_cols.insert(left_pos + 1, None)
            base_map.insert(left_pos + 1, pair[0])
            pos_map = _orig_to_pos(current_cols)
            right_pos = pos_map.get(op.right)
            if right_pos is None:
                continue
            current_cols.insert(right_pos, None)
            base_map.insert(right_pos, pair[1])

    if len(current_cols) != len(plan.columns):
        raise RuntimeError("Internal error: alignment plan and base plan disagree.")

    anchor_aligned = "".join(
        "-" if orig is None else original_sequence[orig] for orig in plan.columns
    )
    pos_aligned_chars: List[str] = []
    for a, orig in enumerate(plan.columns):
        if orig is None:
            pos_aligned_chars.append(base_map[a] or rng.choice(["A", "C", "G", "U"]))
        elif orig in plan.deleted_original:
            pos_aligned_chars.append("-")
        else:
            pos_aligned_chars.append(original_sequence[orig])
    pos_aligned = "".join(pos_aligned_chars)
    pos_ungapped = "".join(ch for ch in pos_aligned if ch != "-")
    return anchor_aligned, pos_aligned, pos_ungapped


def align_structure_anchor(structure: str, plan: AlignmentPlan) -> str:
    return "".join("-" if orig is None else structure[orig] for orig in plan.columns)


def align_structure_positive(
    anchor_structure: str,
    plan: AlignmentPlan,
    ins_struct: List[Optional[str]],
) -> str:
    chars: List[str] = []
    for a, orig in enumerate(plan.columns):
        if orig is None:
            chars.append(ins_struct[a] or ".")
        elif orig in plan.deleted_original:
            chars.append("-")
        else:
            chars.append(anchor_structure[orig])
    return "".join(chars)


def ungap(aligned: str) -> str:
    return aligned.replace("-", "")
