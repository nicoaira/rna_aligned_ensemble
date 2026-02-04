from __future__ import annotations

import random
from typing import Iterable, List, Optional, Sequence, Set, Tuple

from .types import EditOp


WC_PAIRS = [("A", "U"), ("U", "A"), ("G", "C"), ("C", "G")]


def materialize_insert_bases(ops: List[EditOp], rng: random.Random) -> List[EditOp]:
    for op in ops:
        if op.op == "ins_unpaired" and op.base is None:
            op.base = rng.choice(["A", "C", "G", "U"])
        elif op.op == "ins_pair_inside" and op.pair_bases is None:
            op.pair_bases = rng.choice(WC_PAIRS)
    return ops


def _sample_unique(items: Sequence, k: int, rng: random.Random) -> List:
    if k <= 0:
        return []
    if k >= len(items):
        return list(items)
    return rng.sample(list(items), k)


def build_global_edit_script(
    eligible_pairs_delete: Set[Tuple[int, int]],
    eligible_pairs_insert: Set[Tuple[int, int]],
    eligible_unpaired: Set[int],
    n_pair_delete: int,
    n_pair_insert: int,
    n_unpaired_delete: int,
    n_unpaired_insert: int,
    rng: random.Random,
) -> List[EditOp]:
    ops: List[EditOp] = []

    pairs_del_list = sorted(eligible_pairs_delete)
    pair_del = _sample_unique(
        pairs_del_list, min(n_pair_delete, len(pairs_del_list)), rng
    )
    pair_del_set = set(pair_del)

    pairs_ins_list = [p for p in sorted(eligible_pairs_insert) if p not in pair_del_set]
    pair_ins = _sample_unique(
        pairs_ins_list, min(n_pair_insert, len(pairs_ins_list)), rng
    )

    unpaired_list = sorted(eligible_unpaired)
    unp_del = _sample_unique(unpaired_list, min(n_unpaired_delete, len(unpaired_list)), rng)
    remaining_unpaired = [p for p in unpaired_list if p not in set(unp_del)]
    unp_ins = _sample_unique(remaining_unpaired, min(n_unpaired_insert, len(remaining_unpaired)), rng)

    for left, right in pair_del:
        ops.append(EditOp(op="del_pair", left=left, right=right))
    for left, right in pair_ins:
        ops.append(EditOp(op="ins_pair_inside", left=left, right=right))
    for pos in unp_del:
        ops.append(EditOp(op="del_unpaired", left=pos))
    for pos in unp_ins:
        ops.append(EditOp(op="ins_unpaired", left=pos))

    def _sort_key(op: EditOp) -> tuple:
        priority = {"del_pair": 0, "del_unpaired": 1, "ins_pair_inside": 2, "ins_unpaired": 3}
        return (priority.get(op.op, 9), op.left, op.right if op.right is not None else -1)

    ops.sort(key=_sort_key)
    return ops
