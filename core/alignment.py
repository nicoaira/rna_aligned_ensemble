from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Optional, Tuple


def build_conservation_mask(column_to_original: List[Optional[int]]) -> str:
    """Legacy helper: 1 if the column maps to an original position, 0 if inserted."""
    return "".join("1" if col is not None else "0" for col in column_to_original)


def write_stockholm(
    path: Path,
    sequences: List[str],
    structures: List[str],
    ids: List[str],
    cons_mask: str,
) -> None:
    if not (len(sequences) == len(structures) == len(ids)):
        raise ValueError("sequences/structures/ids must have the same length")
    aln_len = len(cons_mask)
    for i, (seq, struct) in enumerate(zip(sequences, structures)):
        if len(seq) != aln_len or len(struct) != aln_len:
            raise ValueError(
                f"Alignment length mismatch at row {i}: seq={len(seq)} struct={len(struct)} cons={aln_len}"
            )
    with path.open("w", encoding="utf-8") as handle:
        handle.write("# STOCKHOLM 1.0\n")
        for seq_id, seq, struct in zip(ids, sequences, structures):
            handle.write(f"{seq_id}\t{seq}\n")
            handle.write(f"#=GR {seq_id} SS {struct}\n")
        # Per-column mask for the induced anchor<->positive alignment:
        # - ALIMASK: 1 = column maps to an original position present in both; 0 = insertion/deletion column
        # - RF: Stockholm "reference annotation" (x = reference column, . = non-reference)
        rf = "".join("x" if ch == "1" else "." for ch in cons_mask)
        handle.write(f"#=GC ALIMASK {cons_mask}\n")
        handle.write(f"#=GC RF {rf}\n")
        handle.write("//\n")


def build_mapping(
    sequences: List[str],
    structures: List[str],
    ids: List[str],
    cons_mask: str,
    column_to_original: List[Optional[int]],
) -> Dict[str, Dict]:
    if not (len(sequences) == len(structures) == len(ids)):
        raise ValueError("sequences/structures/ids must have the same length")
    aln_len = len(cons_mask)
    if len(column_to_original) != aln_len:
        raise ValueError("column_to_original length must match cons_mask length")
    mapping: Dict[str, Dict] = {}
    for seq_id, seq, struct in zip(ids, sequences, structures):
        if len(seq) != aln_len or len(struct) != aln_len:
            raise ValueError(f"Alignment length mismatch for {seq_id}")
        categories = {
            "5-paired": {},
            "3-paired": {},
            "unpaired": {},
            "unaligned-5-paired": {},
            "unaligned-3-paired": {},
            "unaligned-unpaired": {},
        }
        seq_pos = 0
        for col_idx, (base, struct_char) in enumerate(zip(seq, struct), start=1):
            if base != "-":
                seq_pos += 1
            if base == "-":
                continue
            is_cons = cons_mask[col_idx - 1] == "1"
            if struct_char == "(":
                key = "5-paired" if is_cons else "unaligned-5-paired"
            elif struct_char == ")":
                key = "3-paired" if is_cons else "unaligned-3-paired"
            else:
                key = "unpaired" if is_cons else "unaligned-unpaired"
            categories[key][str(col_idx)] = seq_pos
        mapping[seq_id] = categories

    return {
        "column_to_original": [
            (col + 1) if col is not None else None for col in column_to_original
        ],
        "cons_mask": cons_mask,
        "sequences": mapping,
    }


def write_mapping_json(
    path: Path,
    sequences: List[str],
    structures: List[str],
    ids: List[str],
    cons_mask: str,
    column_to_original: List[Optional[int]],
) -> None:
    data = build_mapping(sequences, structures, ids, cons_mask, column_to_original)
    with path.open("w", encoding="utf-8") as handle:
        json.dump(data, handle, indent=2)
