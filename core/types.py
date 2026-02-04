from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Tuple


@dataclass(frozen=True)
class SequenceRecord:
    name: str
    sequence: str


@dataclass
class EnsembleEntry:
    structure: str
    energy: Optional[float]
    count: int
    shape: str


@dataclass
class EnsembleGroup:
    group_id: int
    representative_shape: str
    entries: List[EnsembleEntry]
    conserved_pairs: List[Tuple[int, int]]
    total_count: int
    n_unique_shapes: int = 1


@dataclass
class EditOp:
    op: str  # "del_pair", "ins_pair_inside", "del_unpaired", "ins_unpaired"
    left: int
    right: Optional[int] = None
    base: Optional[str] = None
    pair_bases: Optional[Tuple[str, str]] = None


@dataclass
class RepresentativeStructure:
    shape: str
    structure: str
    energy: Optional[float]
    weight: int


@dataclass
class EnsembleResult:
    sequence_name: str
    anchor_sequence_aligned: str
    positive_sequence_aligned: str
    anchor_structures_aligned: List[str]
    positive_structures_aligned: List[str]
    anchor_group_ids: List[int]
    positive_group_ids: List[int]
    positive_source_anchor_ids: List[int]
    cons_mask: str
    column_to_original: List[Optional[int]]
    representatives: List[RepresentativeStructure]
    debug_info: Optional[Dict[str, Any]] = None
