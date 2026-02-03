"""
Alignment dataset generator: simulates evolution from an ancestral sequence
over a binary tree, applying substitutions and indels while conserving a
fraction of base pairs at each node, and outputs an alignment of leaf sequences.
"""

import copy
import logging
import random
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import dataclass
from typing import Dict, List, Tuple, Optional, Callable

from tqdm import tqdm

from .models import (
    AlignmentLeaf,
    AlignmentResult,
    BulgeGraph,
)
from .rna_generator import RnaGenerator, BulgeGraphParser
from .modification_engine import ModificationEngine, NodeType, SampledModifications

logger = logging.getLogger(__name__)


def _pair_map_from_structure(structure: str) -> Dict[int, int]:
    """Build a 0-based index map from base-paired positions to their partners."""
    stack = []
    pair_map: Dict[int, int] = {}
    for i, ch in enumerate(structure):
        if ch == '(':
            stack.append(i)
        elif ch == ')':
            if stack:
                j = stack.pop()
                pair_map[i] = j
                pair_map[j] = i
    return pair_map


def _group_pairs_by_stem(structure: str, pair_map: Dict[int, int]) -> Tuple[List[List[Tuple[int, int]]], Dict[Tuple[int, int], Tuple[int, int]]]:
    """Group base pairs into contiguous stems and build a lookup index."""
    visited: set[Tuple[int, int]] = set()
    stems: List[List[Tuple[int, int]]] = []

    for i, ch in enumerate(structure):
        if ch != '(':  # only consider left brackets to avoid duplicates
            continue
        partner = pair_map.get(i)
        if partner is None or partner <= i:
            continue
        pair = (i, partner)
        if pair in visited:
            continue

        stem_pairs: List[Tuple[int, int]] = []
        left = i
        right = partner
        while True:
            current = (left, right)
            stem_pairs.append(current)
            visited.add(current)

            next_left = left + 1
            next_right = right - 1
            if (
                next_left < next_right
                and structure[next_left] == '('
                and structure[next_right] == ')'
                and pair_map.get(next_left) == next_right
                and (next_left, next_right) not in visited
            ):
                left = next_left
                right = next_right
                continue
            break

        stems.append(stem_pairs)

    pair_lookup: Dict[Tuple[int, int], Tuple[int, int]] = {}
    for stem_idx, stem_pairs in enumerate(stems):
        for pair_idx, pair in enumerate(stem_pairs):
            pair_lookup[pair] = (stem_idx, pair_idx)

    return stems, pair_lookup


def _expand_helical_block(pair: Tuple[int, int], stems: List[List[Tuple[int, int]]],
                          pair_lookup: Dict[Tuple[int, int], Tuple[int, int]],
                          min_block_size: int) -> List[Tuple[int, int]]:
    """Return contiguous stem pairs surrounding the selected pair."""
    if min_block_size <= 1:
        return [pair]

    lookup = pair_lookup.get(pair)
    if lookup is None:
        return [pair]

    stem_idx, pair_idx = lookup
    stem_pairs = stems[stem_idx]
    stem_len = len(stem_pairs)
    if stem_len <= 1:
        return [pair]

    target_len = min(max(1, min_block_size), stem_len)
    if target_len <= 1:
        return [pair]

    half = target_len // 2
    start = pair_idx - half
    if start < 0:
        start = 0
    max_start = stem_len - target_len
    if start > max_start:
        start = max_start

    return stem_pairs[start:start + target_len]


def _random_base_except(current: str) -> str:
    bases = ['A', 'C', 'G', 'U']
    choices = [b for b in bases if b != current]
    return random.choice(choices) if choices else current


def _complement(base: str) -> str:
    comp = {'A': 'U', 'U': 'A', 'G': 'C', 'C': 'G'}
    return comp.get(base, base)


@dataclass
class _EvolutionNode:
    path: str
    sequence: str
    structure: str
    bulge_graph: BulgeGraph
    col_map: List[int]            # maps local sequence indices -> global column IDs


class AlignmentMutationEngine(ModificationEngine):
    """Extension of ModificationEngine that emits alignment-aware events and
    avoids deleting conserved stem pairs when requested.
    """

    def __init__(self, args):
        super().__init__(args)
        self.event_callback: Optional[Callable[[Dict], None]] = None
        self._conserved_pairs: Optional[set[int]] = None  # 0-based indices in sequence (legacy)
        self._is_conserved_index: Optional[Callable[[int], bool]] = None
        self._is_protected_index: Optional[Callable[[int], bool]] = None

    def set_event_callback(self, cb: Optional[Callable[[Dict], None]]):
        self.event_callback = cb

    def set_conserved_pairs(self, conserved_zero_based: Optional[set[int]]):
        self._conserved_pairs = conserved_zero_based or set()

    def set_is_conserved_index(self, func: Optional[Callable[[int], bool]]):
        """Provide a callback to check if a current index maps to a conserved column.
        This stays correct across index shifts during indel events.
        """
        self._is_conserved_index = func

    def set_is_protected_index(self, func: Optional[Callable[[int], bool]]):
        """Callback to block deletions for indices inside protected spans."""
        self._is_protected_index = func

    def _is_conserved_column(self, idx: int) -> bool:
        if idx < 0:
            return False
        if self._is_conserved_index and self._is_conserved_index(idx):
            return True
        return self._conserved_pairs is not None and (idx in self._conserved_pairs)

    def _insertion_splits_conserved(self, gap_index: int, seq_len: int) -> bool:
        if gap_index <= 0 or gap_index >= seq_len:
            return False
        left_idx = gap_index - 1
        right_idx = gap_index
        return self._is_conserved_column(left_idx) and self._is_conserved_column(right_idx)

    def _emit(self, event: Dict):
        if self.event_callback:
            try:
                self.event_callback(event)
            except Exception as e:
                logger.debug(f"Event callback error ignored: {e}")

    # Override stem/loop ops to emit events and (for stems) avoid conserved deletions
    def _insert_stem_pair(self, sequence: str, structure: str, node_name: str,
                          coords: List[int], bulge_graph: BulgeGraph) -> Tuple[str, str]:
        if len(coords) < 2:
            return sequence, structure

        sorted_coords = sorted(coords)
        n = len(sorted_coords)
        left_half = sorted_coords[: n // 2]
        right_half = sorted_coords[n // 2 :]

        left_insert_options = []
        for i in range(len(left_half)):
            if i == 0:
                left_insert_options.append(left_half[i] - 1)
            left_insert_options.append(left_half[i])
        random.shuffle(left_insert_options)
        seq_len = len(sequence)
        chosen_pair: Optional[Tuple[int, int]] = None
        for left_pos in left_insert_options:
            if not (0 <= left_pos <= seq_len):
                continue

            left_gap_index = 0
            for i, pos in enumerate(left_half):
                if left_pos <= pos:
                    left_gap_index = i
                    break
            else:
                left_gap_index = len(left_half)

            if left_gap_index == 0:
                right_pos = right_half[-1]
            elif left_gap_index == len(left_half):
                right_pos = right_half[0] - 1
            else:
                right_mirror_index = len(right_half) - left_gap_index
                right_pos = right_half[right_mirror_index - 1] if right_mirror_index > 0 else right_half[0] - 1

            if not (0 <= right_pos <= seq_len):
                continue
            if self._insertion_splits_conserved(left_pos, seq_len):
                continue
            if self._insertion_splits_conserved(right_pos, seq_len):
                continue

            chosen_pair = (left_pos, right_pos)
            break

        if chosen_pair is None:
            return sequence, structure

        left_pos, right_pos = chosen_pair

        complement_pairs = [('A', 'U'), ('U', 'A'), ('G', 'C'), ('C', 'G')]
        base_left, base_right = random.choice(complement_pairs)

        # Emit event before mutating
        self._emit({
            'type': 'insert_stem_pair',
            'node': node_name,
            'left_pos': left_pos,
            'right_pos': right_pos,
        })

        # Apply insertion, respecting index order
        if left_pos < right_pos:
            sequence = sequence[:right_pos] + base_right + sequence[right_pos:]
            structure = structure[:right_pos] + ')' + structure[right_pos:]
            sequence = sequence[:left_pos] + base_left + sequence[left_pos:]
            structure = structure[:left_pos] + '(' + structure[left_pos:]
        else:
            sequence = sequence[:left_pos] + base_left + sequence[left_pos:]
            structure = structure[:left_pos] + '(' + structure[left_pos:]
            sequence = sequence[:right_pos] + base_right + sequence[right_pos:]
            structure = structure[:right_pos] + ')' + structure[right_pos:]

        from .bulge_graph_updater import BulgeGraphUpdater
        BulgeGraphUpdater.insert_stem_pair(bulge_graph, node_name, left_pos, right_pos)
        return sequence, structure

    def _delete_stem_pair(self, sequence: str, structure: str, node_name: str,
                          coords: List[int], bulge_graph: BulgeGraph) -> Tuple[str, str]:
        if len(coords) < 4:
            return sequence, structure

        sorted_coords = sorted(coords)
        n = len(sorted_coords)
        left_half = sorted_coords[: n // 2]
        right_half = sorted_coords[n // 2 :]

        # Build list of deletable left indices avoiding conserved pairs when configured
        candidates: List[int] = []
        for idx in range(len(left_half)):
            left_pos_1b = left_half[idx]
            right_pos_1b = right_half[len(right_half) - 1 - idx]
            left0 = left_pos_1b - 1
            right0 = right_pos_1b - 1
            cons_hit_dynamic = self._is_conserved_index and (self._is_conserved_index(left0) or self._is_conserved_index(right0))
            cons_hit_static = self._conserved_pairs and (left0 in self._conserved_pairs or right0 in self._conserved_pairs)
            protected = self._is_protected_index and (self._is_protected_index(left0) or self._is_protected_index(right0))
            if cons_hit_dynamic or cons_hit_static or protected:
                continue
            candidates.append(idx)

        if not candidates:
            # No allowed deletion; do nothing
            return sequence, structure

        left_delete_idx = random.choice(candidates)
        left_pos = left_half[left_delete_idx] - 1
        right_delete_idx = len(right_half) - 1 - left_delete_idx
        right_pos = right_half[right_delete_idx] - 1

        # Emit event before mutating
        self._emit({
            'type': 'delete_stem_pair',
            'node': node_name,
            'left_pos': left_pos,
            'right_pos': right_pos,
        })

        if right_pos < len(sequence) and left_pos < len(sequence) and right_pos > left_pos:
            sequence = sequence[:right_pos] + sequence[right_pos+1:]
            structure = structure[:right_pos] + structure[right_pos+1:]
            sequence = sequence[:left_pos] + sequence[left_pos+1:]
            structure = structure[:left_pos] + structure[left_pos+1:]
        elif left_pos < len(sequence) and right_pos < len(sequence) and left_pos > right_pos:
            sequence = sequence[:left_pos] + sequence[left_pos+1:]
            structure = structure[:left_pos] + structure[left_pos+1:]
            sequence = sequence[:right_pos] + sequence[right_pos+1:]
            structure = structure[:right_pos] + structure[right_pos+1:]

        from .bulge_graph_updater import BulgeGraphUpdater
        BulgeGraphUpdater.delete_stem_pair(bulge_graph, node_name, left_pos, right_pos)
        return sequence, structure

    def _insert_loop_base(self, sequence: str, structure: str, node_name: str,
                          coords: List[int], bulge_graph: BulgeGraph) -> Tuple[str, str]:
        if not coords:
            return sequence, structure
        seq_len = len(sequence)
        candidates = []
        for coord in coords:
            pos_candidate = coord - 1
            if self._insertion_splits_conserved(pos_candidate, seq_len):
                continue
            candidates.append(pos_candidate)

        if not candidates:
            return sequence, structure

        pos = random.choice(candidates)
        base = random.choice(['A', 'C', 'G', 'U'])
        # Emit event
        self._emit({'type': 'insert_loop_base', 'node': node_name, 'pos': pos})
        sequence = sequence[:pos] + base + sequence[pos:]
        structure = structure[:pos] + '.' + structure[pos:]
        from .bulge_graph_updater import BulgeGraphUpdater
        BulgeGraphUpdater.insert_loop_base(bulge_graph, node_name, pos)
        return sequence, structure

    def _delete_loop_base(self, sequence: str, structure: str, node_name: str,
                          coords: List[int], node_type: NodeType, min_size: int, bulge_graph: BulgeGraph) -> Tuple[str, str]:
        if not coords:
            return sequence, structure

        # Size validations same as base class
        if node_type == NodeType.INTERNAL and len(coords) >= 4:
            side1_size = coords[1] - coords[0] + 1
            side2_size = coords[3] - coords[2] + 1
            if min(side1_size, side2_size) <= min_size:
                return sequence, structure
        else:
            if len(coords) >= 2:
                current_size = coords[1] - coords[0] + 1
                if current_size <= min_size:
                    return sequence, structure

        # Choose a deletable position that is not conserved
        def _is_cons(i: int) -> bool:
            if self._is_conserved_index and self._is_conserved_index(i):
                return True
            if self._is_protected_index and self._is_protected_index(i):
                return True
            return self._conserved_pairs is not None and (i in self._conserved_pairs)

        candidates = [c - 1 for c in coords if not _is_cons(c - 1)]
        if not candidates:
            return sequence, structure
        pos = random.choice(candidates)
        # Emit event
        self._emit({'type': 'delete_loop_base', 'node': node_name, 'pos': pos})
        if pos < len(sequence):
            sequence = sequence[:pos] + sequence[pos+1:]
            structure = structure[:pos] + structure[pos+1:]
            from .bulge_graph_updater import BulgeGraphUpdater
            BulgeGraphUpdater.delete_loop_base(bulge_graph, node_name, pos)
        return sequence, structure


class AlignmentDatasetGenerator:
    """Generates multiple alignments according to the requested parameters."""

    def __init__(self, args):
        self.args = args
        self.rna_generator = RnaGenerator()
        self.bulge_parser = BulgeGraphParser()

    def _deepcopy_graph(self, bg: BulgeGraph) -> BulgeGraph:
        return BulgeGraph(elements={
            name: type(node)(positions=list(node.positions), start=node.start, end=node.end)
            for name, node in bg.elements.items()
        })

    def _choose_length(self) -> int:
        return self.rna_generator.choose_sequence_length(
            self.args.seq_len_distribution,
            self.args.seq_min_len,
            self.args.seq_max_len,
            self.args.seq_len_mean,
            self.args.seq_len_sd,
        )

    def _init_root(self) -> _EvolutionNode:
        length = self._choose_length()
        sequence = self.rna_generator.generate_random_sequence(length)
        structure = self.rna_generator.fold_rna(sequence)
        bulge = self.bulge_parser.parse_structure(structure)
        col_map = list(range(length))
        return _EvolutionNode(path="", sequence=sequence, structure=structure, bulge_graph=bulge, col_map=col_map)

    def _select_conserved_pairs_with_pairs(self, structure: str) -> tuple[set[int], List[tuple[int, int]]]:
        """Select conserved sites (paired and unpaired) as a fraction of total length.

        - Computes target sites = round(f_conserved_sites * len(structure)).
        - Samples both base-paired columns (taken as intact pairs) and unpaired
          columns so that loop/dot positions can be conserved as well.
        - Only considers pairs with separation >= 3 (RNAfold min hairpin loop).
        """
        n = len(structure)
        if n == 0:
            return set(), []

        target_sites = max(0, int(round(self.args.f_conserved_sites * n)))
        if target_sites == 0:
            return set(), []

        pair_map = _pair_map_from_structure(structure)
        stems, pair_lookup = _group_pairs_by_stem(structure, pair_map)
        min_block_size = 3 if getattr(self.args, "conserve_helices", False) else 1

        # Unique pairs (i<j)
        uniq_pairs: List[tuple[int, int]] = []
        seen = set()
        for i, j in pair_map.items():
            if i < j and (i, j) not in seen and (j, i) not in seen:
                seen.add((i, j))
                uniq_pairs.append((i, j))
        # Respect minimum hairpin loop size
        uniq_pairs = [(i, j) for (i, j) in uniq_pairs if (j - i - 1) >= 3]
        random.shuffle(uniq_pairs)

        # Candidate unpaired indices (dots)
        single_indices: List[int] = [idx for idx, ch in enumerate(structure) if ch == '.']
        random.shuffle(single_indices)

        chosen_cols: set[int] = set()
        chosen_pairs: List[tuple[int, int]] = []
        chosen_pair_set: set[tuple[int, int]] = set()

        pair_idx = 0
        single_idx = 0

        while len(chosen_cols) < target_sites:
            while pair_idx < len(uniq_pairs) and uniq_pairs[pair_idx] in chosen_pair_set:
                pair_idx += 1
            remaining_pairs = len(uniq_pairs) - pair_idx
            remaining_singles = len(single_indices) - single_idx
            if remaining_pairs <= 0 and remaining_singles <= 0:
                break

            remaining_needed = target_sites - len(chosen_cols)
            if remaining_needed == 1 and remaining_singles > 0:
                idx = single_indices[single_idx]
                single_idx += 1
                chosen_cols.add(idx)
                continue

            options: List[tuple[str, int]] = []
            if remaining_singles > 0:
                options.append(("single", remaining_singles))
            if remaining_pairs > 0:
                # Weight pairs by two positions per pair
                options.append(("pair", remaining_pairs * 2))

            if not options:
                break

            labels = [label for label, _ in options]
            weights = [weight for _, weight in options]
            choice = random.choices(labels, weights=weights, k=1)[0]

            if choice == "single":
                idx = single_indices[single_idx]
                single_idx += 1
                chosen_cols.add(idx)
            else:
                if remaining_pairs <= 0:
                    continue
                i, j = uniq_pairs[pair_idx]
                pair_idx += 1
                block = _expand_helical_block((i, j), stems, pair_lookup, min_block_size)
                for left, right in block:
                    key = (left, right)
                    if key in chosen_pair_set:
                        continue
                    chosen_pair_set.add(key)
                    chosen_pairs.append(key)
                    chosen_cols.add(left)
                    chosen_cols.add(right)

        return chosen_cols, chosen_pairs

    def _apply_substitutions(self, sequence: str, structure: str, conserved_pairs: set[int], pair_override: Optional[Dict[int, int]] = None) -> str:
        if not sequence:
            return sequence
        n = len(sequence)
        n_subs = max(0, int(round(n * self.args.f_substitution_rate)))
        if n_subs == 0:
            return sequence
        pair_map = pair_override if pair_override is not None else _pair_map_from_structure(structure)
        indices = list(range(n))
        random.shuffle(indices)
        taken = set()
        seq_list = list(sequence)
        for idx in indices:
            if len(taken) >= n_subs:
                break
            if idx in taken:
                continue
            base = seq_list[idx]
            if idx in conserved_pairs and idx in pair_map:
                partner = pair_map[idx]
                if partner in taken:
                    continue
                # mutate idx and set partner to complement
                new_base = _random_base_except(base)
                seq_list[idx] = new_base
                seq_list[partner] = _complement(new_base)
                taken.add(idx)
                taken.add(partner)
            else:
                seq_list[idx] = _random_base_except(base)
                taken.add(idx)
        return ''.join(seq_list)

    def _event_cb_builder(self, node: _EvolutionNode, column_order: List[int], next_col_id_ref: List[int]):
        # next_col_id_ref is a single-item list used as a mutable integer holder
        def cb(event: Dict):
            etype = event.get('type')
            if etype == 'insert_loop_base':
                pos = event['pos']
                # insert new global column id into column_order after the left neighbor of this pos
                new_id = next_col_id_ref[0]
                next_col_id_ref[0] += 1
                # compute global insert index
                if pos > 0:
                    left_col = node.col_map[pos - 1]
                    gi = column_order.index(left_col) + 1
                else:
                    gi = 0
                column_order.insert(gi, new_id)
                # update node's col_map
                node.col_map.insert(pos, new_id)
            elif etype == 'delete_loop_base':
                pos = event['pos']
                if 0 <= pos < len(node.col_map):
                    node.col_map.pop(pos)
            elif etype == 'insert_stem_pair':
                left_pos = event['left_pos']
                right_pos = event['right_pos']
                # Insert two new columns using left and right positions independently
                # Right insertion first in global order update analogous to sequence mutation order
                # Right
                new_r = next_col_id_ref[0]
                next_col_id_ref[0] += 1
                if right_pos > 0:
                    left_neighbor = node.col_map[right_pos - 1]
                    gi = column_order.index(left_neighbor) + 1
                else:
                    gi = 0
                column_order.insert(gi, new_r)
                node.col_map.insert(right_pos, new_r)
                # Adjust left_pos if right_pos <= left_pos due to insert
                adj_left_pos = left_pos if left_pos < right_pos else left_pos + 1
                new_l = next_col_id_ref[0]
                next_col_id_ref[0] += 1
                if adj_left_pos > 0:
                    left_neighbor = node.col_map[adj_left_pos - 1]
                    gi2 = column_order.index(left_neighbor) + 1
                else:
                    gi2 = 0
                column_order.insert(gi2, new_l)
                node.col_map.insert(adj_left_pos, new_l)
            elif etype == 'delete_stem_pair':
                left_pos = event['left_pos']
                right_pos = event['right_pos']
                # Delete higher index first from col_map
                first = max(left_pos, right_pos)
                second = min(left_pos, right_pos)
                if 0 <= first < len(node.col_map):
                    node.col_map.pop(first)
                if 0 <= second < len(node.col_map):
                    node.col_map.pop(second)
        return cb

    def _sample_mods(self, engine: ModificationEngine, bulge_graph: BulgeGraph) -> SampledModifications:
        sampled = engine.sample_modifications(bulge_graph)
        if self.args.mod_normalization:
            # Scale counts by sequence length relative to normalization_len
            # Use bulge_graph total nucleotide length approximation via sum of node positions
            # Fallback to sequence length derived from any element count
            # We will simply approximate by using sum of all element lengths in mapping or len of any structure string
            # since we do not have the sequence here, leave as: factor computed later per node length
            pass
        return sampled

    def _mutate_child(self, parent: _EvolutionNode, child_path: str, column_order: List[int], next_col_id_ref: List[int], root_conserved_cols: set[int], root_conserved_pair_list: List[tuple[int, int]] | None = None) -> _EvolutionNode:
        # Copy parent state
        seq = parent.sequence
        struct = parent.structure
        bg = self._deepcopy_graph(parent.bulge_graph)
        node = _EvolutionNode(path=child_path, sequence=seq, structure=struct, bulge_graph=bg, col_map=list(parent.col_map))

        # Indels using alignment-aware engine
        engine = AlignmentMutationEngine(self.args)
        # Dynamic index->conserved mapping that stays valid during indels
        engine.set_is_conserved_index(lambda i: (0 <= i < len(node.col_map) and node.col_map[i] in root_conserved_cols))
        # Protect any index whose column id falls within any conserved pair span (inclusive)
        protected_spans: List[tuple[int, int]] = []
        paired_root_cols: set[int] = set()
        if root_conserved_pair_list:
            for col_a, col_b in root_conserved_pair_list:
                a, b = (col_a, col_b) if col_a <= col_b else (col_b, col_a)
                protected_spans.append((a, b))
                paired_root_cols.add(col_a)
                paired_root_cols.add(col_b)
        engine.set_is_protected_index(lambda i: (
            0 <= i < len(node.col_map) and any(lo <= node.col_map[i] <= hi for (lo, hi) in protected_spans)
        ))
        engine.set_event_callback(self._event_cb_builder(node, column_order, next_col_id_ref))

        sampled = self._sample_mods(engine, node.bulge_graph)
        # Apply length-based normalization if requested
        if self.args.mod_normalization:
            factor = max(1.0, len(node.sequence) / self.args.normalization_len)
            sampled = SampledModifications(
                n_stem_indels=int(sampled.n_stem_indels * factor),
                n_hloop_indels=int(sampled.n_hloop_indels * factor),
                n_iloop_indels=int(sampled.n_iloop_indels * factor),
                n_bulge_indels=int(sampled.n_bulge_indels * factor),
                n_mloop_indels=int(sampled.n_mloop_indels * factor),
            )

        # Apply stem modifications
        for _ in range(sampled.n_stem_indels):
            node.sequence, node.structure = engine._modify_stems(node.sequence, node.structure, node.bulge_graph)

        # Apply loop modifications
        for _ in range(sampled.n_hloop_indels):
            node.sequence, node.structure = engine._modify_loops(node.sequence, node.structure, node.bulge_graph, NodeType.HAIRPIN)
        for _ in range(sampled.n_iloop_indels):
            node.sequence, node.structure = engine._modify_loops(node.sequence, node.structure, node.bulge_graph, NodeType.INTERNAL)
        for _ in range(sampled.n_bulge_indels):
            node.sequence, node.structure = engine._modify_loops(node.sequence, node.structure, node.bulge_graph, NodeType.BULGE)
        for _ in range(sampled.n_mloop_indels):
            node.sequence, node.structure = engine._modify_loops(node.sequence, node.structure, node.bulge_graph, NodeType.MULTI)

        # Substitutions with compensatory logic on conserved stems (recompute indices after indels)
        conserved_indices_now: set[int] = set()
        col_to_idx = {col_id: idx for idx, col_id in enumerate(node.col_map)}
        for idx, col_id in enumerate(node.col_map):
            if col_id in root_conserved_cols:
                conserved_indices_now.add(idx)
        # Build current pair mapping from root conserved pair list
        pair_override: Dict[int, int] = {}
        if root_conserved_pair_list:
            for col_a, col_b in root_conserved_pair_list:
                ia = col_to_idx.get(col_a)
                ib = col_to_idx.get(col_b)
                if ia is not None and ib is not None:
                    pair_override[ia] = ib
                    pair_override[ib] = ia
        node.sequence = self._apply_substitutions(node.sequence, node.structure, conserved_indices_now, pair_override=pair_override)
        # Enforce complementarity for all conserved pairs present before folding
        if pair_override:
            seq_list = list(node.sequence)
            visited = set()
            for a, b in list(pair_override.items()):
                if a in visited or b in visited:
                    continue
                if 0 <= a < len(seq_list) and 0 <= b < len(seq_list):
                    base_a = seq_list[a]
                    seq_list[b] = _complement(base_a)
                    visited.add(a); visited.add(b)
            node.sequence = ''.join(seq_list)

        # Re-fold to get updated structure for downstream nodes, enforcing conserved pairs via constraints
        constraints_pairs: List[tuple[int, int]] = []
        constraints_unpaired: List[int] = []
        # Map root column id pairs to current indices in this node
        col_to_idx = {col_id: idx for idx, col_id in enumerate(node.col_map)}
        if root_conserved_pair_list:
            for col_a, col_b in root_conserved_pair_list:
                ia = col_to_idx.get(col_a)
                ib = col_to_idx.get(col_b)
                if ia is not None and ib is not None and 0 <= ia < len(node.sequence) and 0 <= ib < len(node.sequence):
                    constraints_pairs.append((ia, ib))
        conserved_single_cols = [col for col in root_conserved_cols if col not in paired_root_cols]
        for col in conserved_single_cols:
            idx = col_to_idx.get(col)
            if idx is not None and 0 <= idx < len(node.sequence):
                constraints_unpaired.append(idx)
        node.structure = self.rna_generator.fold_rna(
            node.sequence,
            constraints_pairs=constraints_pairs,
            constraints_unpaired=constraints_unpaired if constraints_unpaired else None,
        )
        # As a last resort for presentation, force the structure brackets at conserved pairs
        if root_conserved_pair_list:
            s_list = list(node.structure)
            for col_a, col_b in root_conserved_pair_list:
                ia = col_to_idx.get(col_a)
                ib = col_to_idx.get(col_b)
                if ia is not None and ib is not None and 0 <= ia < len(s_list) and 0 <= ib < len(s_list):
                    a, b = (ia, ib) if ia < ib else (ib, ia)
                    s_list[a] = '('
                    s_list[b] = ')'
            node.structure = ''.join(s_list)
        if conserved_single_cols:
            s_list = list(node.structure)
            pair_map_current = _pair_map_from_structure(node.structure)
            for col in conserved_single_cols:
                idx = col_to_idx.get(col)
                if idx is None or not (0 <= idx < len(s_list)):
                    continue
                ch = s_list[idx]
                if ch in '()':
                    partner = pair_map_current.get(idx)
                    if partner is not None and 0 <= partner < len(s_list):
                        s_list[partner] = '.'
                s_list[idx] = '.'
            node.structure = ''.join(s_list)
        node.bulge_graph = self.bulge_parser.parse_structure(node.structure)
        return node

    def _evolve_tree(self, root: _EvolutionNode) -> AlignmentResult:
        """Evolve the tree breadth-first for num_cycles, returning the leaves."""
        # Global column order and next column id tracker
        column_order: List[int] = list(root.col_map)
        next_col_id_ref = [len(root.col_map)]  # mutable holder

        # Determine globally conserved columns and conserved pair list from root structure
        root_conserved_cols, root_conserved_pair_list = self._select_conserved_pairs_with_pairs(root.structure)

        current_level = [root]
        for depth in range(self.args.num_cycles):
            next_level: List[_EvolutionNode] = []
            for node in current_level:
                left_child = self._mutate_child(node, node.path + '0', column_order, next_col_id_ref, root_conserved_cols, root_conserved_pair_list)
                right_child = self._mutate_child(node, node.path + '1', column_order, next_col_id_ref, root_conserved_cols, root_conserved_pair_list)
                next_level.append(left_child)
                next_level.append(right_child)
            current_level = next_level

        # Build aligned leaves strings using final column_order
        aligned_leaves: List[AlignmentLeaf] = []
        for node in current_level:
            # Map from column id -> base for this leaf
            col_to_base: Dict[int, str] = {}
            for idx, col_id in enumerate(node.col_map):
                if 0 <= idx < len(node.sequence):
                    col_to_base[col_id] = node.sequence[idx]
            # Map from column id -> structure char for this leaf
            col_to_struct: Dict[int, str] = {}
            for idx, col_id in enumerate(node.col_map):
                if 0 <= idx < len(node.structure):
                    col_to_struct[col_id] = node.structure[idx]
            # emit aligned sequence following column_order; gap if missing
            chars = []
            sschars = []
            for col_id in column_order:
                chars.append(col_to_base.get(col_id, '-'))
                sschars.append(col_to_struct.get(col_id, '-'))
            aligned_seq = ''.join(chars)
            aligned_ss = ''.join(sschars)
            aligned_leaves.append(AlignmentLeaf(
                leaf_id=node.path if node.path else "root",
                path=node.path,
                sequence=node.sequence,
                structure=node.structure,
                aligned_sequence=aligned_seq,
                aligned_structure=aligned_ss,
            ))

        # Build GC conservation string per column in final order
        gc_chars = ['1' if col_id in root_conserved_cols else '0' for col_id in column_order]
        gc_str = ''.join(gc_chars)

        return AlignmentResult(
            alignment_id=0,  # To be filled by caller
            leaves=aligned_leaves,
            column_count=len(column_order),
            gc_conservation=gc_str,
        )

    def generate_alignments(self) -> List[AlignmentResult]:
        """
        Generate the complete dataset of alignment results.
        
        Returns:
            List of AlignmentResult objects
        """
        logger.info(f"Generating {self.args.num_alignments} alignments using {self.args.num_workers} workers")
        
        if self.args.num_workers == 1:
            # Single-threaded generation
            return self._generate_sequential()
        else:
            # Multi-threaded generation
            return self._generate_parallel()
    
    def _generate_sequential(self) -> List[AlignmentResult]:
        """Generate alignments sequentially."""
        results = []
        
        with tqdm(total=self.args.num_alignments, desc="Generating alignments") as pbar:
            for aid in range(self.args.num_alignments):
                result = self._generate_single_alignment(aid)
                results.append(result)
                pbar.update(1)
        
        return results
    
    def _generate_parallel(self) -> List[AlignmentResult]:
        """Generate alignments in parallel using multiprocessing."""
        results = []
        
        total_work = self.args.num_alignments
        logger.info(f"Starting parallel generation with {self.args.num_workers} workers.")

        with tqdm(total=total_work, desc="Generating alignments") as pbar:
            with ProcessPoolExecutor(max_workers=self.args.num_workers) as executor:
                future_to_index = {
                    executor.submit(self._generate_single_alignment, aid): aid
                    for aid in range(total_work)
                }

                for future in as_completed(future_to_index):
                    result = future.result()
                    results.append(result)
                    pbar.update(1)

        results.sort(key=lambda x: x.alignment_id)
        return results
    
    def _generate_single_alignment(self, alignment_id: int) -> AlignmentResult:
        """
        Generate a single alignment.
        
        Args:
            alignment_id: Unique identifier for the alignment
            
        Returns:
            Complete AlignmentResult
        """
        import os
        logger.debug(f"Generating alignment {alignment_id} in process {os.getpid()}")
        
        root = self._init_root()
        result = self._evolve_tree(root)
        # Set alignment id
        result.alignment_id = alignment_id
        return result
