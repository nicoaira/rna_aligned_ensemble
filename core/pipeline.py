from __future__ import annotations

import logging
import random
from collections import defaultdict
from typing import Dict, List, Optional, Tuple

from .cluster import cluster_shapes, levenshtein, weighted_medoid
from .consensus import consensus_pairs, intersect_pairs, intersect_unpaired
from .dotbracket import has_pairs, pairs_as_set
from .edit_script import build_global_edit_script, materialize_insert_bases
from .energy import evaluate_structure_energy
from .io import normalize_sequence
from .modifier import (
    align_structure_anchor,
    align_structure_positive,
    build_aligned_sequences,
    build_alignment_plan,
    ungap,
)
from .mutations import mutate_conserved_pairs, mutate_unpaired_positions
from .shapes import abstract_shape
from .subopt import count_structures, run_rnasubopt
from .types import EnsembleEntry, EnsembleGroup, EnsembleResult, RepresentativeStructure, SequenceRecord

logger = logging.getLogger(__name__)


def _weighted_sample_without_replacement(
    items: List[str], weights: List[int], k: int, rng: random.Random
) -> List[str]:
    if k <= 0 or not items:
        return []
    if k >= len(items):
        return list(items)
    items = list(items)
    weights = list(weights)
    selected = []
    for _ in range(k):
        total = sum(weights)
        if total <= 0:
            break
        r = rng.random() * total
        acc = 0.0
        idx = 0
        for i, w in enumerate(weights):
            acc += w
            if acc >= r:
                idx = i
                break
        selected.append(items.pop(idx))
        weights.pop(idx)
    return selected


def _select_coherent_conserved_pairs(
    group_structs: List[str],
    unique_structs: List[str],
    threshold: float,
    seq_len: int,
    max_fraction: float,
    rng: random.Random,
) -> List[Tuple[int, int]]:
    """Choose a subset of consensus pairs that co-occur in >=1 structure.

    This avoids the pathological case where individually frequent pairs come
    from different subfamilies and the intersection becomes empty.
    """
    # Use the sampled group (with duplicates) to respect Boltzmann-weighted abundance.
    candidates = consensus_pairs(group_structs, threshold)
    budget = int((seq_len * max_fraction) // 2) if max_fraction > 0 else 0
    if budget <= 0 or not candidates:
        return []

    pair_sets = {s: pairs_as_set(s) for s in unique_structs}
    rng.shuffle(candidates)

    selected: List[Tuple[int, int]] = []
    feasible = list(unique_structs)
    for pair in candidates:
        if len(selected) >= budget:
            break
        new_feasible = [s for s in feasible if pair in pair_sets[s]]
        if not new_feasible:
            continue
        selected.append(pair)
        feasible = new_feasible

    return selected


def _build_groups(
    sequence: str,
    structures: List[Tuple[str, Optional[float]]],
    threshold: float,
    max_conserved_fraction: float,
    shape_level: int,
    shape_method: str,
    l5a_fuzzy_clusters: int,
    l5a_fuzzy_threshold: Optional[float],
    subsample_per_group: int,
    rng: random.Random,
) -> Tuple[List[EnsembleGroup], Dict[str, int], Dict[int, Dict[str, object]]]:
    counts, energy_map = count_structures(structures)
    shape_by_struct: Dict[str, str] = {}
    for struct in counts.keys():
        shape_by_struct[struct] = abstract_shape(struct, level=shape_level, method=shape_method)

    grouped_structures: Dict[str, List[str]] = defaultdict(list)
    for struct, _energy in structures:
        grouped_structures[shape_by_struct[struct]].append(struct)

    # Assign numeric "L5A group ids" either by exact shape or by fuzzy clustering of shapes.
    shape_list = sorted(grouped_structures.keys())
    shape_weights = [len(grouped_structures[sh]) for sh in shape_list]

    group_meta: Dict[int, Dict[str, object]] = {}
    shape_to_group_id: Dict[str, int] = {}

    use_fuzzy = False
    max_clusters: Optional[int] = None
    if l5a_fuzzy_threshold is not None:
        use_fuzzy = True
        max_clusters = None
    elif l5a_fuzzy_clusters > 0 and l5a_fuzzy_clusters < len(shape_list):
        use_fuzzy = True
        max_clusters = l5a_fuzzy_clusters

    if use_fuzzy:
        weight_by_shape = {sh: w for sh, w in zip(shape_list, shape_weights)}
        # Fuzzy clustering: cluster the unique L5A strings by Levenshtein distance (average linkage),
        # then rank clusters by total abundance.
        clusters = cluster_shapes(
            shape_list,
            shape_weights,
            threshold=l5a_fuzzy_threshold,
            max_clusters=max_clusters,
        )
        cluster_infos: List[Tuple[int, str, List[int]]] = []
        for idxs in clusters:
            total = int(sum(shape_weights[i] for i in idxs))
            # Representative (cheap): mode shape by weight, tie-break by lexicographic shape string.
            rep = min((shape_list[i] for i in idxs), key=lambda sh: (-weight_by_shape[sh], sh))
            cluster_infos.append((total, rep, idxs))
        cluster_infos.sort(key=lambda t: (-t[0], t[1]))
        for gid, (total, rep, idxs) in enumerate(cluster_infos, start=1):
            group_meta[gid] = {
                "total_count": total,
                "representative_shape": rep,
                "n_unique_shapes": len(idxs),
            }
            for i in idxs:
                shape_to_group_id[shape_list[i]] = gid
    else:
        # Exact grouping: each unique L5A string is its own group; rank by abundance.
        infos = sorted(zip(shape_list, shape_weights), key=lambda t: (-t[1], t[0]))
        for gid, (shape, total) in enumerate(infos, start=1):
            shape_to_group_id[shape] = gid
            group_meta[gid] = {
                "total_count": int(total),
                "representative_shape": shape,
                "n_unique_shapes": 1,
            }

    # Regroup structures by final group id (keeps the original multiplicity).
    grouped_by_gid: Dict[int, List[str]] = defaultdict(list)
    for struct, _energy in structures:
        shape = shape_by_struct[struct]
        gid = shape_to_group_id.get(shape, 0)
        grouped_by_gid[gid].append(struct)

    groups: List[EnsembleGroup] = []
    for gid, group_structs in grouped_by_gid.items():
        meta = group_meta.get(gid, {})
        group_total = len(group_structs)
        unique_structs = sorted(set(group_structs))
        cons_pairs = _select_coherent_conserved_pairs(
            group_structs=group_structs,
            unique_structs=unique_structs,
            threshold=threshold,
            seq_len=len(sequence),
            max_fraction=max_conserved_fraction,
            rng=rng,
        )
        filtered_structs = [s for s in unique_structs if has_pairs(s, cons_pairs)]
        if not filtered_structs:
            logger.debug(
                "Shape %s filtered to 0 structures after conserved-pair check; falling back to no conserved pairs",
                shape,
            )
            cons_pairs = []
            filtered_structs = list(unique_structs)

        if subsample_per_group > 0 and subsample_per_group < len(filtered_structs):
            weights = [counts[s] for s in filtered_structs]
            filtered_structs = _weighted_sample_without_replacement(
                filtered_structs, weights, subsample_per_group, rng
            )

        entries: List[EnsembleEntry] = []
        for s in filtered_structs:
            entries.append(
                EnsembleEntry(
                    structure=s,
                    energy=energy_map.get(s),
                    count=counts.get(s, 1),
                    shape=shape_by_struct[s],
                )
            )
        groups.append(
            EnsembleGroup(
                group_id=gid,
                representative_shape=str(meta.get("representative_shape", "")),
                entries=entries,
                conserved_pairs=cons_pairs,
                total_count=group_total,
                n_unique_shapes=int(meta.get("n_unique_shapes", 1)),
            )
        )
    groups.sort(key=lambda g: g.group_id)
    return groups, shape_to_group_id, group_meta


def _select_representatives(
    sequence: str,
    structures: List[str],
    counts: List[int],
    shape_level: int,
    shape_method: str,
    threshold: Optional[float],
    max_clusters: Optional[int],
) -> List[RepresentativeStructure]:
    if not structures:
        return []
    shapes = [abstract_shape(s, level=shape_level, method=shape_method) for s in structures]
    shape_list = sorted(set(shapes))
    shape_weights = [sum(counts[i] for i, sh in enumerate(shapes) if sh == shape) for shape in shape_list]

    clusters = cluster_shapes(shape_list, shape_weights, threshold=threshold, max_clusters=max_clusters)

    # Precompute distances between shapes for weighted medoids.
    dist_matrix: List[List[float]] = [[0.0 for _ in shape_list] for _ in shape_list]
    for i in range(len(shape_list)):
        for j in range(i + 1, len(shape_list)):
            d = float(levenshtein(shape_list[i], shape_list[j]))
            dist_matrix[i][j] = d
            dist_matrix[j][i] = d

    reps: List[RepresentativeStructure] = []
    for cluster in clusters:
        medoid_idx = weighted_medoid(cluster, shape_list, shape_weights, dist_matrix)
        medoid_shape = shape_list[medoid_idx]

        candidate_indices = [i for i, sh in enumerate(shapes) if sh == medoid_shape]
        best_idx = candidate_indices[0]
        best_energy = None
        for idx in candidate_indices:
            energy = evaluate_structure_energy(sequence, structures[idx])
            if best_energy is None or (energy is not None and energy < best_energy):
                best_energy = energy
                best_idx = idx
        reps.append(
            RepresentativeStructure(
                shape=medoid_shape,
                structure=structures[best_idx],
                energy=best_energy,
                weight=counts[best_idx],
            )
        )
    return reps


def generate_ensemble_for_sequence(
    record: SequenceRecord,
    args,
) -> EnsembleResult:
    seed = args.seed
    if seed is not None:
        seed = f"{seed}:{record.name}"
    rng = random.Random(seed)
    sequence = normalize_sequence(record.sequence)
    logger.info("Sampling %d structures with RNAsubopt for %s", args.num_samples, record.name)
    sampled = run_rnasubopt(sequence, args.num_samples)
    if not sampled:
        raise RuntimeError("RNAsubopt returned no structures.")

    groups, shape_to_group_id, group_meta = _build_groups(
        sequence=sequence,
        structures=sampled,
        threshold=args.consensus_threshold,
        max_conserved_fraction=args.max_conserved_fraction,
        shape_level=args.shape_level,
        shape_method=args.shape_method,
        l5a_fuzzy_clusters=args.l5a_fuzzy_clusters,
        l5a_fuzzy_threshold=args.l5a_fuzzy_threshold,
        subsample_per_group=args.subsample_per_group,
        rng=rng,
    )
    if not groups:
        raise RuntimeError("No L5A groups remained after filtering.")

    groups_all = list(groups)
    grouping_mode = "exact"
    if args.l5a_fuzzy_threshold is not None:
        grouping_mode = "fuzzy-distance"
    elif any(g.n_unique_shapes > 1 for g in groups_all):
        grouping_mode = "fuzzy-k"

    # Optionally drop rare groups by cumulative abundance coverage.
    total_sampled = sum(g.total_count for g in groups_all)
    keep_fraction = float(getattr(args, "l5a_keep_fraction", 1.0))
    kept_groups = groups
    dropped_groups: List[EnsembleGroup] = []
    if keep_fraction < 1.0:
        cum = 0
        kept_groups = []
        for g in sorted(groups_all, key=lambda gg: gg.group_id):
            kept_groups.append(g)
            cum += g.total_count
            if total_sampled > 0 and (cum / total_sampled) >= keep_fraction:
                break
        kept_ids = {g.group_id for g in kept_groups}
        dropped_groups = [g for g in groups_all if g.group_id not in kept_ids]
        groups = kept_groups

    if args.debug:
        unique_shapes = len(shape_to_group_id)
        if keep_fraction < 1.0:
            kept_total = sum(g.total_count for g in groups)
            logger.debug(
                "Dropping rare groups: keep_fraction=%.3f kept_groups=%d/%d kept_total=%d/%d (%.2f%%)",
                keep_fraction,
                len(groups),
                len(groups) + len(dropped_groups),
                kept_total,
                total_sampled,
                100.0 * kept_total / max(1, total_sampled),
            )
            for g in dropped_groups[:10]:
                shape_preview = (
                    g.representative_shape
                    if len(g.representative_shape) <= 120
                    else (g.representative_shape[:117] + "...")
                )
                logger.debug(
                    "  DROPPED L5A_%d total=%d n_unique_shapes=%d rep_shape=%s",
                    g.group_id,
                    g.total_count,
                    g.n_unique_shapes,
                    shape_preview,
                )
        logger.debug(
            "L5A grouping: mode=%s unique_shapes=%d groups=%d",
            grouping_mode,
            unique_shapes,
            len(groups),
        )
        for g in groups[:25]:
            shape_preview = (
                g.representative_shape
                if len(g.representative_shape) <= 160
                else (g.representative_shape[:157] + "...")
            )
            logger.debug(
                "  L5A_%d total=%d unique_kept=%d conserved_pairs=%d n_unique_shapes=%d rep_shape=%s",
                g.group_id,
                g.total_count,
                len(g.entries),
                len(g.conserved_pairs),
                g.n_unique_shapes,
                shape_preview,
            )

    unique_structures = [entry.structure for group in groups for entry in group.entries]
    global_pairs = intersect_pairs(unique_structures)
    global_unpaired = intersect_unpaired(unique_structures)
    protected_pairs = {pair for group in groups for pair in group.conserved_pairs}
    protected_positions = {i for pair in protected_pairs for i in pair}

    eligible_pairs_delete = set(p for p in global_pairs if p not in protected_pairs)
    eligible_pairs_insert = set(global_pairs)
    eligible_unpaired = set(pos for pos in global_unpaired if pos not in protected_positions)

    script = build_global_edit_script(
        eligible_pairs_delete=eligible_pairs_delete,
        eligible_pairs_insert=eligible_pairs_insert,
        eligible_unpaired=eligible_unpaired,
        n_pair_delete=args.pair_delete,
        n_pair_insert=args.pair_insert,
        n_unpaired_delete=args.unpaired_delete,
        n_unpaired_insert=args.unpaired_insert,
        rng=rng,
    )
    materialize_insert_bases(script, rng)

    if args.debug:
        op_counts_pre: Dict[str, int] = {}
        for op in script:
            op_counts_pre[op.op] = op_counts_pre.get(op.op, 0) + 1
        logger.debug(
            "Requested edits: del_pair=%d ins_pair=%d del_unpaired=%d ins_unpaired=%d",
            args.pair_delete,
            args.pair_insert,
            args.unpaired_delete,
            args.unpaired_insert,
        )
        logger.debug(
            "Applied edits:   del_pair=%d ins_pair=%d del_unpaired=%d ins_unpaired=%d",
            op_counts_pre.get("del_pair", 0),
            op_counts_pre.get("ins_pair_inside", 0),
            op_counts_pre.get("del_unpaired", 0),
            op_counts_pre.get("ins_unpaired", 0),
        )

    plan, ins_struct = build_alignment_plan(len(sequence), script)
    anchor_seq_aligned, _pos_seq_aligned_pre, pos_seq_ungapped_pre = build_aligned_sequences(
        sequence, script, plan, rng
    )
    if args.debug:
        shared_cols = sum(1 for orig in plan.columns if orig is not None and orig not in plan.deleted_original)
        edited_cols = len(plan.columns) - shared_cols
        logger.debug(
            "Alignment columns: original_len=%d alignment_len=%d shared=%d edited=%d (%.2f%%)",
            len(sequence),
            len(plan.columns),
            shared_cols,
            edited_cols,
            100.0 * edited_cols / max(1, len(plan.columns)),
        )
        logger.debug(
            "Eligible sites: pairs_del=%d pairs_ins=%d unpaired=%d | protected_pairs=%d",
            len(eligible_pairs_delete),
            len(eligible_pairs_insert),
            len(eligible_unpaired),
            len(protected_pairs),
        )
        if script:
            logger.debug("Global edit script ops=%d", len(script))
            for op in script:
                if op.op == "del_pair":
                    logger.debug("  del_pair (%d,%d)", op.left + 1, (op.right or 0) + 1)
                elif op.op == "del_unpaired":
                    logger.debug("  del_unpaired %d", op.left + 1)
                elif op.op == "ins_unpaired":
                    logger.debug("  ins_unpaired before %d base=%s", op.left + 1, op.base)
                elif op.op == "ins_pair_inside":
                    logger.debug(
                        "  ins_pair_inside between (%d,%d) bases=%s",
                        op.left + 1,
                        (op.right or 0) + 1,
                        op.pair_bases,
                    )

    # Positive unique structures (for 100% conserved-site mutation selection + representatives).
    positive_unique_aligned: List[str] = []
    positive_unique_counts: List[int] = []
    for group in groups:
        for entry in group.entries:
            positive_unique_aligned.append(align_structure_positive(entry.structure, plan, ins_struct))
            positive_unique_counts.append(entry.count)

    positive_unique_ungapped = [ungap(s) for s in positive_unique_aligned]
    cons_pairs_final = sorted(intersect_pairs(positive_unique_ungapped))
    cons_unpaired_final = sorted(intersect_unpaired(positive_unique_ungapped))
    if args.debug:
        logger.debug(
            "100%% conserved sites (positive unique set): pairs=%d unpaired=%d",
            len(cons_pairs_final),
            len(cons_unpaired_final),
        )

    mutated_seq_ungapped = mutate_conserved_pairs(
        pos_seq_ungapped_pre,
        cons_pairs_final,
        args.pair_mutation_mean,
        args.pair_mutation_sd,
        rng,
    )
    mutated_seq_ungapped = mutate_unpaired_positions(
        mutated_seq_ungapped,
        cons_unpaired_final,
        args.unpaired_mutation_mean,
        args.unpaired_mutation_sd,
        rng,
    )

    pos_seq_aligned_chars = ["-"] * len(plan.columns)
    for pos_idx, base in enumerate(mutated_seq_ungapped):
        a_idx = plan.pos_index_to_align[pos_idx]
        pos_seq_aligned_chars[a_idx] = base
    pos_seq_aligned = "".join(pos_seq_aligned_chars)

    # Anchor ensemble: the raw RNAsubopt sample (with multiplicity).
    kept_group_ids_set = {g.group_id for g in groups}
    anchor_sample_structs = [s for s, _e in sampled]
    shape_by_struct: Dict[str, str] = {}
    anchor_group_ids_all: List[int] = []
    for struct in anchor_sample_structs:
        shape = shape_by_struct.get(struct)
        if shape is None:
            shape = abstract_shape(struct, level=args.shape_level, method=args.shape_method)
            shape_by_struct[struct] = shape
        anchor_group_ids_all.append(shape_to_group_id.get(shape, 0))

    # Drop anchor structures that belong to dropped groups, to match the kept ensemble support.
    anchor_structures_aligned: List[str] = []
    anchor_group_ids: List[int] = []
    kept_anchor_structs: List[str] = []
    for struct, gid in zip(anchor_sample_structs, anchor_group_ids_all):
        if gid not in kept_group_ids_set:
            continue
        anchor_structures_aligned.append(align_structure_anchor(struct, plan))
        anchor_group_ids.append(gid)
        kept_anchor_structs.append(struct)

    anchor_indices_by_structure: Dict[str, List[int]] = {}
    for idx, struct in enumerate(kept_anchor_structs, start=1):
        anchor_indices_by_structure.setdefault(struct, []).append(idx)

    # Positive ensemble: resample within each L5A group to preserve per-shape totals.
    positive_structures_aligned: List[str] = []
    positive_group_ids: List[int] = []
    positive_source_anchor_ids: List[int] = []
    for group in groups:
        gid = group.group_id
        choices = [e.structure for e in group.entries]
        weights = [e.count for e in group.entries]
        if not choices:
            continue
        drawn = rng.choices(choices, weights=weights, k=group.total_count)
        for s in drawn:
            positive_structures_aligned.append(align_structure_positive(s, plan, ins_struct))
            positive_group_ids.append(gid)
            source_candidates = anchor_indices_by_structure.get(s)
            if not source_candidates:
                positive_source_anchor_ids.append(0)
            else:
                positive_source_anchor_ids.append(rng.choice(source_candidates))
    if args.debug:
        logger.debug(
            "Ensembles: anchor_n=%d positive_n=%d",
            len(anchor_structures_aligned),
            len(positive_structures_aligned),
        )

    # ALIMASK used by the mapping JSON: 1 if column is shared (present in both),
    # 0 if it is an insertion (anchor gap) or deletion (positive gap).
    cons_mask = "".join(
        "1" if (orig is not None and orig not in plan.deleted_original) else "0"
        for orig in plan.columns
    )
    if args.debug:
        ones = cons_mask.count("1")
        zeros = cons_mask.count("0")
        logger.debug(
            "ALIMASK: ones=%d zeros=%d (%.2f%% zeros)",
            ones,
            zeros,
            100.0 * zeros / max(1, len(cons_mask)),
        )
        logger.debug(
            "ALIMASK semantics: 1 = column shared by anchor+positive (no indel); 0 = insertion/deletion column"
        )

    debug_info = None
    if args.debug:
        inserted_columns = sum(1 for orig in plan.columns if orig is None)
        deleted_columns = len(plan.deleted_original)
        op_counts: Dict[str, int] = {}
        for op in script:
            op_counts[op.op] = op_counts.get(op.op, 0) + 1
        kept_total = sum(g.total_count for g in groups)
        debug_info = {
            "sequence_name": record.name,
            "original_length": len(sequence),
            "num_samples": args.num_samples,
            "alignment_length": len(plan.columns),
            "shape_level": args.shape_level,
            "shape_method": args.shape_method,
            "l5a_grouping": {
                "mode": grouping_mode,
                "unique_shapes": len(shape_to_group_id),
                "groups_before_drop": len(groups_all),
                "groups_kept": len(groups),
                "l5a_fuzzy_clusters": args.l5a_fuzzy_clusters,
                "l5a_fuzzy_threshold": args.l5a_fuzzy_threshold,
                "keep_fraction": keep_fraction,
                "sampled_total": total_sampled,
                "kept_total": kept_total,
                "dropped_groups": [g.group_id for g in dropped_groups],
            },
            "cons_mask_ones": cons_mask.count("1"),
            "cons_mask_zeros": cons_mask.count("0"),
            "alignment_mask_breakdown": {
                "inserted_columns": inserted_columns,
                "deleted_columns": deleted_columns,
                "expected_zeros": inserted_columns + deleted_columns,
            },
            "eligible_pairs_delete": len(eligible_pairs_delete),
            "eligible_pairs_insert": len(eligible_pairs_insert),
            "eligible_unpaired": len(eligible_unpaired),
            "protected_pairs": len(protected_pairs),
            "edit_script_op_counts": op_counts,
            "edit_script_requested": {
                "pair_delete": args.pair_delete,
                "pair_insert": args.pair_insert,
                "unpaired_delete": args.unpaired_delete,
                "unpaired_insert": args.unpaired_insert,
            },
            "edit_script_applied": {
                "pair_delete": op_counts.get("del_pair", 0),
                "pair_insert": op_counts.get("ins_pair_inside", 0),
                "unpaired_delete": op_counts.get("del_unpaired", 0),
                "unpaired_insert": op_counts.get("ins_unpaired", 0),
            },
            "global_edit_script": [
                {
                    "op": op.op,
                    "left_1based": op.left + 1,
                    "right_1based": (op.right + 1) if op.right is not None else None,
                    "base": op.base,
                    "pair_bases": op.pair_bases,
                }
                for op in script
            ],
            "l5a_groups": [
                {
                    "group_id": g.group_id,
                    "representative_shape": g.representative_shape,
                    "total_count": g.total_count,
                    "n_unique_kept": len(g.entries),
                    "n_conserved_pairs": len(g.conserved_pairs),
                    "n_unique_shapes": g.n_unique_shapes,
                }
                for g in groups
            ],
            "conserved_sites_100pct": {
                "pairs": len(cons_pairs_final),
                "unpaired": len(cons_unpaired_final),
            },
        }

    representatives: List[RepresentativeStructure] = []
    if not args.no_representatives and (
        args.cluster_threshold is not None or args.max_clusters is not None
    ):
        representatives = _select_representatives(
            sequence=mutated_seq_ungapped,
            structures=positive_unique_ungapped,
            counts=positive_unique_counts,
            shape_level=args.shape_level,
            shape_method=args.shape_method,
            threshold=args.cluster_threshold,
            max_clusters=args.max_clusters,
        )

    return EnsembleResult(
        sequence_name=record.name,
        anchor_sequence_aligned=anchor_seq_aligned,
        positive_sequence_aligned=pos_seq_aligned,
        anchor_structures_aligned=anchor_structures_aligned,
        positive_structures_aligned=positive_structures_aligned,
        anchor_group_ids=anchor_group_ids,
        positive_group_ids=positive_group_ids,
        positive_source_anchor_ids=positive_source_anchor_ids,
        cons_mask=cons_mask,
        column_to_original=plan.columns,
        representatives=representatives,
        debug_info=debug_info,
    )
