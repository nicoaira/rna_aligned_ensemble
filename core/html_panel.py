from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
import json
import math
from pathlib import Path
import re
from typing import Any, Dict, Iterable, List, Optional, Tuple

from core.cluster import levenshtein
from core.shapes import abstract_shape


@dataclass(frozen=True)
class PanelEntry:
    seq_id: str
    kind: str  # "A" (anchor) or "P" (positive) or "U"
    sample_index: int
    l5a_group_id: int
    source_anchor_id: int
    structure: str


# NOTE: Use single backslashes in raw strings for regex escapes (e.g. r"\d+" not r"\\d+").
_ID_RE = re.compile(
    r"^(?P<name>.+)_(?P<kind>A|P)_(?P<idx>\d+)_L5A_(?P<gid>\d+)(?:_A_(?P<src>\d+))?$"
)


def _parse_panel_id(seq_id: str) -> Tuple[str, int, int, int]:
    match = _ID_RE.match(seq_id)
    if not match:
        return "U", 0, 0, 0
    kind = match.group("kind")
    sample_index = int(match.group("idx"))
    group_id = int(match.group("gid"))
    src = match.group("src")
    source_anchor_id = int(src) if src else 0
    return kind, sample_index, group_id, source_anchor_id


def parse_stockholm(path: Path) -> Tuple[List[str], Dict[str, str], Dict[str, str], Optional[str]]:
    """Parse a Stockholm alignment.

    Returns (row_order, seq_by_id, ss_by_id, cons_mask_from_alimask_if_present).
    """
    row_order: List[str] = []
    seq_by_id: Dict[str, str] = {}
    ss_by_id: Dict[str, str] = {}
    cons_mask: Optional[str] = None

    with path.open("r", encoding="utf-8") as handle:
        for raw in handle:
            line = raw.rstrip("\n")
            if not line:
                continue
            if line.startswith("//"):
                break
            if line.startswith("#=GC ALIMASK"):
                parts = line.split()
                if len(parts) >= 3:
                    cons_mask = parts[2]
                continue
            if line.startswith("#=GR"):
                # #=GR <id> SS <aligned_structure>
                parts = line.split()
                if len(parts) >= 4 and parts[2] == "SS":
                    ss_by_id[parts[1]] = parts[3]
                continue
            if line.startswith("#"):
                continue
            parts = line.split()
            if len(parts) >= 2:
                seq_id, seq = parts[0], parts[1]
                seq_by_id[seq_id] = seq
                row_order.append(seq_id)

    return row_order, seq_by_id, ss_by_id, cons_mask


def _load_json_if_present(path: Path) -> Optional[object]:
    if not path.exists():
        return None
    with path.open("r", encoding="utf-8") as handle:
        return json.load(handle)


def build_panel_data_from_files(
    sto_path: Path,
    mapping_path: Optional[Path] = None,
    debug_path: Optional[Path] = None,
    representatives_path: Optional[Path] = None,
) -> Dict[str, Any]:
    row_order, seq_by_id, ss_by_id, sto_cons_mask = parse_stockholm(sto_path)

    mapping = _load_json_if_present(mapping_path) if mapping_path else None
    debug_info = _load_json_if_present(debug_path) if debug_path else None
    representatives = _load_json_if_present(representatives_path) if representatives_path else None

    cons_mask = None
    column_to_original = None
    if isinstance(mapping, dict):
        cons_mask = mapping.get("cons_mask")
        column_to_original = mapping.get("column_to_original")
    if cons_mask is None:
        cons_mask = sto_cons_mask or ""

    anchor_seq = ""
    positive_seq = ""
    for seq_id in row_order:
        kind, _idx, _gid, _src = _parse_panel_id(seq_id)
        seq = seq_by_id.get(seq_id, "")
        if kind == "A" and not anchor_seq:
            anchor_seq = seq
        if kind == "P" and not positive_seq:
            positive_seq = seq
        if anchor_seq and positive_seq:
            break

    entries: List[PanelEntry] = []
    for seq_id in row_order:
        kind, idx, gid, src = _parse_panel_id(seq_id)
        entries.append(
            PanelEntry(
                seq_id=seq_id,
                kind=kind,
                sample_index=idx,
                l5a_group_id=gid,
                source_anchor_id=src,
                structure=ss_by_id.get(seq_id, ""),
            )
        )

    alignment_length = 0
    if anchor_seq:
        alignment_length = len(anchor_seq)
    elif positive_seq:
        alignment_length = len(positive_seq)
    elif entries:
        alignment_length = len(entries[0].structure)

    # Heterogeneity summary per L5A group (optional debug aid).
    debug_rep_by_gid: Dict[int, str] = {}
    if isinstance(debug_info, dict) and isinstance(debug_info.get("l5a_groups"), list):
        for g in debug_info.get("l5a_groups", []):
            try:
                gid = int(g.get("group_id"))
                rep = str(g.get("representative_shape", ""))
            except Exception:
                continue
            if gid > 0 and rep:
                debug_rep_by_gid[gid] = rep

    shape_level = 5
    shape_method = "auto"
    if isinstance(debug_info, dict):
        try:
            if debug_info.get("shape_level") is not None:
                shape_level = int(debug_info.get("shape_level"))
        except Exception:
            shape_level = 5
        try:
            if debug_info.get("shape_method") is not None:
                shape_method = str(debug_info.get("shape_method"))
        except Exception:
            shape_method = "auto"
    heterogeneity = _build_heterogeneity_summary(
        entries,
        shape_level=shape_level,
        shape_method=shape_method,
        debug_rep_by_gid=debug_rep_by_gid,
    )

    return {
        "sequenceName": sto_path.stem,
        "alignmentLength": alignment_length,
        "anchorSequence": anchor_seq,
        "positiveSequence": positive_seq,
        "consMask": cons_mask,
        "columnToOriginal": column_to_original,
        "entries": [
            {
                "id": e.seq_id,
                "kind": e.kind,
                "sampleIndex": e.sample_index,
                "l5aGroup": e.l5a_group_id,
                "sourceAnchorId": e.source_anchor_id,
                "structure": e.structure,
            }
            for e in entries
        ],
        "heterogeneity": heterogeneity,
        "debug": debug_info,
        "representatives": representatives,
    }


def _json_for_html(data: object) -> str:
    text = json.dumps(data, ensure_ascii=False, separators=(",", ":"))
    # Prevent accidental </script> termination in embedded JSON.
    return text.replace("</", "<\\/")


def write_html_panel(out_path: Path, panel_data: Dict[str, Any]) -> None:
    data_json = _json_for_html(panel_data)
    out_path.write_text(_build_html_document(data_json), encoding="utf-8")


def _weighted_quantile(pairs: List[Tuple[int, int]], q: float) -> int:
    if not pairs:
        return 0
    if q <= 0:
        return pairs[0][0]
    if q >= 1:
        return pairs[-1][0]
    total = sum(w for _d, w in pairs)
    if total <= 0:
        return pairs[0][0]
    target = q * total
    acc = 0.0
    for d, w in pairs:
        acc += w
        if acc >= target:
            return d
    return pairs[-1][0]


def _shape_entropy_bits(weights: List[int]) -> float:
    total = sum(weights)
    if total <= 0:
        return 0.0
    ent = 0.0
    for w in weights:
        if w <= 0:
            continue
        p = w / total
        ent -= p * math.log(p, 2)
    return ent


def _choose_centroid_shape(
    shapes: List[str],
    weights: List[int],
    *,
    debug_hint: Optional[str],
) -> Tuple[str, str]:
    if not shapes:
        return "", "none"

    n = len(shapes)
    idx_by_shape = {sh: i for i, sh in enumerate(shapes)}

    # Candidate set:
    # - If small: exact weighted medoid over all shapes
    # - If large: approximate by evaluating the top-K shapes by weight (plus debug hint if present)
    if n <= 120:
        candidate_idxs = list(range(n))
        method = "weighted-medoid-exact"
    else:
        ordered = sorted(range(n), key=lambda i: (-weights[i], shapes[i]))
        k = 15 if n <= 500 else 10
        candidate_idxs = ordered[: min(k, n)]
        method = f"weighted-medoid-top{len(candidate_idxs)}"

    if debug_hint:
        hint_idx = idx_by_shape.get(debug_hint)
        if hint_idx is not None and hint_idx not in candidate_idxs:
            candidate_idxs = [hint_idx] + candidate_idxs
            method = method + "+debug-hint"

    best_shape = shapes[candidate_idxs[0]]
    best_score = None
    for i in candidate_idxs:
        cand = shapes[i]
        score = 0
        for sh, w in zip(shapes, weights):
            score += levenshtein(cand, sh) * int(w)
        if best_score is None or score < best_score:
            best_score = score
            best_shape = cand
    return best_shape, method


def _summarize_distribution(
    shape_weights: Dict[str, int],
    *,
    debug_hint: Optional[str],
    top_n: int = 20,
) -> Dict[str, object]:
    shapes = [sh for sh, w in shape_weights.items() if w > 0]
    weights = [int(shape_weights[sh]) for sh in shapes]
    centroid, centroid_method = _choose_centroid_shape(
        shapes,
        weights,
        debug_hint=debug_hint,
    )
    if not centroid:
        return {
            "total": int(sum(weights)),
            "uniqueShapes": int(len(shapes)),
            "centroidShape": "",
            "centroidMethod": centroid_method,
            "weightedMeanDistance": 0.0,
            "weightedMedianDistance": 0,
            "weightedP90Distance": 0,
            "maxDistance": 0,
            "entropyBits": 0.0,
            "histogram": [],
            "topShapes": [],
            "outliers": [],
        }

    dist_hist: Counter[int] = Counter()
    shape_infos: List[Tuple[int, int, str]] = []  # (-weight, dist, shape)
    out_infos: List[Tuple[int, int, str]] = []  # (-dist, -weight, shape)
    total = int(sum(weights))
    for sh, w in shape_weights.items():
        if w <= 0:
            continue
        d = int(levenshtein(centroid, sh))
        dist_hist[d] += int(w)
        shape_infos.append((-int(w), d, sh))
        out_infos.append((-d, -int(w), sh))

    hist_pairs = sorted(dist_hist.items(), key=lambda t: t[0])
    mean = (sum(d * w for d, w in hist_pairs) / total) if total > 0 else 0.0
    p50 = _weighted_quantile(hist_pairs, 0.50)
    p90 = _weighted_quantile(hist_pairs, 0.90)
    maxd = hist_pairs[-1][0] if hist_pairs else 0

    shape_infos.sort(key=lambda t: (t[0], t[1], t[2]))
    out_infos.sort(key=lambda t: (t[0], t[1], t[2]))

    top_shapes = [
        {"shape": sh, "weight": int(-wneg), "distance": int(d)}
        for (wneg, d, sh) in shape_infos[:top_n]
    ]
    outliers = [
        {"shape": sh, "weight": int(-wneg), "distance": int(-dneg)}
        for (dneg, wneg, sh) in out_infos[: min(12, len(out_infos))]
    ]

    return {
        "total": total,
        "uniqueShapes": int(len(shapes)),
        "centroidShape": centroid,
        "centroidMethod": centroid_method,
        "weightedMeanDistance": float(mean),
        "weightedMedianDistance": int(p50),
        "weightedP90Distance": int(p90),
        "maxDistance": int(maxd),
        "entropyBits": float(_shape_entropy_bits(weights)),
        "histogram": [{"distance": int(d), "weight": int(w)} for d, w in hist_pairs],
        "topShapes": top_shapes,
        "outliers": outliers,
    }


def _build_shape_weights(
    entries: List[PanelEntry],
    *,
    kind: str,
    shape_level: int,
    shape_method: str,
) -> Tuple[Dict[int, Dict[str, int]], Dict[int, Dict[str, int]]]:
    """Return (structure_counts_by_gid, shape_counts_by_gid)."""
    structures_by_gid: Dict[int, Counter[str]] = defaultdict(Counter)
    for e in entries:
        if e.kind != kind:
            continue
        if e.l5a_group_id <= 0:
            continue
        if not e.structure:
            continue
        ungapped = e.structure.replace("-", "")
        if not ungapped:
            continue
        structures_by_gid[e.l5a_group_id][ungapped] += 1

    shape_cache: Dict[str, str] = {}
    shapes_by_gid: Dict[int, Counter[str]] = defaultdict(Counter)
    for gid, struct_counts in structures_by_gid.items():
        for struct, count in struct_counts.items():
            sh = shape_cache.get(struct)
            if sh is None:
                sh = abstract_shape(struct, level=shape_level, method=shape_method)
                shape_cache[struct] = sh
            shapes_by_gid[gid][sh] += int(count)

    return (
        {gid: dict(counter) for gid, counter in structures_by_gid.items()},
        {gid: dict(counter) for gid, counter in shapes_by_gid.items()},
    )


def _build_heterogeneity_summary(
    entries: List[PanelEntry],
    *,
    shape_level: int,
    shape_method: str,
    debug_rep_by_gid: Dict[int, str],
) -> Dict[str, object]:
    struct_counts_a, shape_counts_a = _build_shape_weights(
        entries, kind="A", shape_level=shape_level, shape_method=shape_method
    )
    struct_counts_p, shape_counts_p = _build_shape_weights(
        entries, kind="P", shape_level=shape_level, shape_method=shape_method
    )

    gids = sorted(
        {
            *struct_counts_a.keys(),
            *struct_counts_p.keys(),
            *shape_counts_a.keys(),
            *shape_counts_p.keys(),
        }
    )

    anchor_summary: Dict[int, Dict[str, object]] = {}
    for gid in gids:
        if gid in shape_counts_a:
            anchor_summary[gid] = _summarize_distribution(
                shape_counts_a[gid],
                debug_hint=debug_rep_by_gid.get(gid),
                top_n=20,
            )

    positive_summary: Dict[int, Dict[str, object]] = {}
    for gid in gids:
        if gid in shape_counts_p:
            positive_summary[gid] = _summarize_distribution(
                shape_counts_p[gid],
                debug_hint=None,
                top_n=20,
            )

    # Cross-distance: positive shapes to anchor centroid (useful to see drift after edits).
    positive_to_anchor: Dict[int, Dict[str, object]] = {}
    for gid in gids:
        p_shapes = shape_counts_p.get(gid)
        a_sum = anchor_summary.get(gid)
        if not p_shapes or not a_sum:
            continue
        a_centroid = str(a_sum.get("centroidShape") or "")
        if not a_centroid:
            continue
        dist_hist: Counter[int] = Counter()
        total = 0
        for sh, w in p_shapes.items():
            if w <= 0:
                continue
            d = int(levenshtein(a_centroid, sh))
            dist_hist[d] += int(w)
            total += int(w)
        hist_pairs = sorted(dist_hist.items(), key=lambda t: t[0])
        mean = (sum(d * w for d, w in hist_pairs) / total) if total > 0 else 0.0
        p90 = _weighted_quantile(hist_pairs, 0.90)
        maxd = hist_pairs[-1][0] if hist_pairs else 0
        positive_to_anchor[gid] = {
            "total": int(total),
            "anchorCentroidShape": a_centroid,
            "weightedMeanDistance": float(mean),
            "weightedP90Distance": int(p90),
            "maxDistance": int(maxd),
            "histogram": [{"distance": int(d), "weight": int(w)} for d, w in hist_pairs],
        }

    groups: List[Dict[str, object]] = []
    for gid in gids:
        a_structs = struct_counts_a.get(gid, {})
        p_structs = struct_counts_p.get(gid, {})
        a_total = int(sum(a_structs.values()))
        p_total = int(sum(p_structs.values()))
        groups.append(
            {
                "l5aGroup": int(gid),
                "anchor": {
                    "total": a_total,
                    "uniqueStructures": int(len(a_structs)),
                    "shapeSummary": anchor_summary.get(gid),
                }
                if a_total
                else None,
                "positive": {
                    "total": p_total,
                    "uniqueStructures": int(len(p_structs)),
                    "shapeSummary": positive_summary.get(gid),
                    "toAnchorCentroid": positive_to_anchor.get(gid),
                }
                if p_total
                else None,
                "debugRepresentativeShape": debug_rep_by_gid.get(gid),
            }
        )

    return {
        "shapeLevel": int(shape_level),
        "shapeMethod": str(shape_method),
        "groups": groups,
    }


def _build_html_document(data_json: str) -> str:
    # NOTE: Self-contained HTML (no external assets) so it can be opened directly from disk.
    return f"""<!doctype html>
<html lang="en">
  <head>
    <meta charset="utf-8" />
    <meta name="viewport" content="width=device-width, initial-scale=1" />
    <title>RNA Ensemble Panel</title>
    <style>
      :root {{
        --bg: #0b0f19;
        --panel: #0f172a;
        --panel2: #111c33;
        --text: #e5e7eb;
        --muted: #9ca3af;
        --border: #24324b;
        --accent: #60a5fa;
        --good: #34d399;
        --warn: #fbbf24;
        --bad: #fb7185;
        --anchor: rgba(96,165,250,0.14);
        --positive: rgba(251,113,133,0.14);
        --mono: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, "Liberation Mono", "Courier New", monospace;
      }}

      html, body {{
        height: 100%;
        margin: 0;
        background: var(--bg);
        color: var(--text);
        font-family: system-ui, -apple-system, Segoe UI, Roboto, Helvetica, Arial, "Apple Color Emoji", "Segoe UI Emoji";
      }}

      a {{ color: var(--accent); text-decoration: none; }}
      a:hover {{ text-decoration: underline; }}

      header {{
        position: sticky;
        top: 0;
        z-index: 10;
        background: linear-gradient(180deg, rgba(11,15,25,0.98) 0%, rgba(11,15,25,0.90) 100%);
        border-bottom: 1px solid var(--border);
        backdrop-filter: blur(6px);
      }}

      .wrap {{
        max-width: 1400px;
        margin: 0 auto;
        padding: 12px 16px;
      }}

      .title {{
        display: flex;
        align-items: baseline;
        justify-content: space-between;
        gap: 12px;
        flex-wrap: wrap;
      }}

      .title h1 {{
        font-size: 16px;
        margin: 0;
        font-weight: 650;
      }}

      .title .meta {{
        font-size: 12px;
        color: var(--muted);
      }}

      .controls {{
        display: grid;
        grid-template-columns: repeat(12, 1fr);
        gap: 8px;
        margin-top: 10px;
      }}

      .ctrl {{
        grid-column: span 3;
        background: var(--panel);
        border: 1px solid var(--border);
        border-radius: 10px;
        padding: 10px;
        min-width: 0;
      }}

      .ctrl.wide {{ grid-column: span 6; }}
      .ctrl.span2 {{ grid-column: span 2; }}

      .ctrl label {{
        display: block;
        font-size: 12px;
        color: var(--muted);
        margin-bottom: 6px;
      }}

      input[type="text"], input[type="number"], select {{
        width: 100%;
        box-sizing: border-box;
        background: var(--panel2);
        color: var(--text);
        border: 1px solid var(--border);
        border-radius: 8px;
        padding: 8px 10px;
        font-size: 13px;
        outline: none;
      }}

      input[type="number"] {{ font-family: var(--mono); }}

      .btnrow {{
        display: flex;
        gap: 8px;
        flex-wrap: wrap;
        align-items: center;
      }}

      button {{
        background: var(--panel2);
        color: var(--text);
        border: 1px solid var(--border);
        border-radius: 10px;
        padding: 8px 10px;
        font-size: 13px;
        cursor: pointer;
      }}
      button:hover {{ border-color: rgba(96,165,250,0.55); }}
      button.primary {{
        border-color: rgba(96,165,250,0.7);
        box-shadow: 0 0 0 1px rgba(96,165,250,0.25) inset;
      }}
      button.danger {{
        border-color: rgba(251,113,133,0.6);
        box-shadow: 0 0 0 1px rgba(251,113,133,0.18) inset;
      }}

      .checks {{
        display: flex;
        gap: 12px;
        flex-wrap: wrap;
        align-items: center;
        font-size: 13px;
        color: var(--muted);
      }}
      .checks input {{ transform: translateY(1px); }}

      main {{
        max-width: 1400px;
        margin: 0 auto;
        padding: 14px 16px 40px;
      }}

      .panel {{
        background: var(--panel);
        border: 1px solid var(--border);
        border-radius: 12px;
        overflow: hidden;
        margin-bottom: 14px;
      }}

      .panel .hd {{
        display: flex;
        align-items: center;
        justify-content: space-between;
        gap: 10px;
        padding: 10px 12px;
        border-bottom: 1px solid var(--border);
        background: rgba(255,255,255,0.02);
      }}
      .panel .hd .left {{
        display: flex;
        align-items: center;
        gap: 10px;
        flex-wrap: wrap;
      }}
      .badge {{
        font-size: 12px;
        color: var(--muted);
        border: 1px solid var(--border);
        border-radius: 999px;
        padding: 4px 8px;
      }}

      .panel .bd {{
        padding: 12px;
      }}

      .mono {{
        font-family: var(--mono);
        font-size: 12px;
        line-height: 1.25;
        white-space: pre;
      }}

      .scrollX {{
        overflow-x: auto;
        overflow-y: hidden;
      }}

      .tracks {{
        display: grid;
        gap: 6px;
      }}

      .track {{
        display: grid;
        grid-template-columns: 230px 1fr;
        gap: 10px;
        align-items: start;
      }}
      .track .lbl {{
        font-size: 12px;
        color: var(--muted);
        padding-top: 2px;
      }}

      .rows {{
        display: grid;
        gap: 4px;
        margin-top: 12px;
      }}

      .row {{
        display: grid;
        grid-template-columns: 230px 1fr;
        gap: 10px;
        padding: 6px 8px;
        border: 1px solid transparent;
        border-radius: 10px;
      }}

      .row:hover {{
        border-color: rgba(96,165,250,0.25);
        background: rgba(96,165,250,0.05);
      }}

      .row .id {{
        font-size: 12px;
        color: var(--text);
        opacity: 0.92;
        font-family: var(--mono);
        overflow: hidden;
        text-overflow: ellipsis;
        white-space: nowrap;
      }}

      .row.anchor {{ background: var(--anchor); }}
      .row.positive {{ background: var(--positive); }}

      .groupHeader {{
        margin-top: 14px;
        padding: 8px 10px;
        border: 1px solid var(--border);
        border-radius: 12px;
        background: rgba(255,255,255,0.02);
        display: flex;
        align-items: center;
        justify-content: space-between;
        gap: 10px;
        flex-wrap: wrap;
      }}
      .groupHeader .name {{
        font-weight: 650;
        font-size: 13px;
      }}
      .groupHeader .sub {{
        color: var(--muted);
        font-size: 12px;
        display: flex;
        gap: 10px;
        flex-wrap: wrap;
        align-items: center;
      }}

      .kv {{
        display: grid;
        grid-template-columns: 1fr 2fr;
        gap: 6px 10px;
        font-size: 12px;
      }}
      .kv .k {{ color: var(--muted); }}
      .kv .v {{ font-family: var(--mono); white-space: pre-wrap; word-break: break-word; }}

      .mini {{
        font-size: 12px;
        color: var(--muted);
      }}

      table {{
        width: 100%;
        border-collapse: collapse;
        font-size: 12px;
      }}
      th, td {{
        text-align: left;
        padding: 8px 8px;
        border-bottom: 1px solid var(--border);
        vertical-align: top;
      }}
      th {{
        color: var(--muted);
        font-weight: 650;
        background: rgba(255,255,255,0.02);
        position: sticky;
        top: 0;
        z-index: 1;
      }}
      tr:hover td {{
        background: rgba(96,165,250,0.06);
      }}
      .histbar {{
        display: flex;
        height: 10px;
        width: 190px;
        border: 1px solid var(--border);
        border-radius: 999px;
        overflow: hidden;
      }}
      .histbar span {{
        display: block;
        height: 100%;
      }}
      .shapePreview {{
        max-width: 520px;
        font-family: var(--mono);
        white-space: nowrap;
        overflow: hidden;
        text-overflow: ellipsis;
        opacity: 0.92;
      }}
      .detailsGrid {{
        display: grid;
        grid-template-columns: 1fr 1fr;
        gap: 12px;
      }}
      .detailsCard {{
        border: 1px solid var(--border);
        border-radius: 12px;
        padding: 10px;
        background: rgba(255,255,255,0.02);
      }}
    </style>
  </head>
  <body>
    <header>
      <div class="wrap">
        <div class="title">
          <h1 id="title">RNA Ensemble Panel</h1>
          <div class="meta" id="meta"></div>
        </div>
        <div class="controls">
          <div class="ctrl wide">
            <label>Filter</label>
            <input id="search" type="text" placeholder="Search by id (e.g. _L5A_3, _A_, _P_, 0042…)" />
          </div>
          <div class="ctrl span2">
            <label>L5A group</label>
            <select id="group"></select>
          </div>
          <div class="ctrl span2">
            <label>Order</label>
            <div class="btnrow">
              <button id="orderAnchorBtn" type="button">Anchor grouped</button>
              <button id="orderBtn" class="primary" type="button">L5A grouped</button>
              <button id="resetOrderBtn" type="button">File order</button>
            </div>
          </div>
          <div class="ctrl span2">
            <label>Window</label>
            <div class="btnrow">
              <button id="prevWin" type="button">◀</button>
              <button id="nextWin" type="button">▶</button>
            </div>
          </div>
          <div class="ctrl span2">
            <label>Start col</label>
            <input id="start" type="number" min="1" step="1" />
          </div>
          <div class="ctrl span2">
            <label>Width</label>
            <input id="width" type="number" min="20" step="10" />
          </div>
          <div class="ctrl">
            <label>Rows shown</label>
            <input id="maxRows" type="number" min="10" step="10" />
          </div>
          <div class="ctrl">
            <label>Show</label>
            <div class="checks">
              <label><input id="showA" type="checkbox" checked /> anchor</label>
              <label><input id="showP" type="checkbox" checked /> positive</label>
              <label><input id="showSeqRows" type="checkbox" /> sequences per row</label>
            </div>
          </div>
          <div class="ctrl">
            <label>Inspect column</label>
            <input id="inspectCol" type="number" min="1" step="1" />
          </div>
          <div class="ctrl">
            <label>Jump</label>
            <div class="btnrow">
              <button id="jumpIndelPrev" type="button">Prev indel</button>
              <button id="jumpIndelNext" type="button">Next indel</button>
            </div>
          </div>
        </div>
      </div>
    </header>

    <main>
      <div class="panel">
        <div class="hd">
          <div class="left">
            <span class="badge" id="counts"></span>
            <span class="badge" id="groupsBadge"></span>
            <span class="badge" id="windowBadge"></span>
          </div>
          <div class="mini" id="hint"></div>
        </div>
        <div class="bd">
          <div class="scrollX">
            <div class="tracks" id="tracks"></div>
            <div class="rows" id="rows"></div>
          </div>
        </div>
      </div>

      <div class="panel">
        <div class="hd">
          <div class="left">
            <span class="badge">Column inspector</span>
          </div>
          <div class="mini">Shows per-column details for the current filters.</div>
        </div>
	        <div class="bd">
	          <div class="kv" id="inspector"></div>
	        </div>
	      </div>

	      <div class="panel" id="heteroPanel" style="display:none;">
	        <div class="hd">
	          <div class="left">
	            <span class="badge">L5A heterogeneity</span>
	          </div>
	          <div class="mini" id="heteroNote"></div>
	        </div>
	        <div class="bd">
	          <div class="mini" style="margin-bottom:10px;">
	            Distances are computed on abstract shapes using Levenshtein edit distance. Select a single L5A group (top dropdown) to see details.
	          </div>
	          <div id="heteroTable"></div>
	          <div id="heteroDetails" style="margin-top: 12px;"></div>
	        </div>
	      </div>

	      <div class="panel" id="debugPanel" style="display:none;">
	        <div class="hd">
	          <div class="left">
	            <span class="badge">Debug summary</span>
          </div>
          <div class="mini">Copied from the tool's `*.debug.json` output.</div>
        </div>
        <div class="bd">
          <pre class="mono" id="debugJson" style="margin:0; overflow:auto; max-height: 320px;"></pre>
        </div>
      </div>
    </main>

    <script id="panel-data" type="application/json">{data_json}</script>
    <script>
      const DATA = JSON.parse(document.getElementById("panel-data").textContent);

      const state = {{
        order: "file",
        group: "all",
        search: "",
        showA: true,
        showP: true,
        showSeqRows: false,
        start: 1,
        width: 120,
        maxRows: 200,
        inspectCol: 1,
      }};

      function clamp(n, lo, hi) {{
        return Math.max(lo, Math.min(hi, n));
      }}

      function safeSlice(s, start1, width) {{
        if (!s) return "";
        const s0 = Math.max(0, start1 - 1);
        const e0 = Math.min(s.length, s0 + width);
        return s.slice(s0, e0);
      }}

      function makeRuler(start1, width) {{
        const chars = [];
        for (let i = 0; i < width; i++) {{
          const col = start1 + i;
          chars.push(col % 10 === 0 ? "|" : ".");
        }}
        return chars.join("");
      }}

      function makeTensLabels(start1, width) {{
        // e.g. "10        20        30"
        const chars = new Array(width).fill(" ");
        for (let i = 0; i < width; i++) {{
          const col = start1 + i;
          if (col % 10 === 0) {{
            const label = String(col);
            for (let k = 0; k < label.length; k++) {{
              const p = i - (label.length - 1) + k;
              if (p >= 0 && p < width) chars[p] = label[k];
            }}
          }}
        }}
        return chars.join("");
      }}

      function diffTrack(a, b) {{
        const out = [];
        const n = Math.min(a.length, b.length);
        for (let i = 0; i < n; i++) {{
          out.push(a[i] === b[i] ? " " : "^");
        }}
        return out.join("");
      }}

      function consMaskTrack(mask, start1, width) {{
        if (!mask) return "";
        const chunk = safeSlice(mask, start1, width);
        return chunk.replace(/1/g, "x").replace(/0/g, "!");
      }}

      function computeConsensus(structures, start1, width) {{
        if (!structures.length) return "";
        const out = [];
        for (let i = 0; i < width; i++) {{
          const counts = new Map();
          for (const s of structures) {{
            const idx = start1 - 1 + i;
            if (idx < 0 || idx >= s.length) continue;
            const ch = s[idx];
            counts.set(ch, (counts.get(ch) || 0) + 1);
          }}
          // pick most frequent; tie-break by fixed priority
          const priority = new Map([["(", 4], [")", 3], [".", 2], ["-", 1]]);
          let best = ".";
          let bestCount = -1;
          let bestPrio = -1;
          for (const [ch, c] of counts.entries()) {{
            const p = priority.has(ch) ? priority.get(ch) : 0;
            if (c > bestCount || (c === bestCount && p > bestPrio) || (c === bestCount && p === bestPrio && ch < best)) {{
              best = ch;
              bestCount = c;
              bestPrio = p;
            }}
          }}
          out.push(best);
        }}
        return out.join("");
      }}

      function parseEntries() {{
        return (DATA.entries || []).map(e => ({{
          id: e.id,
          kind: e.kind || "U",
          sampleIndex: e.sampleIndex || 0,
          l5aGroup: e.l5aGroup || 0,
          sourceAnchorId: (e.kind === "A" ? (e.sampleIndex || 0) : (e.sourceAnchorId || 0)),
          structure: e.structure || "",
        }}));
      }}

      const entries = parseEntries();
      const alignmentLength = DATA.alignmentLength || (DATA.anchorSequence || DATA.positiveSequence || "").length || 0;
      const consMask = DATA.consMask || "";
      const columnToOriginal = Array.isArray(DATA.columnToOriginal) ? DATA.columnToOriginal : null;
      const hetero = (DATA.heterogeneity && Array.isArray(DATA.heterogeneity.groups)) ? DATA.heterogeneity : null;

      const groups = Array.from(new Set(entries.map(e => e.l5aGroup))).filter(g => g && g > 0).sort((a,b) => a-b);

      function updateHeader() {{
        document.getElementById("title").textContent = `RNA Ensemble Panel — ${{DATA.sequenceName || "unnamed"}}`;
        document.getElementById("meta").textContent = `alignment_len=${{alignmentLength}} • rows=${{entries.length}}`;
      }}

      function updateGroupSelect() {{
        const sel = document.getElementById("group");
        sel.innerHTML = "";
        const optAll = document.createElement("option");
        optAll.value = "all";
        optAll.textContent = "All groups";
        sel.appendChild(optAll);
        for (const gid of groups) {{
          const opt = document.createElement("option");
          opt.value = String(gid);
          opt.textContent = `L5A_${{gid}}`;
          sel.appendChild(opt);
        }}
        sel.value = state.group;
      }}

      function applyFilters(list) {{
        const q = state.search.trim().toLowerCase();
        const gid = state.group === "all" ? null : Number(state.group);
        return list.filter(e => {{
          if (e.kind === "A" && !state.showA) return false;
          if (e.kind === "P" && !state.showP) return false;
          if (gid !== null && e.l5aGroup !== gid) return false;
          if (q && !e.id.toLowerCase().includes(q)) return false;
          return true;
        }});
      }}

      function sortEntries(list) {{
        if (state.order === "file") return list;
        if (state.order === "anchor") {{
          return [...list].sort((a, b) => {{
            const aKey = a.kind === "A" ? a.sampleIndex : (a.sourceAnchorId || 0);
            const bKey = b.kind === "A" ? b.sampleIndex : (b.sourceAnchorId || 0);
            if (aKey !== bKey) return aKey - bKey;
            if (a.kind !== b.kind) return (a.kind === "A" ? -1 : 1);
            if (a.sampleIndex !== b.sampleIndex) return a.sampleIndex - b.sampleIndex;
            return a.id.localeCompare(b.id);
          }});
        }}
        return [...list].sort((a, b) => {{
          if (a.l5aGroup !== b.l5aGroup) return a.l5aGroup - b.l5aGroup;
          if (a.kind !== b.kind) return (a.kind === "A" ? -1 : 1);
          if (a.sampleIndex !== b.sampleIndex) return a.sampleIndex - b.sampleIndex;
          return a.id.localeCompare(b.id);
        }});
      }}

      function countByKind(list) {{
        let a = 0, p = 0, u = 0;
        for (const e of list) {{
          if (e.kind === "A") a++;
          else if (e.kind === "P") p++;
          else u++;
        }}
        return {{a, p, u}};
      }}

      function renderTracks(filtered) {{
        const tracks = document.getElementById("tracks");
        tracks.innerHTML = "";
        const start1 = state.start;
        const width = state.width;

        const tens = makeTensLabels(start1, width);
        const ruler = makeRuler(start1, width);
        const aSeq = safeSlice(DATA.anchorSequence || "", start1, width);
        const pSeq = safeSlice(DATA.positiveSequence || "", start1, width);
        const diff = diffTrack(aSeq, pSeq);
        const indel = consMaskTrack(consMask, start1, width);

        const aStructs = filtered.filter(e => e.kind === "A").map(e => e.structure);
        const pStructs = filtered.filter(e => e.kind === "P").map(e => e.structure);
        const aCons = computeConsensus(aStructs, start1, width);
        const pCons = computeConsensus(pStructs, start1, width);
        const sDiff = diffTrack(aCons, pCons);

        const add = (label, text) => {{
          const row = document.createElement("div");
          row.className = "track";
          const lbl = document.createElement("div");
          lbl.className = "lbl";
          lbl.textContent = label;
          const pre = document.createElement("pre");
          pre.className = "mono";
          pre.style.margin = "0";
          pre.textContent = text;
          row.appendChild(lbl);
          row.appendChild(pre);
          tracks.appendChild(row);
        }};

        add("col", tens);
        add("", ruler);
        add("anchor seq", aSeq);
        add("positive seq", pSeq);
        add("seq Δ", diff);
        add("ALIMASK", indel ? indel : "(missing)");
        add("A consensus SS", aCons);
        add("P consensus SS", pCons);
        add("SS Δ", sDiff);
      }}

      function renderRows(filtered) {{
        const rowsEl = document.getElementById("rows");
        rowsEl.innerHTML = "";
        const start1 = state.start;
        const width = state.width;

        let shown = 0;
        let lastGroup = null;
        let lastAnchor = null;
        for (const e of filtered) {{
          if (shown >= state.maxRows) break;

          if (state.order === "l5a" && e.l5aGroup !== lastGroup) {{
            lastGroup = e.l5aGroup;
            const groupEntries = filtered.filter(x => x.l5aGroup === lastGroup);
            const cnt = countByKind(groupEntries);
            const gh = document.createElement("div");
            gh.className = "groupHeader";
            const left = document.createElement("div");
            left.className = "name";
            left.textContent = `L5A_${{lastGroup}}`;
            const sub = document.createElement("div");
            sub.className = "sub";
            sub.innerHTML = `<span>anchor=${{cnt.a}}</span><span>positive=${{cnt.p}}</span>`;

            // If debug info is present, attach representative shape preview.
            const dbgGroups = (DATA.debug && Array.isArray(DATA.debug.l5a_groups)) ? DATA.debug.l5a_groups : null;
            if (dbgGroups) {{
              const info = dbgGroups.find(g => Number(g.group_id) === Number(lastGroup));
              if (info && info.representative_shape) {{
                const rep = String(info.representative_shape);
                const preview = rep.length > 80 ? rep.slice(0, 77) + "…" : rep;
                sub.innerHTML += `<span title="${{rep.replaceAll('"', '&quot;')}}">rep=${{preview}}</span>`;
              }}
            }}

            gh.appendChild(left);
            gh.appendChild(sub);
            rowsEl.appendChild(gh);
          }}

          if (state.order === "anchor") {{
            const anchorId = e.kind === "A" ? e.sampleIndex : (e.sourceAnchorId || 0);
            if (anchorId !== lastAnchor) {{
              lastAnchor = anchorId;
              const groupEntries = filtered.filter(x => {{
                const aId = x.kind === "A" ? x.sampleIndex : (x.sourceAnchorId || 0);
                return aId === lastAnchor;
              }});
              const cnt = countByKind(groupEntries);
              const gh = document.createElement("div");
              gh.className = "groupHeader";
              const left = document.createElement("div");
              left.className = "name";
              left.textContent = `Anchor_${{String(lastAnchor).padStart(4, "0")}}`;
              const sub = document.createElement("div");
              sub.className = "sub";
              sub.innerHTML = `<span>anchor=${{cnt.a}}</span><span>positive=${{cnt.p}}</span>`;
              gh.appendChild(left);
              gh.appendChild(sub);
              rowsEl.appendChild(gh);
            }}
          }}

          const row = document.createElement("div");
          row.className = "row " + (e.kind === "A" ? "anchor" : (e.kind === "P" ? "positive" : ""));

          const id = document.createElement("div");
          id.className = "id";
          id.textContent = e.id;

          const textWrap = document.createElement("div");
          textWrap.style.display = "grid";
          textWrap.style.gap = "2px";

          if (state.showSeqRows) {{
            const seq = e.kind === "A" ? safeSlice(DATA.anchorSequence || "", start1, width) : safeSlice(DATA.positiveSequence || "", start1, width);
            const seqPre = document.createElement("pre");
            seqPre.className = "mono";
            seqPre.style.margin = "0";
            seqPre.style.opacity = "0.88";
            seqPre.textContent = seq;
            textWrap.appendChild(seqPre);
          }}

          const ssPre = document.createElement("pre");
          ssPre.className = "mono";
          ssPre.style.margin = "0";
          ssPre.textContent = safeSlice(e.structure, start1, width);
          textWrap.appendChild(ssPre);

          row.appendChild(id);
          row.appendChild(textWrap);
          rowsEl.appendChild(row);
          shown++;
        }}

        if (filtered.length > shown) {{
          const more = document.createElement("div");
          more.className = "mini";
          more.textContent = `Showing ${{shown}} / ${{filtered.length}} rows. Increase “Rows shown” to see more.`;
          rowsEl.appendChild(more);
        }}
      }}

      function findPrevIndel(col1) {{
        if (!consMask) return null;
        for (let c = col1 - 1; c >= 1; c--) {{
          if (consMask[c - 1] === "0") return c;
        }}
        return null;
      }}

      function findNextIndel(col1) {{
        if (!consMask) return null;
        for (let c = col1 + 1; c <= consMask.length; c++) {{
          if (consMask[c - 1] === "0") return c;
        }}
        return null;
      }}

      function opMatchesPos(op, pos1) {{
        if (!op || typeof op !== "object") return false;
        if (Number(op.left_1based) === pos1) return true;
        if (op.right_1based !== null && Number(op.right_1based) === pos1) return true;
        return false;
      }}

      function updateInspector(filtered) {{
        const col1 = clamp(state.inspectCol, 1, alignmentLength || 1);
        const orig = columnToOriginal ? columnToOriginal[col1 - 1] : null;
        const mask = consMask ? consMask[col1 - 1] : null;
        const aBase = (DATA.anchorSequence || "")[col1 - 1] || "";
        const pBase = (DATA.positiveSequence || "")[col1 - 1] || "";

        const aCounts = {{"(":0, ")":0, ".":0, "-":0, other:0}};
        const pCounts = {{"(":0, ")":0, ".":0, "-":0, other:0}};
        for (const e of filtered) {{
          const ch = (e.structure || "")[col1 - 1] || "";
          const tgt = e.kind === "P" ? pCounts : aCounts;
          if (ch === "(") tgt["("]++; else if (ch === ")") tgt[")"]++; else if (ch === ".") tgt["."]++; else if (ch === "-") tgt["-"]++; else if (ch) tgt.other++;
        }}

        let matchingOps = [];
        if (orig !== null && DATA.debug && Array.isArray(DATA.debug.global_edit_script)) {{
          matchingOps = DATA.debug.global_edit_script.filter(op => opMatchesPos(op, Number(orig)));
        }}

        const kv = [
          ["alignment column", String(col1)],
          ["original position", orig === null ? "(inserted)" : String(orig)],
          ["ALIMASK", mask === null ? "(missing)" : (mask === "1" ? "1 (shared)" : "0 (indel column)")],
          ["anchor base", aBase || "(out of range)"],
          ["positive base", pBase || "(out of range)"],
          ["SS dist (anchor)", `(${{aCounts["("]}}) )(${{aCounts[")"]}}) .(${{aCounts["."]}}) -(${{aCounts["-"]}}) other(${{aCounts.other}})`],
          ["SS dist (positive)", `(${{pCounts["("]}}) )(${{pCounts[")"]}}) .(${{pCounts["."]}}) -(${{pCounts["-"]}}) other(${{pCounts.other}})`],
        ];
        if (matchingOps.length) {{
          kv.push(["edit script ops", JSON.stringify(matchingOps, null, 2)]);
        }}

        const el = document.getElementById("inspector");
        el.innerHTML = "";
        for (const [k, v] of kv) {{
          const dk = document.createElement("div");
          dk.className = "k";
          dk.textContent = k;
          const dv = document.createElement("div");
          dv.className = "v";
          dv.textContent = v;
          el.appendChild(dk);
          el.appendChild(dv);
        }}
      }}

      function hueForDistance(d, maxD) {{
        if (!maxD || maxD <= 0) return 140;
        const t = Math.min(1, Math.max(0, d / maxD));
        // 140 (green) → 10 (red)
        return 140 - t * 130;
      }}

      function makeHistBar(hist) {{
        const bar = document.createElement("div");
        bar.className = "histbar";
        if (!hist || !hist.length) {{
          const s = document.createElement("span");
          s.style.width = "100%";
          s.style.background = "rgba(255,255,255,0.06)";
          bar.appendChild(s);
          return bar;
        }}
        const total = hist.reduce((acc, h) => acc + (h.weight || 0), 0) || 1;
        const maxD = Math.max(...hist.map(h => h.distance || 0));
        for (const h of hist) {{
          const span = document.createElement("span");
          const w = (h.weight || 0);
          span.style.width = `${{100 * w / total}}%`;
          const hue = hueForDistance(h.distance || 0, maxD);
          span.style.background = `hsl(${{hue}}, 78%, 50%)`;
          span.title = `d=${{h.distance}} weight=${{w}}`;
          bar.appendChild(span);
        }}
        return bar;
      }}

      function fmt(n, digits=2) {{
        if (n === null || n === undefined || Number.isNaN(Number(n))) return "-";
        return Number(n).toFixed(digits);
      }}

      function fmtInt(n) {{
        if (n === null || n === undefined || Number.isNaN(Number(n))) return "-";
        return String(Number(n));
      }}

      function renderHeterogeneity() {{
        if (!hetero) return;
        const panel = document.getElementById("heteroPanel");
        panel.style.display = "";
        const note = document.getElementById("heteroNote");
        note.textContent = `shape_level=${{hetero.shapeLevel}} • shape_method=${{hetero.shapeMethod}}`;

        const wantGid = state.group === "all" ? null : Number(state.group);
        const rows = hetero.groups
          .filter(g => g && (wantGid === null || Number(g.l5aGroup) === wantGid))
          .sort((a, b) => Number(a.l5aGroup) - Number(b.l5aGroup));

        const tableWrap = document.getElementById("heteroTable");
        tableWrap.innerHTML = "";
        const tbl = document.createElement("table");
        const thead = document.createElement("thead");
        const hr = document.createElement("tr");
        for (const h of ["L5A", "Anchor (n, mean, p90)", "Anchor hist", "Positive→Anchor centroid (n, mean, p90)", "Pos→A hist", "Centroid preview"]) {{
          const th = document.createElement("th");
          th.textContent = h;
          hr.appendChild(th);
        }}
        thead.appendChild(hr);
        tbl.appendChild(thead);
        const tbody = document.createElement("tbody");

        for (const g of rows) {{
          const tr = document.createElement("tr");
          const gid = Number(g.l5aGroup);
          const a = g.anchor;
          const p = g.positive;
          const aShape = a && a.shapeSummary ? a.shapeSummary : null;
          const pToA = p && p.toAnchorCentroid ? p.toAnchorCentroid : null;

          const td0 = document.createElement("td");
          td0.textContent = `L5A_${{gid}}`;
          tr.appendChild(td0);

          const td1 = document.createElement("td");
          if (aShape) {{
            td1.innerHTML = `<div><span class="badge">n=${{fmtInt(a.total)}}</span> <span class="badge">uniq_struct=${{fmtInt(a.uniqueStructures)}}</span></div>` +
              `<div class="mini">mean=${{fmt(aShape.weightedMeanDistance)}} p90=${{fmtInt(aShape.weightedP90Distance)}}</div>`;
          }} else {{
            td1.textContent = "-";
          }}
          tr.appendChild(td1);

          const td2 = document.createElement("td");
          td2.appendChild(makeHistBar(aShape ? aShape.histogram : null));
          tr.appendChild(td2);

          const td3 = document.createElement("td");
          if (pToA) {{
            td3.innerHTML = `<div><span class="badge">n=${{fmtInt(pToA.total)}}</span></div>` +
              `<div class="mini">mean=${{fmt(pToA.weightedMeanDistance)}} p90=${{fmtInt(pToA.weightedP90Distance)}}</div>`;
          }} else {{
            td3.textContent = "-";
          }}
          tr.appendChild(td3);

          const td4 = document.createElement("td");
          td4.appendChild(makeHistBar(pToA ? pToA.histogram : null));
          tr.appendChild(td4);

          const td5 = document.createElement("td");
          const centroid = aShape ? (aShape.centroidShape || "") : "";
          const dbgRep = g.debugRepresentativeShape || "";
          const preview = document.createElement("div");
          preview.className = "shapePreview";
          preview.title = centroid;
          preview.textContent = centroid ? centroid : "(no centroid)";
          td5.appendChild(preview);
          const sub = document.createElement("div");
          sub.className = "mini";
          const method = aShape ? (aShape.centroidMethod || "") : "";
          if (dbgRep && centroid && dbgRep !== centroid) {{
            sub.textContent = `centroid=${{method}} • debug_rep≠centroid`;
            sub.style.color = "var(--warn)";
          }} else {{
            sub.textContent = method ? `centroid=${{method}}` : "";
          }}
          td5.appendChild(sub);
          tr.appendChild(td5);

          tr.style.cursor = "pointer";
          tr.addEventListener("click", () => {{
            const sel = document.getElementById("group");
            sel.value = String(gid);
            state.group = String(gid);
            render();
          }});

          tbody.appendChild(tr);
        }}

        tbl.appendChild(tbody);
        tableWrap.appendChild(tbl);

        const details = document.getElementById("heteroDetails");
        details.innerHTML = "";
        if (wantGid !== null) {{
          const g = rows[0];
          if (g) {{
            const a = g.anchor && g.anchor.shapeSummary ? g.anchor.shapeSummary : null;
            const p = g.positive && g.positive.shapeSummary ? g.positive.shapeSummary : null;
            const cardWrap = document.createElement("div");
            cardWrap.className = "detailsGrid";

            const mkCard = (title, sum) => {{
              const c = document.createElement("div");
              c.className = "detailsCard";
              const h = document.createElement("div");
              h.style.display = "flex";
              h.style.justifyContent = "space-between";
              h.style.alignItems = "center";
              h.style.gap = "8px";
              const t = document.createElement("div");
              t.textContent = title;
              t.style.fontWeight = "650";
              const b = document.createElement("div");
              b.className = "mini";
              b.textContent = sum ? `unique_shapes=${{sum.uniqueShapes}} entropy=${{fmt(sum.entropyBits)}}` : "";
              h.appendChild(t);
              h.appendChild(b);
              c.appendChild(h);

              if (!sum) {{
                const m = document.createElement("div");
                m.className = "mini";
                m.textContent = "No data.";
                c.appendChild(m);
                return c;
              }}

              const pre = document.createElement("pre");
              pre.className = "mono";
              pre.style.margin = "8px 0 0 0";
              const top = (sum.topShapes || []).map(s => `w=${{String(s.weight).padStart(3,' ')}} d=${{String(s.distance).padStart(2,' ')}}  ${{s.shape}}`).join("\\n");
              const outs = (sum.outliers || []).map(s => `w=${{String(s.weight).padStart(3,' ')}} d=${{String(s.distance).padStart(2,' ')}}  ${{s.shape}}`).join("\\n");
              pre.textContent = `centroid: ${{sum.centroidShape}}\\n\\nTop shapes (by weight):\\n${{top}}\\n\\nOutliers (by distance):\\n${{outs}}`;
              c.appendChild(pre);
              return c;
            }};

            cardWrap.appendChild(mkCard("Anchor shapes", a));
            cardWrap.appendChild(mkCard("Positive shapes", p));
            details.appendChild(cardWrap);
          }}
        }}
      }}

      function render() {{
        state.start = clamp(state.start, 1, Math.max(1, alignmentLength - state.width + 1));
        state.width = clamp(state.width, 20, Math.max(20, alignmentLength || 20));
        state.maxRows = clamp(state.maxRows, 10, 5000);
        state.inspectCol = clamp(state.inspectCol, 1, Math.max(1, alignmentLength));

        const orderAnchorBtn = document.getElementById("orderAnchorBtn");
        const orderBtn = document.getElementById("orderBtn");
        const resetOrderBtn = document.getElementById("resetOrderBtn");
        orderAnchorBtn.classList.remove("primary");
        orderBtn.classList.remove("primary");
        resetOrderBtn.classList.remove("primary");
        if (state.order === "anchor") {{
          orderAnchorBtn.classList.add("primary");
        }} else if (state.order === "l5a") {{
          orderBtn.classList.add("primary");
        }} else {{
          resetOrderBtn.classList.add("primary");
        }}

        const filtered = sortEntries(applyFilters(entries));
        renderTracks(filtered);
        renderRows(filtered);
        updateInspector(filtered);
        renderHeterogeneity();

        const cntAll = countByKind(filtered);
        document.getElementById("counts").textContent = `shown: anchor=${{cntAll.a}} positive=${{cntAll.p}}`;
        document.getElementById("groupsBadge").textContent = `groups: ${{groups.length || 0}}`;
        document.getElementById("windowBadge").textContent = `window: ${{state.start}}..${{Math.min(alignmentLength, state.start + state.width - 1)}}`;

        document.getElementById("hint").textContent = consMask ? "Tip: use Prev/Next indel to hop between edited columns (ALIMASK=0)." : "Tip: mapping JSON missing ALIMASK/cons_mask.";
      }}

      function init() {{
        updateHeader();
        updateGroupSelect();

        // Defaults
        document.getElementById("start").value = String(state.start);
        document.getElementById("width").value = String(state.width);
        document.getElementById("maxRows").value = String(state.maxRows);
        document.getElementById("inspectCol").value = String(state.inspectCol);

        document.getElementById("search").addEventListener("input", (e) => {{
          state.search = e.target.value || "";
          render();
        }});

        document.getElementById("group").addEventListener("change", (e) => {{
          state.group = e.target.value || "all";
          render();
        }});

        document.getElementById("orderBtn").addEventListener("click", () => {{
          state.order = "l5a";
          render();
        }});
        document.getElementById("orderAnchorBtn").addEventListener("click", () => {{
          state.order = "anchor";
          render();
        }});
        document.getElementById("resetOrderBtn").addEventListener("click", () => {{
          state.order = "file";
          render();
        }});

        document.getElementById("prevWin").addEventListener("click", () => {{
          state.start = clamp(state.start - state.width, 1, alignmentLength);
          document.getElementById("start").value = String(state.start);
          render();
        }});
        document.getElementById("nextWin").addEventListener("click", () => {{
          state.start = clamp(state.start + state.width, 1, alignmentLength);
          document.getElementById("start").value = String(state.start);
          render();
        }});

        document.getElementById("start").addEventListener("change", (e) => {{
          state.start = Number(e.target.value || 1);
          render();
        }});
        document.getElementById("width").addEventListener("change", (e) => {{
          state.width = Number(e.target.value || 120);
          render();
        }});
        document.getElementById("maxRows").addEventListener("change", (e) => {{
          state.maxRows = Number(e.target.value || 200);
          render();
        }});

        document.getElementById("showA").addEventListener("change", (e) => {{
          state.showA = !!e.target.checked;
          render();
        }});
        document.getElementById("showP").addEventListener("change", (e) => {{
          state.showP = !!e.target.checked;
          render();
        }});
        document.getElementById("showSeqRows").addEventListener("change", (e) => {{
          state.showSeqRows = !!e.target.checked;
          render();
        }});

        document.getElementById("inspectCol").addEventListener("change", (e) => {{
          state.inspectCol = Number(e.target.value || 1);
          render();
        }});

        document.getElementById("jumpIndelPrev").addEventListener("click", () => {{
          const prev = findPrevIndel(state.inspectCol);
          if (prev !== null) {{
            state.inspectCol = prev;
            document.getElementById("inspectCol").value = String(state.inspectCol);
            // auto-window around it
            if (state.inspectCol < state.start || state.inspectCol >= state.start + state.width) {{
              state.start = clamp(state.inspectCol - Math.floor(state.width / 2), 1, Math.max(1, alignmentLength - state.width + 1));
              document.getElementById("start").value = String(state.start);
            }}
            render();
          }}
        }});
        document.getElementById("jumpIndelNext").addEventListener("click", () => {{
          const next = findNextIndel(state.inspectCol);
          if (next !== null) {{
            state.inspectCol = next;
            document.getElementById("inspectCol").value = String(state.inspectCol);
            if (state.inspectCol < state.start || state.inspectCol >= state.start + state.width) {{
              state.start = clamp(state.inspectCol - Math.floor(state.width / 2), 1, Math.max(1, alignmentLength - state.width + 1));
              document.getElementById("start").value = String(state.start);
            }}
            render();
          }}
        }});

        // Optional debug panel
        if (DATA.debug) {{
          const dbgPanel = document.getElementById("debugPanel");
          dbgPanel.style.display = "";
          document.getElementById("debugJson").textContent = JSON.stringify(DATA.debug, null, 2);
        }}

        render();
      }}

      init();
    </script>
  </body>
</html>
"""


def write_output_index(output_dir: Path, panels: Iterable[Path]) -> Path:
    panel_list = sorted(panels, key=lambda p: p.name.lower())
    items = "\n".join(
        f'<li><a href="{p.name}">{p.stem}</a></li>' for p in panel_list
    )
    html = f"""<!doctype html>
<html lang="en">
  <head>
    <meta charset="utf-8" />
    <meta name="viewport" content="width=device-width, initial-scale=1" />
    <title>RNA Ensemble Panels</title>
    <style>
      body {{
        font-family: system-ui, -apple-system, Segoe UI, Roboto, Helvetica, Arial;
        margin: 24px;
        max-width: 900px;
      }}
      code {{ font-family: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, "Liberation Mono", "Courier New", monospace; }}
    </style>
  </head>
  <body>
    <h1>RNA Ensemble Panels</h1>
    <p>Open a per-sequence panel below. Tip: the panel works from <code>file://</code> without a local server.</p>
    <ul>
      {items}
    </ul>
  </body>
</html>
"""
    index_path = output_dir / "index.html"
    index_path.write_text(html, encoding="utf-8")
    return index_path


def generate_panels_in_output_dir(output_dir: Path) -> List[Path]:
    panels: List[Path] = []
    for sto_path in sorted(output_dir.glob("*.sto")):
        base = sto_path.stem
        mapping_path = output_dir / f"{base}.mapping.json"
        debug_path = output_dir / f"{base}.debug.json"
        reps_path = output_dir / f"{base}.representatives.json"
        panel_data = build_panel_data_from_files(
            sto_path=sto_path,
            mapping_path=mapping_path if mapping_path.exists() else None,
            debug_path=debug_path if debug_path.exists() else None,
            representatives_path=reps_path if reps_path.exists() else None,
        )
        out_path = output_dir / f"{base}.panel.html"
        write_html_panel(out_path, panel_data)
        panels.append(out_path)
    return panels


def _main(argv: Optional[List[str]] = None) -> int:
    parser = argparse.ArgumentParser(
        prog="rna-ensemble-html-panel",
        description="Generate self-contained HTML panels from an output directory of *.sto files.",
    )
    parser.add_argument(
        "--output-dir",
        type=str,
        default="output",
        help="Directory containing *.sto and matching *.mapping.json files.",
    )
    args = parser.parse_args(argv)

    output_dir = Path(args.output_dir)
    if not output_dir.exists():
        raise SystemExit(f"Output dir not found: {output_dir}")
    panels = generate_panels_in_output_dir(output_dir)
    if panels:
        write_output_index(output_dir, panels)
    return 0


if __name__ == "__main__":
    raise SystemExit(_main())
