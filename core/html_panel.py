from __future__ import annotations

import argparse
from dataclasses import dataclass
import json
from pathlib import Path
import re
from typing import Any, Dict, Iterable, List, Optional, Tuple


@dataclass(frozen=True)
class PanelEntry:
    seq_id: str
    kind: str  # "A" (anchor) or "P" (positive) or "U"
    sample_index: int
    l5a_group_id: int
    structure: str


_ID_RE = re.compile(r"^(?P<name>.+)_(?P<kind>A|P)_(?P<idx>\\d+)_L5A_(?P<gid>\\d+)$")


def _parse_panel_id(seq_id: str) -> Tuple[str, int, int]:
    match = _ID_RE.match(seq_id)
    if not match:
        return "U", 0, 0
    kind = match.group("kind")
    sample_index = int(match.group("idx"))
    group_id = int(match.group("gid"))
    return kind, sample_index, group_id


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
        kind, _idx, _gid = _parse_panel_id(seq_id)
        seq = seq_by_id.get(seq_id, "")
        if kind == "A" and not anchor_seq:
            anchor_seq = seq
        if kind == "P" and not positive_seq:
            positive_seq = seq
        if anchor_seq and positive_seq:
            break

    entries: List[PanelEntry] = []
    for seq_id in row_order:
        kind, idx, gid = _parse_panel_id(seq_id)
        entries.append(
            PanelEntry(
                seq_id=seq_id,
                kind=kind,
                sample_index=idx,
                l5a_group_id=gid,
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
                "structure": e.structure,
            }
            for e in entries
        ],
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
          structure: e.structure || "",
        }}));
      }}

      const entries = parseEntries();
      const alignmentLength = DATA.alignmentLength || (DATA.anchorSequence || DATA.positiveSequence || "").length || 0;
      const consMask = DATA.consMask || "";
      const columnToOriginal = Array.isArray(DATA.columnToOriginal) ? DATA.columnToOriginal : null;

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

      function render() {{
        state.start = clamp(state.start, 1, Math.max(1, alignmentLength - state.width + 1));
        state.width = clamp(state.width, 20, Math.max(20, alignmentLength || 20));
        state.maxRows = clamp(state.maxRows, 10, 5000);
        state.inspectCol = clamp(state.inspectCol, 1, Math.max(1, alignmentLength));

        const orderBtn = document.getElementById("orderBtn");
        const resetOrderBtn = document.getElementById("resetOrderBtn");
        if (state.order === "l5a") {{
          orderBtn.classList.add("primary");
          resetOrderBtn.classList.remove("primary");
        }} else {{
          resetOrderBtn.classList.add("primary");
          orderBtn.classList.remove("primary");
        }}

        const filtered = sortEntries(applyFilters(entries));
        renderTracks(filtered);
        renderRows(filtered);
        updateInspector(filtered);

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
