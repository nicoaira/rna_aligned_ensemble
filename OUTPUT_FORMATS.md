# Output File Formats

Each input sequence produces a Stockholm file and a mapping JSON. Optional
representative structures are written when clustering is enabled.

---

## 1. Stockholm (`.sto`)

```
# STOCKHOLM 1.0
<sequence_id>    <aligned_sequence>
#=GR <sequence_id> SS <aligned_structure>
#=GC ALIMASK <alignment_mask>
#=GC RF <reference_mask>
//
```

| Element | Description |
|---------|-------------|
| Aligned sequence | Anchor and positive sequences in a shared coordinate system, using `-` for insertions/deletions |
| `#=GR ... SS` | Dot‑bracket structure aligned to the sequence |
| `#=GC ALIMASK` | `1` if the column maps to an original position present in both (no indel), `0` if it is an insertion/deletion column |
| `#=GC RF` | Stockholm reference mask derived from `ALIMASK` (`x` = reference/original column, `.` = indel column) |

---

## 2. Mapping JSON (`.mapping.json`)

```
{
  "column_to_original": [1, 2, null, 3, ...],
  "sequences": {
    "seq_0001": {
      "5-paired": { "6": 6, "7": 7, ... },
      "3-paired": { "18": 18, ... },
      "unpaired": { "45": 42, ... },
      "unaligned-5-paired": { ... },
      "unaligned-3-paired": { ... },
      "unaligned-unpaired": { ... }
    }
  }
}
```

### Mapping Logic

- **Keys**: 1‑based alignment column index
- **Values**: 1‑based position in the sequence (counting only non‑gap characters)
- **column_to_original**: alignment column → original position (1‑based), `null` if the column is an insertion

Categories split positions by structural symbol and conservation state (from
`#=GC ALIMASK` / `cons_mask`).

---

## 3. Representatives (`.representatives.json`, optional)

When clustering is enabled (`--cluster-threshold` or `--max-clusters`), the tool
emits a JSON list of representative structures:

```
[
  {
    "shape": "((...))",
    "structure": "((..((...))..))",
    "energy": -12.4,
    "weight": 47
  }
]
```
