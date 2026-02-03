# Output File Formats

The RNA alignment generator saves results in **4 output files**:

---

## 1. Stockholm Format (`.sto`) - Per-alignment files

Located in `alignments/alignment_XXXXX.sto`:

```
# STOCKHOLM 1.0
<sequence_id>    <aligned_sequence_with_gaps>
#=GR <sequence_id> SS <aligned_structure>
#=GC CONS <conservation_mask>
//
```

| Element | Description |
|---------|-------------|
| Aligned sequences | Gap character `-` marks insertions/deletions relative to the common ancestor |
| Structure annotations (`#=GR ... SS`) | Dot-bracket notation aligned to the sequence (`.` = unpaired, `(` = 5' paired, `)` = 3' paired) |
| Conservation mask (`#=GC CONS`) | Binary string where `1` = conserved column from root, `0` = non-conserved |

---

## 2. FASTA Format (`.fasta`) - Per-alignment files

Located in `alignments/alignment_XXXXX.fasta`:

Simple multi-FASTA with aligned sequences (gaps included):

```
>sequence_id
<aligned_sequence_with_gaps>
```

---

## 3. Dataset TSV (`alignment_dataset.tsv`)

Tab-separated file with **ungapped** sequences and their structures:

| Column | Description |
|--------|-------------|
| `alignment_id` | `alignment_1`, `alignment_2`, ... |
| `sequence_id` | Global sequence counter |
| `binary_code` | Tree path code (e.g., `000101` = left-left-left-right-left-right) |
| `sequence` | Raw RNA sequence (no gaps) |
| `structure` | Dot-bracket structure (no gaps) |

---

## 4. Conserved Mapping JSON (`alignment_conserved_mapping.json`)

Maps **alignment column positions → sequence positions** for conserved/non-conserved bases:

```json
{
  "alignment_1": {
    "rna_1": {
      "5-paired": { "6": 6, "7": 7, ... },
      "3-paired": { "18": 18, ... },
      "unpaired": { "45": 42, ... },
      "unaligned-5-paired": { ... },
      "unaligned-3-paired": { ... },
      "unaligned-unpaired": { ... }
    },
    "rna_2": { ... }
  }
}
```

### Mapping Logic

- **Keys**: 1-based alignment column index
- **Values**: 1-based sequence position (counting only non-gap characters)

### Categories

Positions are split by structure type and conservation status:

| Category | Description |
|----------|-------------|
| `5-paired` | Conserved opening brackets `(` |
| `3-paired` | Conserved closing brackets `)` |
| `unpaired` | Conserved dots `.` |
| `unaligned-5-paired` | Non-conserved opening brackets `(` |
| `unaligned-3-paired` | Non-conserved closing brackets `)` |
| `unaligned-unpaired` | Non-conserved dots `.` |

Conservation is determined by the `#=GC CONS` line in the Stockholm file (`1` = conserved, `0` = non-conserved).

This mapping allows tracing which positions in each RNA sequence correspond to structurally conserved regions of the multiple sequence alignment.

---

## Metadata (`metadata.json`)

JSON file containing generation parameters, dataset statistics, timestamp, and run configuration.
