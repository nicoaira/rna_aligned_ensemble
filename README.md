# RNA Ensemble Generator

Generate a matched RNA structure ensemble from an RNAsubopt sample by:

1. Grouping structures into **L5A families** by fuzzy clustering of Level‑5 abstract shapes.
2. Selecting conserved base pairs within each shape group.
3. Applying a **single global edit script** (insertions/deletions) that is
   compatible across all groups.
4. Mutating fully conserved paired/unpaired sites after structural edits.
5. Emitting a Stockholm alignment plus a mapping JSON.

This repository is a fresh implementation built from the legacy codebase for
structure‑aware editing and alignment output.

## Requirements

- **RNAsubopt** in `PATH` (ViennaRNA)
- Optional: ViennaRNA Python bindings (`viennarna`) for exact abstract shapes
  and energy evaluation.
- Optional: SciPy for hierarchical clustering of abstract shapes.

## Install

```bash
pip install -r requirements.txt
```

## Usage

Single sequence:

```bash
python main.py \
  --sequence GGGGGAUUAGCUCAAAUGGUAGAGCGCUCGCUUAGCAUGCGAGAGGUAGCGGGAUCGAUGCCCGCAUCCUCCA \
  --num-samples 500 \
  --pair-insert 2 \
  --pair-delete 1 \
  --unpaired-insert 3 \
  --unpaired-delete 2 \
  --output-dir output
```

FASTA input:

```bash
python main.py --input sequences.fasta --num-samples 500 --output-dir output
```

### Exact vs fuzzy L5A groups

By default, the tool clusters Level‑5 abstract shapes into a small number of
fuzzy families (`--l5a-fuzzy-clusters 5`) for more stable group definitions on
long RNAs.

To disable fuzzy clustering and use exact L5A strings as groups:

```bash
python main.py --input sequences.fasta --l5a-fuzzy-clusters 0
```

### Dropping Rare L5A Groups

By default, the tool keeps only the most abundant L5A groups until they cover
90% of the sampled structures (`--l5a-keep-fraction 0.90`).

To keep all groups:

```bash
python main.py --input sequences.fasta --l5a-keep-fraction 1.0
```

### Representative selection (optional)

Enable clustering of abstract shapes and output representative structures:

```bash
python main.py --input sequences.fasta --cluster-threshold 2.0
```

## Output

For each input sequence, the tool writes:

- `<name>.sto` — Stockholm file with aligned sequences and per‑structure dot‑bracket
- `<name>.mapping.json` — column → sequence‑position mapping with conserved vs unaligned categories
- `<name>.representatives.json` — optional representative structures (when clustering is enabled)
- `<name>.panel.html` — optional self-contained HTML viewer (enable with `--html-panel`)

See `OUTPUT_FORMATS.md` for details.

### HTML debug panel

Generate panels during a run:

```bash
python main.py --input sequences.fasta --output-dir output --html-panel
```

Or generate panels from an existing output directory:

```bash
python -m core.html_panel --output-dir output
```

Then open `output/index.html` in your browser.
