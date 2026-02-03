from __future__ import annotations

from typing import Iterable, List

from .types import SequenceRecord


def normalize_sequence(seq: str) -> str:
    return "".join(seq.split()).replace("T", "U").upper()


def read_fasta(path: str) -> List[SequenceRecord]:
    records: List[SequenceRecord] = []
    name = None
    seq_chunks: List[str] = []
    with open(path, "r", encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append(
                        SequenceRecord(name=name, sequence=normalize_sequence("".join(seq_chunks)))
                    )
                name = line[1:].strip() or f"sequence_{len(records)+1}"
                seq_chunks = []
            else:
                seq_chunks.append(line)
        if name is not None:
            records.append(
                SequenceRecord(name=name, sequence=normalize_sequence("".join(seq_chunks)))
            )
    return records


def ensure_records(fasta_path: str | None, sequence: str | None) -> List[SequenceRecord]:
    if fasta_path:
        return read_fasta(fasta_path)
    if sequence:
        return [SequenceRecord(name="sequence_1", sequence=normalize_sequence(sequence))]
    return []
