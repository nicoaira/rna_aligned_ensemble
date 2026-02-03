from __future__ import annotations

import subprocess
from collections import Counter
from typing import Dict, List, Optional, Tuple

from .dotbracket import is_dot_bracket
from .types import EnsembleEntry


def _parse_energy(token: str) -> Optional[float]:
    cleaned = token.strip().strip("()")
    try:
        return float(cleaned)
    except ValueError:
        return None


def run_rnasubopt(sequence: str, num_samples: int) -> List[Tuple[str, Optional[float]]]:
    """Run RNAsubopt -p N and return list of (structure, energy)."""
    proc = subprocess.run(
        ["RNAsubopt", "-p", str(num_samples)],
        input=sequence + "\n",
        text=True,
        capture_output=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"RNAsubopt failed: {proc.stderr.strip()}")

    structures: List[Tuple[str, Optional[float]]] = []
    for line in proc.stdout.splitlines():
        parts = line.split()
        if not parts:
            continue
        struct = parts[0]
        if not is_dot_bracket(struct):
            continue
        if any(ch in "ACGTUacgtu" for ch in struct):
            continue
        energy = None
        if len(parts) > 1:
            energy = _parse_energy(parts[1])
        structures.append((struct, energy))
    return structures


def count_structures(entries: List[Tuple[str, Optional[float]]]) -> Tuple[Dict[str, int], Dict[str, Optional[float]]]:
    counts = Counter(struct for struct, _ in entries)
    energy_map: Dict[str, Optional[float]] = {}
    for struct, energy in entries:
        if struct not in energy_map or (energy is not None and (energy_map[struct] is None or energy < energy_map[struct])):
            energy_map[struct] = energy
    return counts, energy_map
