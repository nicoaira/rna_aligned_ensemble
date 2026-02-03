from __future__ import annotations

try:  # Optional ViennaRNA python bindings
    import RNA  # type: ignore
except ModuleNotFoundError:  # pragma: no cover
    RNA = None


def evaluate_structure_energy(sequence: str, structure: str):
    if RNA is None:
        return None
    try:
        try:
            fc = RNA.fold_compound(sequence, None, RNA.OPTION_EVAL_ONLY)
        except Exception:
            fc = RNA.fold_compound(sequence)
        return float(fc.eval_structure(structure))
    except Exception:
        return None
