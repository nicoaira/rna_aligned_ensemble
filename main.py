#!/usr/bin/env python3
from __future__ import annotations

import json
import logging
from pathlib import Path
import sys

from config.cli_parser import parse_arguments
from core.alignment import write_mapping_json, write_stockholm
from core.html_panel import build_panel_data_from_files, write_html_panel, write_output_index
from core.io import ensure_records
from core.pipeline import generate_ensemble_for_sequence


def _setup_logging(debug: bool) -> None:
    level = logging.DEBUG if debug else logging.INFO
    logging.basicConfig(
        level=level,
        format="%(asctime)s %(levelname)s %(message)s",
    )


def main() -> int:
    args = parse_arguments()
    _setup_logging(args.debug)
    logger = logging.getLogger(__name__)

    records = ensure_records(args.input, args.sequence)
    if not records:
        logger.error("No sequences found.")
        return 1

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    panels = []
    for record in records:
        logger.info("Processing %s", record.name)
        result = generate_ensemble_for_sequence(record, args)

        sto_path = output_dir / f"{record.name}.sto"
        mapping_path = output_dir / f"{record.name}.mapping.json"
        reps_path = output_dir / f"{record.name}.representatives.json"
        debug_path = output_dir / f"{record.name}.debug.json"

        anchor_n = len(result.anchor_structures_aligned)
        pos_n = len(result.positive_structures_aligned)
        if len(result.anchor_group_ids) != anchor_n:
            raise RuntimeError("anchor_group_ids length mismatch")
        if len(result.positive_group_ids) != pos_n:
            raise RuntimeError("positive_group_ids length mismatch")
        if len(result.positive_source_anchor_ids) != pos_n:
            raise RuntimeError("positive_source_anchor_ids length mismatch")
        ids = (
            [
                f"{record.name}_A_{i+1:04d}_L5A_{result.anchor_group_ids[i]}"
                for i in range(anchor_n)
            ]
            + [
                f"{record.name}_P_{i+1:04d}_L5A_{result.positive_group_ids[i]}_A_{result.positive_source_anchor_ids[i]:04d}"
                for i in range(pos_n)
            ]
        )
        sequences = (
            [result.anchor_sequence_aligned] * anchor_n
            + [result.positive_sequence_aligned] * pos_n
        )
        structures = result.anchor_structures_aligned + result.positive_structures_aligned

        write_stockholm(
            sto_path,
            sequences=sequences,
            structures=structures,
            ids=ids,
            cons_mask=result.cons_mask,
        )
        write_mapping_json(
            mapping_path,
            sequences=sequences,
            structures=structures,
            ids=ids,
            cons_mask=result.cons_mask,
            column_to_original=result.column_to_original,
        )

        if result.representatives:
            reps_data = [
                {
                    "shape": rep.shape,
                    "structure": rep.structure,
                    "energy": rep.energy,
                    "weight": rep.weight,
                }
                for rep in result.representatives
            ]
            with reps_path.open("w", encoding="utf-8") as handle:
                json.dump(reps_data, handle, indent=2)

        if result.debug_info:
            with debug_path.open("w", encoding="utf-8") as handle:
                json.dump(result.debug_info, handle, indent=2)

        if args.html_panel:
            panel_data = build_panel_data_from_files(
                sto_path=sto_path,
                mapping_path=mapping_path if mapping_path.exists() else None,
                debug_path=debug_path if debug_path.exists() else None,
                representatives_path=reps_path if reps_path.exists() else None,
            )
            panel_path = output_dir / f"{record.name}.panel.html"
            write_html_panel(panel_path, panel_data)
            panels.append(panel_path)

    if args.html_panel and panels:
        write_output_index(output_dir, panels)

    logger.info("Done.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
