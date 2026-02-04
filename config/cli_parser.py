"""
Command-line interface for the RNA ensemble generator.
"""

from __future__ import annotations

import argparse


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        prog="rna_ensemble_generator",
        description=(
            "Generate a matched RNA ensemble by clustering RNAsubopt samples into "
            "Level-5 abstract shapes, selecting representative structures, and applying "
            "global, compatibility-safe structural edits."
        ),
    )

    input_group = parser.add_argument_group("Input")
    input_group.add_argument(
        "-i",
        "--input",
        type=str,
        help="Input FASTA file with one or more sequences.",
    )
    input_group.add_argument(
        "-s",
        "--sequence",
        type=str,
        help="Single RNA sequence (if no FASTA provided).",
    )
    input_group.add_argument(
        "-n",
        "--num-samples",
        type=int,
        default=500,
        help="Number of structures to sample from RNAsubopt (-p N).",
    )

    consensus_group = parser.add_argument_group("Consensus & Shapes")
    consensus_group.add_argument(
        "--consensus-threshold",
        type=float,
        default=90.0,
        help="Percent threshold for conserved pairs within each L5A group.",
    )
    consensus_group.add_argument(
        "--max-conserved-fraction",
        type=float,
        default=0.30,
        help="Max fraction of bases to keep as conserved pairs per L5A group.",
    )
    consensus_group.add_argument(
        "--shape-level",
        type=int,
        default=5,
        help="Abstract shape level to compute (default: 5).",
    )
    consensus_group.add_argument(
        "--shape-method",
        choices=["auto", "vienna", "fallback"],
        default="auto",
        help="How to compute abstract shapes (default: auto).",
    )
    consensus_group.add_argument(
        "--l5a-fuzzy-clusters",
        type=int,
        default=5,
        help=(
            "Number of fuzzy L5A families (hierarchical clustering on Levenshtein distance). "
            "Set to 0 to disable fuzzy clustering and group by exact L5A strings."
        ),
    )
    consensus_group.add_argument(
        "--l5a-fuzzy-threshold",
        type=float,
        default=None,
        help=(
            "If set, cut fuzzy L5A clustering at this Levenshtein distance "
            "(overrides --l5a-fuzzy-clusters)."
        ),
    )
    consensus_group.add_argument(
        "--l5a-keep-fraction",
        type=float,
        default=0.90,
        help=(
            "Keep only the most abundant L5A groups until their cumulative abundance reaches this "
            "fraction of the sampled ensemble (default: 0.90). Set to 1.0 to keep all groups."
        ),
    )
    consensus_group.add_argument(
        "--cluster-threshold",
        type=float,
        default=None,
        help="If set, cut hierarchical clustering at this Levenshtein distance.",
    )
    consensus_group.add_argument(
        "--max-clusters",
        type=int,
        default=None,
        help="If set, limit the number of clusters when selecting representatives.",
    )

    subsample_group = parser.add_argument_group("Subsampling")
    subsample_group.add_argument(
        "--subsample-per-group",
        type=int,
        default=0,
        help="If >0, sample this many unique structures per L5A group.",
    )

    edit_group = parser.add_argument_group("Global Structural Edits")
    edit_group.add_argument(
        "--pair-insert",
        type=int,
        default=0,
        help="Number of paired insertions to apply globally.",
    )
    edit_group.add_argument(
        "--pair-delete",
        type=int,
        default=0,
        help="Number of paired deletions to apply globally.",
    )
    edit_group.add_argument(
        "--unpaired-insert",
        type=int,
        default=0,
        help="Number of unpaired insertions to apply globally.",
    )
    edit_group.add_argument(
        "--unpaired-delete",
        type=int,
        default=0,
        help="Number of unpaired deletions to apply globally.",
    )

    mutation_group = parser.add_argument_group("Sequence Mutations")
    mutation_group.add_argument(
        "--pair-mutation-mean",
        type=float,
        default=0.20,
        help="Mean fraction of globally conserved pairs to mutate.",
    )
    mutation_group.add_argument(
        "--pair-mutation-sd",
        type=float,
        default=0.08,
        help="Std dev for fraction of globally conserved pairs to mutate.",
    )
    mutation_group.add_argument(
        "--unpaired-mutation-mean",
        type=float,
        default=0.20,
        help="Mean fraction of globally unpaired sites to mutate.",
    )
    mutation_group.add_argument(
        "--unpaired-mutation-sd",
        type=float,
        default=0.08,
        help="Std dev for fraction of globally unpaired sites to mutate.",
    )

    output_group = parser.add_argument_group("Output")
    output_group.add_argument(
        "--output-dir",
        type=str,
        default="output",
        help="Output directory for Stockholm and mapping files.",
    )
    output_group.add_argument(
        "--html-panel",
        action="store_true",
        help="Write a self-contained HTML panel (`*.panel.html`) to explore the output.",
    )
    output_group.add_argument(
        "--seed",
        type=int,
        default=None,
        help="Random seed for reproducibility.",
    )
    output_group.add_argument(
        "--no-representatives",
        action="store_true",
        help="Skip representative structure selection.",
    )
    output_group.add_argument(
        "--debug",
        action="store_true",
        help="Enable debug logging.",
    )

    args = parser.parse_args()
    if not args.input and not args.sequence:
        parser.error("Provide either --input FASTA or --sequence.")
    if args.consensus_threshold <= 0 or args.consensus_threshold > 100:
        parser.error("--consensus-threshold must be within (0, 100].")
    if args.max_conserved_fraction < 0 or args.max_conserved_fraction > 1:
        parser.error("--max-conserved-fraction must be within [0, 1].")
    if args.l5a_fuzzy_clusters is not None and args.l5a_fuzzy_clusters < 0:
        parser.error("--l5a-fuzzy-clusters must be >= 0.")
    if args.l5a_keep_fraction <= 0 or args.l5a_keep_fraction > 1:
        parser.error("--l5a-keep-fraction must be within (0, 1].")
    return args
