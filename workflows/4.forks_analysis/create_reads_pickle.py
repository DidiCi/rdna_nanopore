#!/usr/bin/env python3
"""Prepare reusable read bounds and signal tracks for fork-analysis workflows."""

import argparse
from pathlib import Path

from forks_analysis_utils import create_reads_dataframe, read_sample_paths


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--reads",
        action="append",
        required=True,
        metavar="NAME=READS_DONE_DIR",
        help="Sample name and reads_done directory. Repeat for each sample.",
    )
    parser.add_argument(
        "--annotations",
        action="append",
        required=True,
        metavar="NAME=TRACKS_DONE_DIR",
        help="Matching sample name and tracks_done directory. Repeat for each sample.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("df_chunk.pkl"),
        help="Output pickle path (default: df_chunk.pkl).",
    )
    return parser.parse_args()


def main() -> None:
    arguments = parse_arguments()
    reads_samples = read_sample_paths(arguments.reads)
    annotation_samples = read_sample_paths(arguments.annotations)
    reads = create_reads_dataframe(reads_samples, annotation_samples)
    arguments.output.parent.mkdir(parents=True, exist_ok=True)
    reads.to_pickle(arguments.output)
    print(f"Saved {len(reads)} annotated reads to {arguments.output}")


if __name__ == "__main__":
    main()
