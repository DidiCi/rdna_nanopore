#!/usr/bin/env python3
"""Plot randomly selected annotated reads, one read per PDF page."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.backends.backend_pdf import PdfPages

from forks_analysis_utils import (
    READ_SIGNAL_TRACKS,
    load_sample_annotations,
    plot_annotated_read,
    read_sample_paths,
)


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sample",
        action="append",
        required=True,
        metavar="NAME=ANNOTATION_DIR",
        help="Sample name and tracks_done directory. Repeat for each sample.",
    )
    parser.add_argument(
        "--reads-pickle",
        required=True,
        type=Path,
        help="Read bounds and signal tracks from create_reads_pickle.py.",
    )
    parser.add_argument(
        "--number-reads",
        type=int,
        default=20,
        help="Number of randomly selected reads to plot (default: 20).",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=Path("random_reads.pdf"),
        help="Output PDF path (default: random_reads.pdf).",
    )
    return parser.parse_args()


def main() -> None:
    arguments = parse_arguments()
    samples = read_sample_paths(arguments.sample)
    _, fork_annotations, _ = load_sample_annotations(samples)
    reads = pd.read_pickle(arguments.reads_pickle)
    available_reads = reads[["read_id"]].drop_duplicates()
    candidates = (
        fork_annotations[["read_id"]]
        .drop_duplicates()
        .merge(available_reads, on="read_id", how="inner", validate="one_to_one")
    )
    if arguments.number_reads > len(candidates):
        raise ValueError(
            f"Requested {arguments.number_reads} reads to plot, but only "
            f"{len(candidates)} annotated reads are available."
        )
    selected_reads = candidates.sample(n=arguments.number_reads)
    arguments.output.parent.mkdir(parents=True, exist_ok=True)

    with PdfPages(arguments.output) as pdf:
        for read_id in selected_reads["read_id"].values:
            figure, axis = plt.subplots(nrows=1, ncols=1, figsize=(8, 4))
            read_data = reads[reads["read_id"] == read_id].iloc[0]
            sample_name = read_data["sample_name"]
            plot_annotated_read(axis, fork_annotations, read_data, sample_name, read_id)
            figure.tight_layout()
            pdf.savefig(figure, bbox_inches="tight")
            plt.close(figure)

    print(f"Saved {len(selected_reads)} read plots to {arguments.output}")


if __name__ == "__main__":
    main()
