#!/usr/bin/env python3
"""Summarise single fork annotations and plot coverage/RFD for one rDNA repeat."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt

from forks_analysis_utils import (
    LENGTH_REPEAT,
    build_statistics,
    load_read_coordinates,
    load_sample_annotations,
    print_cov_rfd_withtotcov_single_repeat,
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
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument("--num-rdna-repeats", type=int, default=10,
                        help="Number of rDNA repeats in the reference genome.")
    parser.add_argument("--bin-size", type=int, default=1,
                        help="Bin size for coverage and RFD calculation (in bp).")
    parser.add_argument("--window-event", type=int, default=2000,
                        help="Window size for initiation and termination detection (in bp).")
    parser.add_argument("--step-event", type=int, default=2000,
                        help="Step size for initiation and termination detection (in bp).")
    parser.add_argument("--ylim-left", type=float, default=650,
                        help="Y-axis limit for left coverage plot.")
    parser.add_argument("--ylim-right", type=float, default=650,
                        help="Y-axis limit for right coverage plot.")
    parser.add_argument("--ylim-total", type=float, default=800,
                        help="Y-axis limit for total coverage plot.")
    parser.add_argument("--name-plot", type=str, default="fork_coverage_rfd.tiff",
                        help="Optional name for the plot title.")
    parser.add_argument("--name-stat-doc", type=str, default="annotation_statistics.csv",
                        help="Optional name for the statistics csv.")
    return parser.parse_args()


def main() -> None:
    arguments = parse_arguments()
    samples = read_sample_paths(arguments.sample)

    if arguments.num_rdna_repeats < 1:
        raise ValueError("num_rdna_repeats must be at least 1.")
    if arguments.bin_size < 1:
        raise ValueError("bin_size must be at least 1.")
    if arguments.window_event < 1 or arguments.step_event < 1:
        raise ValueError("window_event and step_event must be at least 1.")

    all_annotations, fork_annotations, uncertain_annotations = load_sample_annotations(samples)
    fork_annotations = load_read_coordinates(arguments.reads_pickle, fork_annotations)

    if fork_annotations.empty:
        raise ValueError("No fork annotations were found in the selected samples.")
    if (fork_annotations[["read_inf", "read_sup"]] < 0).any().any():
        raise ValueError("Read bounds must be non-negative.")
    if (
        fork_annotations[["read_inf", "read_sup"]]
        > LENGTH_REPEAT * arguments.num_rdna_repeats
    ).any().any():
        raise ValueError(
            "Read bounds exceed the reference length implied by "
            f"{arguments.num_rdna_repeats} rDNA repeats."
        )

    figure, axes = plt.subplots(
        10,
        sharey=False,
        sharex=True,
        gridspec_kw={
            "height_ratios": [0.8, 0.8, 0.8, 0.8, 1, 0.2, 0.4, 0.2, 0.4, 0.2]
        },
        figsize=(6, 10),
    )
    figure_path = arguments.output_dir / arguments.name_plot
    init_df, term_df = print_cov_rfd_withtotcov_single_repeat(
        fork_annotations,
        num_rdna_repeats=arguments.num_rdna_repeats,
        bin_size=arguments.bin_size,
        ylim_left=arguments.ylim_left,
        ylim_right=arguments.ylim_right,
        ylim_tot=arguments.ylim_total,
        color_left="blue",
        color_right="red",
        color_tot="black",
        color_init="mediumseagreen",
        color_term="rebeccapurple",
        fig_common=figure,
        ax_common=axes,
        pos_yinit_graph=2,
        pos_yterm_graph=2,
        window_event=arguments.window_event,
        step_event=arguments.step_event,
    )

    statistics = build_statistics(
        all_annotations,
        fork_annotations,
        uncertain_annotations,
        init_df,
        term_df,
    )
    arguments.output_dir.mkdir(parents=True, exist_ok=True)
    statistics.to_csv(arguments.output_dir / arguments.name_stat_doc, index=False)
    figure.savefig(figure_path, dpi=600)
    plt.close(figure)
    print(statistics.to_string(index=False))
    print(f"Statistics: {arguments.output_dir / arguments.name_stat_doc}")
    print(f"Graph: {figure_path}")


if __name__ == "__main__":
    main()
