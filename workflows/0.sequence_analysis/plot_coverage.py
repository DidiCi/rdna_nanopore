#!/usr/bin/env python3
"""Plot per-base rDNA coverage from one or more BedGraph files."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from coverage_analysis_utils import add_rdna_annotations, coverage_per_base


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--coverage",
        action="append",
        required=True,
        metavar="LABEL=FILE",
        help="Coverage BedGraph, optionally gzipped, with its plot label in the format LABEL=FILE.",
    )
    parser.add_argument("--output", required=True, help="Output image path.")
    parser.add_argument("--chromosome", default="chr10R")
    parser.add_argument("--repeat-length", type=int, default=44838, help="Length of the rDNA repeat unit in bp.")
    parser.add_argument("--window", type=int, default=500, help="Window size for rolling mean smoothing.")
    return parser.parse_args()


def parse_coverage_inputs(inputs):
    coverage_inputs = []
    for item in inputs:
        label, separator, path = item.partition("=")
        if not separator or not label or not path:
            raise ValueError(f"Coverage input '{item}' must be in the format LABEL=FILE.")
        coverage_inputs.append((label, Path(path)))
    return coverage_inputs


def main():
    arguments = parse_arguments()
    coverage_inputs = parse_coverage_inputs(arguments.coverage)
    data_by_label = {
        label: coverage_per_base(
            path,
            chromosome=arguments.chromosome,
            repeat_length=arguments.repeat_length,
        )
        for label, path in coverage_inputs
    }

    # Create a figure with two subplots: one for the coverage plot and one for the rDNA annotations.
    figure, axes = plt.subplots(
        2,
        sharey=False,
        sharex=True,
        gridspec_kw={"height_ratios": [1, 0.1]},
        figsize=(15, 4),
    )
    cmap_plot = plt.cm.plasma 
    colors = cmap_plot(np.linspace(0, 1, len(data_by_label)))
    for color, (label, coverage) in zip(colors, data_by_label.items()):
        axes[0].plot(
            coverage.Start.values / 1000,
            coverage.Name.rolling(arguments.window).mean(),
            label=label,
            color=color,
            linewidth=2.5,
        )

    axes[0].legend(loc="upper center", ncol=1, bbox_to_anchor=(1.15, 1), fontsize=14)
    axes[1].set_xlabel("Position (kb)", fontsize=16)
    axes[0].set_ylabel("Coverage (fold)", fontsize=16)
    axes[0].set_ylim([0, 140000])
    axes[0].set_xlim([0, arguments.repeat_length / 1000])
    axes[1].minorticks_on()
    axes[0].tick_params(axis="y", which="minor", bottom=False)
    axes[0].tick_params(axis="x", which="minor", bottom=False)
    axes[0].tick_params(axis="x", which="major", bottom=False)
    axes[1].tick_params(axis="y", which="minor", bottom=False)
    axes[0].xaxis.set_tick_params(labelsize=16)
    axes[0].yaxis.set_tick_params(labelsize=15)
    axes[1].xaxis.set_tick_params(labelsize=16)
    axes[1].axes.get_yaxis().set_visible(False)
    add_rdna_annotations(axes[1])
    plt.subplots_adjust(hspace=0.05)
    plt.tight_layout(rect=[0, 0, 0.85, 1])

    output_path = Path(arguments.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, dpi=600)
    plt.close(figure)


if __name__ == "__main__":
    main()
