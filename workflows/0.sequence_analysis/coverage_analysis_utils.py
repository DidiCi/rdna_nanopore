"""Shared functions for rDNA coverage analysis."""

import gzip
import time

import numpy as np
import pandas as pd
import pyranges as pr


def _read_bedgraph(path):
    """Read plain-text or gzipped BedGraph files."""
    if str(path).endswith(".gz"):
        with gzip.open(path, "rt") as file_handle:
            return pd.read_csv(
                file_handle,
                sep="\t",
                comment="t",
                header=None,
                names=["Chromosome", "Start", "End", "Name"],
            )
    return pr.read_bed(path, as_df=True)


def coverage_per_base(path, chromosome="chr10R", repeat_length=44838):
    """Expand BedGraph coverage and combine consecutive rDNA units."""
    start_time = time.time()
    coverage = _read_bedgraph(path)
    coverage = coverage[coverage.Chromosome == chromosome].reset_index()

    start_positions = []
    end_positions = []
    coverage_values = []
    for row_index in range(len(coverage)):
        start = coverage["Start"][row_index]
        end = coverage["End"][row_index]
        start_positions.extend(range(start, end))
        end_positions.extend(range(start + 1, end + 1))
        coverage_values.extend([coverage["Name"][row_index]] * (end - start))

    coverage_per_base = pd.DataFrame(
        {
            "Chromosome": [coverage["Chromosome"][0]] * len(start_positions),
            "Start": start_positions,
            "End": end_positions,
            "Name": coverage_values,
        }
    )
    name_values = coverage_per_base[0:repeat_length].Name.values.copy()
    for unit_index in range(1, int(np.ceil(len(coverage_per_base) / repeat_length))):
        name_values[0:repeat_length] = (
            name_values[0:repeat_length]
            + coverage_per_base[
                repeat_length * unit_index : repeat_length * (unit_index + 1)
            ].Name.values.copy()
        )

    result = pd.DataFrame(
        {
            "Chromosome": coverage_per_base["Chromosome"][0:repeat_length],
            "Start": coverage_per_base["Start"][0:repeat_length],
            "End": coverage_per_base["End"][0:repeat_length],
            "Name": name_values,
        }
    )
    print(f"Processed {path} in {time.time() - start_time:.2f} seconds")
    return result


def add_rdna_annotations(axis):
    """Draw the rDNA positional landmarks"""
    genes_regions = [(3658, 5526), (6596, 6753), (7933, 12971)]
    for start, end in genes_regions:
        axis.hlines(y=-2, xmin=start / 1000, xmax=end / 1000, linewidth=10, color="grey")

    promoter_regions = [(44683, 44731), (44794, 44838), (1, 18)]
    for start, end in promoter_regions:
        axis.hlines(y=-2, xmin=start / 1000 - 50 / 1000,
                    xmax=end / 1000 + 50 / 1000, linewidth=10, color="k")

    sal_box_regions = [
        (13359, 13369), (13467, 13477), (13524, 13534),
        (13620, 13630), (13677, 13687), (14320, 14330),
        (14416, 14426), (14476, 14486), (15054, 15064),
        (15150, 15160), (15207, 15217),
    ]
    for start, end in sal_box_regions:
        axis.hlines(y=-2, xmin=start / 1000 - 50 / 1000,
                    xmax=end / 1000 + 50 / 1000, linewidth=10, color="b")


def calculate_n50(lengths):
    """Calculate N50 from a collection of read lengths."""
    sorted_lengths = sorted(lengths, reverse=True)
    cumulative_lengths = np.cumsum(sorted_lengths)
    half_total = int(sum(lengths) / 2)
    length_at_half = min(cumulative_lengths[cumulative_lengths >= half_total])
    index = np.where(cumulative_lengths == length_at_half)
    return sorted_lengths[index[0][0]]
