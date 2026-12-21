#!/usr/bin/env python3
"""Print and export mapping statistics from a BAM file."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

from coverage_analysis_utils import calculate_n50


def parse_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bam", required=True, help="Sorted BAM file to analyse.")
    parser.add_argument("--sample-name", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--chromosome", default="chr10R")
    parser.add_argument("--repeat-length", type=int, default=44838)
    return parser.parse_args()


def collect_read_lengths(bam_path, chromosome):
    """Collect read lengths from primary forward and reverse alignments."""
    read_lengths = []
    target_read_lengths = []
    with pysam.AlignmentFile(bam_path, "r") as bam_file:
        for read in bam_file:
            # Skip secondary and supplementary alignments, as well as unmapped reads.
            if read.flag not in (0, 16):
                continue
            try:
                read_length = read.infer_read_length()
                # Skip reads with undefined length
                if read_length is None:
                    continue
                read_lengths.append(read_length)
                if read.reference_name == chromosome:
                    target_read_lengths.append(read_length)
            except KeyError:
                continue
    return np.array(read_lengths), np.array(target_read_lengths)


def main():
    arguments = parse_arguments()
    read_lengths, target_read_lengths = collect_read_lengths(
        arguments.bam, arguments.chromosome
    )

    # Calculate read counts, read lengths, bases, and on-target coverage.
    statistics = {
        "sample": arguments.sample_name,
        "number_mapped_reads": len(read_lengths),
        "number_on_target_reads": len(target_read_lengths),
        "n50_mapped_reads_bp": calculate_n50(read_lengths),
        "n50_on_target_reads_bp": calculate_n50(target_read_lengths),
        "median_mapped_read_length_bp": np.median(read_lengths),
        "median_on_target_read_length_bp": np.median(target_read_lengths),
        "mapped_bases": np.sum(read_lengths),
        "on_target_bases": np.sum(target_read_lengths),
        "rdna_unit_coverage_fold": np.sum(target_read_lengths) / arguments.repeat_length,
        "on_target_bases_percentage": np.sum(target_read_lengths) / np.sum(read_lengths) * 100,
    }

    for name, value in statistics.items():
        print(f"{name}: {value}")

    output_dir = Path(arguments.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    result_table = pd.DataFrame([statistics])
    result_table.to_csv(output_dir / f"{arguments.sample_name}_mapping_statistics.csv", index=False)


if __name__ == "__main__":
    main()
