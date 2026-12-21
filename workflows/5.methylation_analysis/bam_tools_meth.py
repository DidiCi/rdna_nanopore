"""Load per-base methylation values from BAM reads."""

import numpy as np
import pandas as pd
import pysam
import tqdm


def smooth(values, window_size):
    return np.asarray(
        pd.Series(values).rolling(window_size, min_periods=1, center=True).mean()
    )


def find_cytosine_positions(sequence, nucleotide="C"):
    sequence_bytes = np.frombuffer(sequence.encode("utf-8"), dtype=np.uint8)
    return np.where(sequence_bytes == ord(nucleotide))[0]


def convert_to_coordinate(sequence, methylation_probabilities, methylation_skips):
    assert len(methylation_probabilities) == len(methylation_skips)
    methylation_skips = methylation_skips + 1
    methylation_values = np.full(len(sequence), np.nan)
    positions = find_cytosine_positions(sequence)
    modified_positions = np.cumsum(methylation_skips) - 1

    if len(modified_positions) != 0 and modified_positions[-1] > len(positions) - 1:
        first_invalid_position = np.argmax(modified_positions > len(positions) - 1)
        modified_positions = modified_positions[:first_invalid_position]
        methylation_probabilities = methylation_probabilities[:len(modified_positions)]

    if len(modified_positions) != 0:
        methylation_values[positions[modified_positions]] = (
            np.asarray(methylation_probabilities) / 255
        )

    return methylation_values


def load_read_bam_met(
    bam,
    filter_b=0.5,
    n_b=5000,
    verbose=False,
    fill_nan=False,
    res=1,
    maxi=None,
    chs=None,
    tqdm_do=False,
):
    samfile = pysam.AlignmentFile(bam, "r")
    reads = {}
    monitor = tqdm.tqdm if tqdm_do else lambda values: values

    for read_index, read in monitor(enumerate(samfile)):
        if verbose:
            print(read_index, read)

        read_info = {"mapped_chrom": read.reference_name}
        if chs is not None and read_info["mapped_chrom"] != chs:
            continue

        sequence = read.get_forward_sequence()
        read_info["mapped_strand"] = "-" if read.is_reverse else "+"
        reference_positions = read.get_reference_positions()
        read_info["mapped_start"] = reference_positions[0]
        read_info["mapped_end"] = reference_positions[-1]

        try:
            methylation_probabilities = read.get_tag("Ml")
        except KeyError:
            methylation_probabilities = np.array([])
        methylation_skips = np.fromstring(
            read.get_tag("Mm")[4:-1], dtype=int, sep=","
        )
        methylation_values = convert_to_coordinate(
            sequence, methylation_probabilities, methylation_skips
        )

        if fill_nan:
            unmethylated_cytosines = np.isnan(methylation_values) & (
                np.asarray(list(sequence)) == "C"
            )
            methylation_values[unmethylated_cytosines] = 0

        if res != 1:
            methylation_values = smooth(methylation_values, res)
            methylation_values = np.asarray(methylation_values[::res], dtype=np.float16)

        if read_info["mapped_strand"] == "-":
            methylation_values = methylation_values[::-1]

        if np.sum(methylation_values > filter_b) >= n_b:
            reads[read.query_name] = [read_info, methylation_values]

        if maxi is not None and read_index >= maxi - 1:
            break

    return reads
