# Based on code provided by Jean-Michel Arbona

import numpy as np
import pysam
import tqdm


def find1(sequence, base):
    sequence_bytes = np.frombuffer(bytes(sequence, "utf-8"), dtype=np.uint8)
    return np.where(sequence_bytes == ord(base))[0]


def convert_to_coordinate(sequence, probabilities, skips, which="T"):
    assert len(probabilities) == len(skips)
    positions = np.cumsum(skips + 1) - 1
    result = np.full(len(sequence), np.nan)
    base_positions = find1(sequence, which)

    if len(positions) != 0:
        if positions[-1] > len(base_positions) - 1:
            positions = positions[:np.argmax(positions > len(base_positions) - 1)]
            probabilities = probabilities[: len(positions)]
        result[base_positions[positions]] = np.array(probabilities) / 255

    return result


def load_read_bam_multi(
    bam,
    res=1,
    chs=None,
    tqdm_do=False,
    threads=1,
    remove_less_than=None,
):
    samfile = pysam.AlignmentFile(bam, "r", threads=threads, check_sq=False)
    reads = {}
    monitor = tqdm.tqdm if tqdm_do else lambda items: items

    for read in monitor(samfile):
        sequence = read.get_forward_sequence()
        attributes = {
            "mapped_strand": "-" if read.is_reverse else "+",
            "mapped_chrom": read.reference_name,
        }
        positions = read.get_reference_positions()
        attributes["mapped_start"] = positions[0]
        attributes["mapped_end"] = positions[-1]
        attributes["seq"] = sequence

        if chs is not None and attributes["mapped_chrom"] not in chs:
            continue

        try:
            probabilities = read.get_tag("Ml")
        except KeyError:
            try:
                probabilities = read.get_tag("ML")
            except KeyError:
                probabilities = np.array([])

        try:
            modification_tags = read.get_tag("Mm").split(";")[:-1]
        except KeyError:
            modification_tags = read.get_tag("MM").split(";")[:-1]

        modifications = {}
        base_references = {}
        for modification_tag in modification_tags:
            base = modification_tag[2:3]
            skips = np.fromstring(modification_tag[4:], dtype=int, sep=",")
            modifications[base] = skips
            base_references[base] = modification_tag[:1]

        signals = {}
        start = 0
        for modification, skips in modifications.items():
            end = start + len(skips)
            signal = convert_to_coordinate(
                sequence,
                probabilities[start:end],
                skips,
                which=base_references[modification],
            )
            start = end

            if attributes["mapped_strand"] == "-":
                signal = signal[::-1]

            if res != 1:
                length = res * (len(signal) // res)
                signal = signal[:length].reshape(-1, res)
                signal = np.nanmean(signal, axis=1, dtype=np.float16)
            signals[modification] = signal

        if remove_less_than is not None:
            if not signals:
                continue
            if any(np.nanmean(signal) <= remove_less_than for signal in signals.values()):
                continue

        reads[read.query_name] = [attributes, signals]

    return reads
