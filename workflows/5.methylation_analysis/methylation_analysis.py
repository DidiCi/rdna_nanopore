#!/usr/bin/env python3
"""Plot rDNA methylation profiles and report methylation statistics."""

import argparse
from pathlib import Path
from typing import List, Tuple

import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np
import pandas as pd
from scipy import stats
from scipy.stats import geom

import bam_tools_meth


RESOLUTION = 100
NUM_RDNA_REPEATS = 10
RDNA_LENGTH = 44838
IGS_END = 43838
RDNA_PROFILE_LENGTH = RDNA_LENGTH * NUM_RDNA_REPEATS * 2
THRESHOLD = 0.5
FINITE_SEQUENCE_LENGTHS = [76, 16, 50, 56, 21]


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--bam",
        action="append",
        required=True,
        type=Path,
        metavar="BAM",
        help="BAM file with methylation tags. Repeat for each file to pool.",
    )
    parser.add_argument(
        "--output-dir",
        required=True,
        type=Path,
        help="Directory for the five PNG files and the statistics text file.",
    )
    parser.add_argument(
        "--chromosome",
        default="chr10R",
        help="Reference sequence containing the rDNA array (default: chr10R).",
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=None,
        help="Optional random seed for the Markov-chain simulations.",
    )
    return parser.parse_args()


def load_methylation_data(
    bam_files: List[Path], chromosome: str
) -> pd.DataFrame:
    read_data = []

    for bam_file in bam_files:
        if not bam_file.is_file():
            raise FileNotFoundError(f"BAM file does not exist: {bam_file}")

        reads = bam_tools_meth.load_read_bam_met(
            str(bam_file),
            filter_b=0.5,
            n_b=0,
            verbose=False,
            fill_nan=False,
            res=RESOLUTION,
            maxi=None,
            chs=chromosome,
            tqdm_do=False,
        )

        for read_id, (infos, read_signal) in reads.items():
            read_signal = np.asarray(read_signal, dtype=float)
            read_length = len(read_signal)
            # Skip reads that are too short
            if read_length < 10000 / RESOLUTION:
                continue

            read_x = np.arange(read_length) * RESOLUTION + infos["mapped_start"]

            tu_means = []
            igs_means = []
            for repeat in range(NUM_RDNA_REPEATS):
                repeat_offset = repeat * RDNA_LENGTH
                tu_mask = (read_x > repeat_offset) & (
                    read_x < 13000 + repeat_offset)
                igs_mask = (read_x >= 15500 + repeat_offset) & (
                    read_x <= IGS_END + repeat_offset)

                tu_values = read_signal[tu_mask]
                igs_values = read_signal[igs_mask]
                tu_means.append(
                    np.mean(tu_values[np.isfinite(tu_values)])
                    if np.isfinite(tu_values).any()
                    else np.nan
                )
                igs_means.append(
                    np.mean(igs_values[np.isfinite(igs_values)])
                    if np.isfinite(igs_values).any()
                    else np.nan
                )
            # np.nan is appended to the end of the means to ensure that the resulting arrays have a length of 12, which is required for downstream processing.
            # The 11th and 12th means will be always np.nan
            read_data.append(
                {
                    "read_id": read_id,
                    "x": read_x,
                    "y": read_signal,
                    "Mean_met": np.asarray(tu_means + [np.nan, np.nan]),
                    "Mean_met_IGS": np.asarray(igs_means + [np.nan, np.nan]),
                }
            )

    if not read_data:
        raise ValueError(
            f"No {chromosome} reads of at least 10,000 bp were loaded from the BAM files."
        )

    return pd.DataFrame.from_records(read_data).set_index("read_id", drop=False)


def make_histogram(data: np.ndarray, output_path: Path, label: str) -> None:
    data = data[np.isfinite(data)]

    step = 0.02
    edges = np.arange(0, 1.0001, step)
    counts, edges = np.histogram(data, bins=edges)
    centers = edges[:-1] + step / 2
    probabilities = counts / counts.sum()

    figure, axis = plt.subplots(figsize=(5, 4))
    axis.plot(centers, probabilities, linewidth=3.0, linestyle="-", color="k")
    axis.set_xlabel(label, fontsize=12)
    axis.set_ylabel("Probability density", fontsize=12)
    axis.tick_params(axis="both", labelsize=12)
    figure.tight_layout()
    figure.savefig(output_path)
    plt.close(figure)


def plot_methylation_profile(
    profile: np.ndarray, output_path: Path, color_profile: str
) -> None:
    centimeters_to_inches = 1 / 2.54
    figure, axis = plt.subplots(
        figsize=(12 * centimeters_to_inches, 6 * centimeters_to_inches)
    )
    x_profile = np.arange(-RDNA_LENGTH * NUM_RDNA_REPEATS, RDNA_LENGTH * NUM_RDNA_REPEATS)

    in_repeat = (x_profile > 0) & (x_profile < RDNA_LENGTH)
    axis.scatter(x_profile[in_repeat], profile[in_repeat], s=1, color=color_profile)
    axis.scatter(x_profile[~in_repeat], profile[~in_repeat], s=1, color="grey")
    profile_series = pd.Series(profile)
    axis.errorbar(
        x_profile,
        profile_series.rolling(500, min_periods=1, center=True).mean(),
        yerr=profile_series.rolling(500, min_periods=1, center=True).sem(),
        color="k",
        linewidth=0.5,
    )

    axis.set_xlabel("Position (bp)", fontsize=12)
    axis.set_ylabel("Mean CpG methylation", fontsize=12)
    axis.set_xlim([-1000, RDNA_LENGTH + 1000])

    for repeat in range(-1, 2):
        offset = repeat * RDNA_LENGTH
        axis.hlines(-0.08, 3658 + offset, 5526 + offset, linewidth=10, color="grey")
        axis.hlines(-0.08, 6596 + offset, 6753 + offset, linewidth=10, color="grey")
        axis.hlines(-0.08, 7933 + offset, 12971 + offset, linewidth=10, color="grey")
        # Upstream control element
        axis.hlines(
            -0.08, 44683 - 50 + offset, 44731 + 50 + offset, linewidth=10, color="k"
        )
        # Core control elements
        axis.hlines(
            -0.08,
            44794 - 50 + offset,
            RDNA_LENGTH + 50 + offset,
            linewidth=10,
            color="k",
        )
        axis.hlines(-0.08, 1 - 50 + offset, 18 + 50 + offset, linewidth=10, color="k")
        # Sal boxes
        for start, end in [
            (13359, 13369),
            (13467, 13477),
            (13524, 13534),
            (13620, 13630),
            (13677, 13687),
            (14320, 14330),
            (14416, 14426),
            (14476, 14486),
            (15054, 15064),
            (15150, 15160),
            (15207, 15217),
        ]:
            axis.hlines(
                -0.08,
                start - 50 + offset,
                end + 50 + offset,
                linewidth=10,
                color="b",
            )

    figure.tight_layout()
    figure.savefig(output_path)
    plt.close(figure)


def make_methylation_profile(
    reads_df: pd.DataFrame,
    repeat_methylation: np.ndarray,
    methylated: bool,
) -> np.ndarray:
    selected_rows, selected_repeats = np.where(
        repeat_methylation[:, :9] >= THRESHOLD
        if methylated
        else repeat_methylation[:, :9] < THRESHOLD
    )
    numerator = np.zeros(RDNA_PROFILE_LENGTH)
    denominator = np.zeros(RDNA_PROFILE_LENGTH)

    for row, repeat in zip(selected_rows, selected_repeats):
        read = reads_df.iloc[row]
        read_x = read["x"]
        read_y = read["y"]
        profile_x = read_x - repeat * RDNA_LENGTH + RDNA_LENGTH * NUM_RDNA_REPEATS
        valid = np.isfinite(read_y) & (profile_x >= 0) & (profile_x < len(numerator))
        profile_x = profile_x[valid].astype(int)
        profile_y = read_y[valid]
        numerator[profile_x] += profile_y
        denominator[profile_x] += 1

    profile = np.full(RDNA_PROFILE_LENGTH, np.nan)
    np.divide(numerator, denominator, out=profile, where=denominator > 0)
    return profile


def calculate_transition_statistics(
    mean_methylation: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray]:
    first_repeat = mean_methylation[:, :9].reshape(-1)
    second_repeat = mean_methylation[:, 1:10].reshape(-1)
    valid = np.isfinite(first_repeat) & np.isfinite(second_repeat)
    first_repeat = first_repeat[valid]
    second_repeat = second_repeat[valid]

    methylated_methylated = int(
        np.sum((first_repeat >= THRESHOLD) & (second_repeat >= THRESHOLD))
    )
    methylated_unmethylated = int(
        np.sum((first_repeat >= THRESHOLD) & (second_repeat < THRESHOLD))
    )
    unmethylated_methylated = int(
        np.sum((first_repeat < THRESHOLD) & (second_repeat >= THRESHOLD))
    )
    unmethylated_unmethylated = int(
        np.sum((first_repeat < THRESHOLD) & (second_repeat < THRESHOLD))
    )
    table = np.array(
        [
            [methylated_methylated, methylated_unmethylated],
            [unmethylated_methylated, unmethylated_unmethylated],
        ],
        dtype=int,
    )
    row_totals = table.sum(axis=1)
    # Calculate transition probabilities, by dividing each row of the table by the corresponding row total. 
    # The row totals correspond to the total number of observed transitions from one of the two states (methylated or unmethylated) to the other state.
    # Returning NaN for rows with a total of zero.
    transition_probabilities = np.divide(
        table,
        row_totals[:, np.newaxis],
        out=np.full(table.shape, np.nan, dtype=float),
        where=row_totals[:, np.newaxis] > 0,
    )
    if np.any(row_totals == 0):
        missing_state = "methylated" if row_totals[0] == 0 else "unmethylated"
        raise ValueError(
            "Cannot estimate both methylation-state transition probabilities: "
            f"the dataset contains no adjacent pairs starting in the {missing_state} state."
        )
    return table, transition_probabilities


def generate_sequence(
    sequence_length: int,
    transition_probabilities: np.ndarray,
    rng: np.random.Generator,
) -> List[int]:
    state = int(rng.choice([0, 1]))
    sequence = [state]

    for _ in range(sequence_length - 1):
        state = int(rng.choice([0, 1], p=transition_probabilities[state]))
        sequence.append(state)

    return sequence


def run_length_distribution(sequence: List[int]) -> Tuple[List[int], List[int]]:
    run_lengths_0 = []
    run_lengths_1 = []
    current_run = 1
    current_value = sequence[0]

    # Start iterating from the second element
    for index in range(1, len(sequence)):
        state = sequence[index]
        if state == current_value:
            current_run += 1
        else:
            if current_value == 0:
                run_lengths_0.append(current_run)
            else:
                run_lengths_1.append(current_run)
            current_value = state
            current_run = 1

    # Append the final run
    if current_value == 0:
        run_lengths_0.append(current_run)
    else:
        run_lengths_1.append(current_run)

    return run_lengths_0, run_lengths_1


def simulate_run_lengths(
    sequence_length: int,
    num_simulations: int,
    transition_probabilities: np.ndarray,
    rng: np.random.Generator,
) -> Tuple[List[int], List[int]]:
    all_run_lengths_0 = []
    all_run_lengths_1 = []

    for _ in range(num_simulations):
        sequence = generate_sequence(sequence_length, transition_probabilities, rng)
        run_lengths_0, run_lengths_1 = run_length_distribution(sequence)
        all_run_lengths_0.extend(run_lengths_0)
        all_run_lengths_1.extend(run_lengths_1)

    return all_run_lengths_0, all_run_lengths_1


def write_statistics(
    output_path: Path,
    mean_methylation: np.ndarray,
    table: np.ndarray,
    transition_probabilities: np.ndarray,
    rng: np.random.Generator,
) -> None:
    lines = []
    data = mean_methylation.reshape(-1)
    known = np.isfinite(data)
    methylated = known & (data >= THRESHOLD)
    unmethylated = known & (data < THRESHOLD)
    known_count = int(np.sum(known))
    methylated_count = int(np.sum(methylated))
    unmethylated_count = int(np.sum(unmethylated))
    lines.extend(
        [
            f"Transcription-unit methylation (threshold {THRESHOLD}):",
            f"Proportion repeat values methylated: {methylated_count / known_count}",
            f"Proportion repeat values unmethylated: {unmethylated_count / known_count}",
            f"Number of repeat values methylated: {methylated_count}",
            f"Number of repeat values unmethylated: {unmethylated_count}",
            f"Number of repeat values with known methylation: {known_count}",
            "",
        ]
    )

    lines.extend(
        [
            "Adjacent-repeat methylation (threshold 0.5):",
            "Conditional proportions, given the first repeat state:",
            f"Methylated -> methylated: {transition_probabilities[0, 0]}",
            f"Unmethylated -> unmethylated: {transition_probabilities[1, 1]}",
            f"Methylated -> unmethylated: {transition_probabilities[0, 1]}",
            f"Unmethylated -> methylated: {transition_probabilities[1, 0]}",
            "Counts [[methylated/methylated, methylated/unmethylated], "
            "[unmethylated/methylated, unmethylated/unmethylated]]:",
            str(table.tolist()),
        ]
    )

    chi2, p_value, degrees_of_freedom, expected = stats.chi2_contingency(
        table, correction=False
    )
    with mp.workdps(50):
        precise_p_value = mp.gammainc(
            mp.mpf(int(degrees_of_freedom)) / 2,
            mp.mpf(str(chi2)) / 2,
            mp.inf,
            regularized=True,
        )
        log10_magnitude = -mp.log10(precise_p_value)
    lines.extend(
        [
            "",
            "Chi-square test on the adjacent-repeat count table:",
            f"chi2: {chi2}",
            f"p-value (float): {p_value}",
            f"degrees of freedom: {degrees_of_freedom}",
            f"expected transitions counts: {expected.tolist()}",
            f"p-value (arbitrary precision): {mp.nstr(precise_p_value, 20)}",
            f"-log10(p-value): {mp.nstr(log10_magnitude, 20)}",
            "",
        ]
    )

    all_run_lengths_0, all_run_lengths_1 = simulate_run_lengths(
        2_000_000, 10, transition_probabilities, rng
    )
    lines.extend(
        [
            "Markov simulation with effectively infinite arrays "
            "(10 sequences of length 2,000,000):",
            "Average of run lengths for methylated (state 0): "
            + str(np.mean(all_run_lengths_0)),
            "Average of run lengths for unmethylated (state 1): "
            + str(np.mean(all_run_lengths_1)),
            "",
        ]
    )

    all_finite_run_lengths_0 = []
    all_finite_run_lengths_1 = []
    for sequence_length in FINITE_SEQUENCE_LENGTHS:
        run_lengths_0, run_lengths_1 = simulate_run_lengths(
            sequence_length, 10_000, transition_probabilities, rng
        )
        all_finite_run_lengths_0.extend(run_lengths_0)
        all_finite_run_lengths_1.extend(run_lengths_1)
    lines.extend(
        [
            "Markov simulation with finite arrays "
            "(10,000 sequences each of lengths 76, 16, 50, 56, and 21):",
            "Average of run lengths for methylated (state 0): "
            + str(np.mean(all_finite_run_lengths_0)),
            "Average of run lengths for unmethylated (state 1): "
            + str(np.mean(all_finite_run_lengths_1)),
        ]
    )

    output_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def plot_theoretical_geometric_distribution(
    output_path: Path, transition_probabilities: np.ndarray
) -> None:
    figure = plt.figure(figsize=(6, 4))
    trials = np.arange(1, 50)
    probability_unmethylated = transition_probabilities[1, 0]
    probability_methylated = transition_probabilities[0, 1]
    pmf_unmethylated = geom.pmf(trials, probability_unmethylated)
    pmf_methylated = geom.pmf(trials, probability_methylated)

    plt.bar(trials, pmf_unmethylated, fill=True, label="unmeth. repeats")
    plt.bar(trials, pmf_methylated, edgecolor="r", fill=False, label="meth. repeats")
    plt.legend(fontsize=14)
    plt.xlim([0, 50])
    plt.tick_params(axis="both", labelsize=12)
    plt.xlabel("Length of clusters (kb)", fontsize=14)
    plt.ylabel("Probability mass function", fontsize=14)
    plt.tight_layout()
    figure.savefig(output_path)
    plt.close(figure)


def main() -> None:
    arguments = parse_arguments()
    arguments.output_dir.mkdir(parents=True, exist_ok=True)

    reads_df = load_methylation_data(arguments.bam, arguments.chromosome)
    mean_methylation = np.stack(reads_df["Mean_met"].to_numpy())
    mean_methylation_igs = np.stack(reads_df["Mean_met_IGS"].to_numpy())
    data_methylation = mean_methylation.reshape(-1)
    data_methylation_igs = mean_methylation_igs.reshape(-1)
    table, transition_probabilities = calculate_transition_statistics(mean_methylation)

    make_histogram(
        data_methylation,
        arguments.output_dir / "mean_methylation_transcription_unit.png",
        "Mean CpG methylation over transcription unit",
    )
    make_histogram(
        data_methylation_igs,
        arguments.output_dir / "mean_methylation_intergenic_spacer.png",
        "Mean CpG methylation over intergenic spacer",
    )

    unmethylated_profile = make_methylation_profile(
        reads_df, mean_methylation, methylated=False
    )
    plot_methylation_profile(
        unmethylated_profile,
        arguments.output_dir / "average_profile_unmethylated_repeats.png",
        "#b790d4",
    )
    methylated_profile = make_methylation_profile(
        reads_df, mean_methylation, methylated=True
    )
    plot_methylation_profile(
        methylated_profile,
        arguments.output_dir / "average_profile_methylated_repeats.png",
        "#b790d4",
    )
    plot_theoretical_geometric_distribution(
        arguments.output_dir / "theoretical_geometric_repeat_run_lengths.png",
        transition_probabilities,
    )
    write_statistics(
        arguments.output_dir / "methylation_statistics.txt",
        mean_methylation,
        table,
        transition_probabilities,
        np.random.default_rng(arguments.seed),
    )

    print(f"Processed {len(reads_df)} reads.")
    print(f"Results written to: {arguments.output_dir}")


if __name__ == "__main__":
    main()
