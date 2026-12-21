#!/usr/bin/env python3
"""Plot replication profiles for methylated and unmethylated annotated reads."""

import argparse
import importlib
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


WORKFLOWS_DIR = Path(__file__).resolve().parents[1]
FORKS_WORKFLOW = WORKFLOWS_DIR / "4.forks_analysis"
METHYLATION_WORKFLOW = WORKFLOWS_DIR / "5.methylation_analysis"
sys.path.insert(0, str(FORKS_WORKFLOW))
sys.path.insert(0, str(METHYLATION_WORKFLOW))

LENGTH_REPEAT = 44838
DEFAULT_THRESHOLD = 0.5
DEFAULT_CHROMOSOME = "chr10R"
PROFILE_SETTINGS = {
    "unmeth": {"read_coverage": 1500, "fork_coverage": 600},
    "meth": {"read_coverage": 300, "fork_coverage": 130},
}


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sample",
        action="append",
        required=True,
        metavar="NAME=ANNOTATION_DIR",
        help="Sample name and tracks_done annotation directory. Repeat per sample.",
    )
    parser.add_argument(
        "--bam",
        action="append",
        required=True,
        metavar="NAME=BAM",
        help="Matching sample name and methylation-tagged BAM file. Repeat per sample.",
    )
    parser.add_argument(
        "--reads-pickle",
        required=True,
        type=Path,
        help="Read-bounds pickle created by workflows/4.forks_analysis/create_reads_pickle.py.",
    )
    parser.add_argument("--output-dir", required=True, type=Path)
    parser.add_argument(
        "--chromosome",
        default=DEFAULT_CHROMOSOME,
        help=f"Reference containing the rDNA array (default: {DEFAULT_CHROMOSOME}).",
    )
    parser.add_argument(
        "--num-rdna-repeats",
        type=int,
        default=10,
        help="Number of repeats in the concatenated reference (default: 10).",
    )
    parser.add_argument(
        "--bin-size",
        type=int,
        default=1,
        help="Fork coverage bin size in bp (default: 1).",
    )
    parser.add_argument(
        "--window-event",
        type=int,
        default=2000,
        help="Event-density window size in bp (default: 2000).",
    )
    parser.add_argument(
        "--step-event",
        type=int,
        default=2000,
        help="Event-density step size in bp (default: 2000).",
    )
    parser.add_argument(
        "--threshold",
        type=float,
        default=DEFAULT_THRESHOLD,
        help="Per-repeat methylation classification threshold (default: 0.5).",
    )
    parser.add_argument(
        "--name-prefix",
        default="profile_TU",
        help="Prefix used for output figure and statistics names.",
    )
    return parser.parse_args()


def parse_bam_paths(arguments: list[str]) -> list[tuple[str, Path]]:
    samples = []
    for argument in arguments:
        name, separator, path_text = argument.partition("=")
        if not separator or not name.strip() or not path_text.strip():
            raise ValueError(f"'{argument}' must use the format NAME=PATH.")
        name = name.strip()
        path = Path(path_text.strip())
        if not path.is_file():
            raise FileNotFoundError(f"BAM file for sample '{name}' does not exist: {path}")
        samples.append((name, path))
    if len({name for name, _ in samples}) != len(samples):
        raise ValueError("Each --bam sample name must be unique.")
    return samples


def validate_inputs(arguments: argparse.Namespace) -> tuple[list[tuple[str, Path]], list[tuple[str, Path]]]:
    forks_analysis_utils = importlib.import_module("forks_analysis_utils")
    annotation_samples = forks_analysis_utils.read_sample_paths(arguments.sample)
    bam_samples = parse_bam_paths(arguments.bam)
    if {name for name, _ in annotation_samples} != {name for name, _ in bam_samples}:
        raise ValueError(
            "Annotation and BAM sample names must match exactly. "
            f"Annotations: {sorted(name for name, _ in annotation_samples)}; "
            f"BAMs: {sorted(name for name, _ in bam_samples)}."
        )
    if not arguments.reads_pickle.is_file():
        raise FileNotFoundError(
            f"Reads pickle does not exist: {arguments.reads_pickle}"
        )
    if arguments.num_rdna_repeats < 1:
        raise ValueError("--num-rdna-repeats must be at least 1.")
    if arguments.bin_size < 1:
        raise ValueError("--bin-size must be at least 1.")
    if arguments.window_event < 1 or arguments.step_event < 1:
        raise ValueError("--window-event and --step-event must be at least 1.")
    if not 0 <= arguments.threshold <= 1:
        raise ValueError("--threshold must be between 0 and 1.")
    return annotation_samples, bam_samples


def load_read_bounds(path: Path) -> pd.DataFrame:
    reads = pd.read_pickle(path)
    required = {"read_id", "read_inf", "read_sup"}
    missing = required - set(reads.columns)
    if missing:
        raise ValueError(
            "Reads pickle is missing required columns: "
            f"{', '.join(sorted(missing))}."
        )
    return reads[["read_id", "read_inf", "read_sup"]].drop_duplicates(
        subset="read_id", keep="first"
    )


def load_methylation_reads(
    bam_samples: list[tuple[str, Path]],
    chromosome: str,
) -> pd.DataFrame:
    methylation_analysis = importlib.import_module("methylation_analysis")
    sample_data = []
    for sample_name, bam_path in bam_samples:
        reads = methylation_analysis.load_methylation_data(
            [bam_path], chromosome
        ).copy()
        reads["sample_name"] = sample_name
        sample_data.append(reads.reset_index(drop=True))
    return pd.concat(sample_data, ignore_index=True)


def classify_reads(
    methylation_reads: pd.DataFrame, threshold: float, profile_type: str
) -> pd.DataFrame:
    if profile_type not in PROFILE_SETTINGS:
        raise ValueError(f"Unknown profile type: {profile_type}")
    selected = []
    for row in methylation_reads.itertuples(index=False):
        means = np.asarray(row.Mean_met, dtype=float)
        known = np.isfinite(means)
        # Skip reads with no known methylation values
        if not known.any():
            continue
        # For the read to be selected, all known methylation values must be above (for meth) or below (for unmeth) the threshold
        if profile_type == "meth":
            matches = np.all(means[known] >= threshold)
        else:
            matches = np.all(means[known] < threshold)
        if matches:
            selected.append(row)
    # Return an empty DataFrame with the same columns if no reads were selected
    if not selected:
        return methylation_reads.iloc[0:0].copy()
    return pd.DataFrame(selected, columns=methylation_reads.columns).reset_index(drop=True)


def get_event_positions(annotations: pd.DataFrame) -> tuple[np.ndarray, np.ndarray]:
    initiations = []
    terminations = []
    for _, read_forks in annotations.groupby("read_id", sort=False):
        read_forks = read_forks.sort_values("x0")
        directions = read_forks["direction"].to_numpy()
        x0 = read_forks["x0"].to_numpy(dtype=float)
        x2 = read_forks["x2"].to_numpy(dtype=float)
        for index in range(len(directions) - 1):
            pair = directions[index : index + 2]
            if np.array_equal(pair, [-1, 1]):
                initiations.append((x0[index] + x0[index + 1]) / 2)
            elif np.array_equal(pair, [1, -1]):
                terminations.append((x2[index] + x2[index + 1]) / 2)
    return np.asarray(initiations), np.asarray(terminations)


def count_paper_regions(positions: np.ndarray) -> dict[str, int]:
    normalized = np.mod(positions - 1, LENGTH_REPEAT) + 1
    return {
        "IGS": int(np.count_nonzero(normalized > 15217)),
        "TU": int(np.count_nonzero(normalized < 13359)),
        "RFB": int(np.count_nonzero((normalized >= 13359) & (normalized <= 15217))),
    }


def read_coverage(
    annotations: pd.DataFrame, num_repeats: int
) -> np.ndarray:
    reference_length = LENGTH_REPEAT * num_repeats
    coverage = np.zeros(reference_length, dtype=np.int64)
    list_id_annotations = annotations.drop_duplicates(subset=["read_id"])["read_id"].values
    for read_id in list_id_annotations:
        read_annotations = annotations[annotations["read_id"] == read_id]
        start = np.min(
            [read_annotations["read_inf"].values[0],
             read_annotations["read_sup"].values[0]]
        )
        end = np.max(
            [read_annotations["read_inf"].values[0],
             read_annotations["read_sup"].values[0]]
        )
        start = max(0, int(start))
        end = min(reference_length, int(end))
        if end > start:
            coverage[start:end] += 1
    # Folding coverage onto single repeat 
    coverage_reads = np.zeros(LENGTH_REPEAT, dtype=np.int64)
    for repeat in range(num_repeats):
        repeat_coverage = coverage[
            repeat * LENGTH_REPEAT : (repeat + 1) * LENGTH_REPEAT
        ]
        coverage_reads += repeat_coverage
    return coverage_reads


def fork_coverage(
    annotations: pd.DataFrame, bin_size: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    fork_segments = []
    for fork in annotations.itertuples(index=False):
        if fork.direction == -1:
            direction = "left"
            start = int(fork.x2)
            end = int(fork.x0)
        else:
            direction = "right"
            start = int(fork.x0)
            end = int(fork.x2)
        fork_segments.append({   
                "read_id": fork.read_id,
                "direction": direction,
                "x": np.arange(start, end)})

    coverage = pd.DataFrame(fork_segments, columns=["read_id", "direction", "x"]).explode("x")
    coverage["x_single"] = ((coverage["x"] - 1) % LENGTH_REPEAT) + 1
    coverage["x_bin"] = np.ceil(coverage["x_single"] / bin_size) * bin_size
    counts = (
        coverage.groupby(["x_bin", "direction"])["read_id"]
        .nunique()
        .unstack(fill_value=0)
    )
    for direction in ("left", "right"):
        if direction not in counts.columns:
            counts[direction] = 0
    counts = counts.sort_index()

    x_values = counts.index.to_numpy(dtype=float)
    left_values = counts["left"].to_numpy(dtype=float) / bin_size
    right_values = counts["right"].to_numpy(dtype=float) / bin_size
    return x_values, left_values, right_values


def methylation_profile(methylation_reads: pd.DataFrame) -> np.ndarray:
    numerator = np.zeros(LENGTH_REPEAT, dtype=float)
    denominator = np.zeros(LENGTH_REPEAT, dtype=np.int64)
    for read_positions, read_signal in zip(
        methylation_reads["x"], methylation_reads["y"]
    ):
        positions = (np.asarray(read_positions, dtype=int) - 1) % LENGTH_REPEAT
        signal = np.asarray(read_signal, dtype=float)
        finite = np.isfinite(signal)
        np.add.at(numerator, positions[finite], signal[finite])
        np.add.at(denominator, positions[finite], 1)
    profile = np.full(LENGTH_REPEAT, np.nan, dtype=float)
    np.divide(numerator, denominator, out=profile, where=denominator > 0)
    return profile


def write_statistics(
    output_path: Path,
    profile_type: str,
    selected_read_count: int,
    initiations: np.ndarray,
    terminations: np.ndarray,
) -> None:
    initiation_regions = count_paper_regions(initiations)
    termination_regions = count_paper_regions(terminations)
    lines = [
        f"Profile: {profile_type}",
        f"Number of reads containing annotations: {selected_read_count}",
        f"Number of initiations: {len(initiations)}",
        f"Number of terminations: {len(terminations)}",
        "",
        "Stats for paper:",
        f"Num. initiations in the IGS: {initiation_regions['IGS']}",
        f"Num. initiations in TU: {initiation_regions['TU']}",
        f"Num. initiations in RFB: {initiation_regions['RFB']}",
        f"Num. terminations in IGS: {termination_regions['IGS']}",
        f"Num. terminations in TU: {termination_regions['TU']}",
        f"Num. terminations in RFB: {termination_regions['RFB']}",
    ]
    output_path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def plot_profile(
    profile_type: str,
    annotations: pd.DataFrame,
    methylation_reads: pd.DataFrame,
    output_path: Path,
    num_repeats: int,
    bin_size: int,
    window_event: int,
    step_event: int,
) -> tuple[np.ndarray, np.ndarray]:
    forks_analysis_utils = importlib.import_module("forks_analysis_utils")
    settings = PROFILE_SETTINGS[profile_type]
    figure, axes = plt.subplots(
        11,
        sharey=False,
        sharex=True,
        gridspec_kw={
            "height_ratios": [0.8, 0.8, 0.8, 0.8, 0.8, 1, 0.2, 0.4, 0.2, 0.4, 0.2]
        },
        figsize=(6, 11),
    )
    x = np.arange(1, LENGTH_REPEAT + 1)

    methyl_profile = methylation_profile(methylation_reads)
    rolling_mean = pd.Series(methyl_profile).rolling(
        window=500, center=True, min_periods=1
    ).mean()
    axes[0].scatter(x, methyl_profile, s=1, color="grey", alpha=0.1)
    axes[0].plot(x, rolling_mean, color="k", linewidth=1.5)
    axes[0].set_ylabel("Mean CpG\nmethylation", fontsize=10)
    axes[0].set_ylim([0, 1])
    axes[0].tick_params(axis="y", labelsize=12)

    coverage_reads = read_coverage(annotations, num_repeats)
    axes[1].plot(x, coverage_reads, color="grey", linewidth=1.5)
    axes[1].set_ylim([0, settings["read_coverage"]])
    axes[1].set_ylabel("Read coverage\n(fold)", fontsize=11)
    axes[1].tick_params(axis="y", labelsize=12)

    x_fork, left, right = fork_coverage(annotations, bin_size)
    total = left + right
    axes[2].plot(x_fork, total, color="k", linewidth=1.5)
    axes[2].set_ylim([0, settings["fork_coverage"]])
    axes[2].set_ylabel("Fork\ncoverage (fold)", fontsize=11)
    axes[2].tick_params(axis="y", labelsize=12)
    axes[3].plot(x_fork, left, color="blue", linewidth=1.5)
    axes[3].set_ylim([0, settings["fork_coverage"]])
    axes[3].set_ylabel("Leftward fork\ncoverage\n(fold)", fontsize=11)
    axes[3].tick_params(axis="y", labelsize=12)
    axes[4].plot(x_fork, right, color="red", linewidth=1.5)
    axes[4].set_ylim([0, settings["fork_coverage"]])
    axes[4].set_ylabel("Rightward fork\ncoverage\n(fold)", fontsize=11)
    axes[4].tick_params(axis="y", labelsize=12)

    denominator = right + left
    rfd = np.divide(
        right - left,
        denominator,
        out=np.full(denominator.shape, np.nan, dtype=float),
        where=denominator != 0,
    )
    axes[5].plot(x_fork[rfd >= 0], rfd[rfd >= 0], "o", color="red", markersize=1)
    axes[5].plot(x_fork[rfd < 0], rfd[rfd < 0], "o", color="blue", markersize=1)
    low_coverage = denominator < 10
    axes[5].plot(x_fork[low_coverage], rfd[low_coverage], "o", color="k", markersize=1)
    axes[5].set_ylabel("RFD", fontsize=11)
    axes[5].set_ylim([-1, 1])
    axes[5].hlines(y=0, xmin=0, xmax=LENGTH_REPEAT + 1, linewidth=0.5)
    axes[5].tick_params(axis="y", labelsize=12)

    init_positions, term_positions = get_event_positions(annotations)
    init_normalized = np.mod(init_positions - 1, LENGTH_REPEAT) + 1
    term_normalized = np.mod(term_positions - 1, LENGTH_REPEAT) + 1
    for position in init_normalized:
        axes[6].hlines(
            y=2,
            xmin=position - 50,
            xmax=position + 50,
            linewidth=10,
            color="mediumseagreen",
        )
    axes[6].set_ylim([-2, 6])
    axes[6].tick_params(axis="y", left=False, labelleft=False)
    axes[6].set_ylabel(
        f"Ini.   \nn = {len(init_normalized)}",
        fontsize=12,
        rotation=0,
        labelpad=10,
        ha="right",
        va="center",
    )

    _, init_counts = forks_analysis_utils.calculate_number_events(
        init_normalized, window_event, step_event, LENGTH_REPEAT
    )
    coverage_binned = np.asarray(
        [
            np.nanmean(coverage_reads[start : start + window_event])
            for start in range(0, LENGTH_REPEAT, step_event)
        ]
    )
    init_density = np.divide(
        init_counts,
        coverage_binned * window_event,
        out=np.zeros_like(init_counts, dtype=float),
        where=coverage_binned > 0,
    )
    event_x = np.arange(0, LENGTH_REPEAT, step_event) + window_event / 2
    axes[7].plot(event_x, init_density, color="mediumseagreen")
    axes[7].set_ylabel("Ini. \ndensity", fontsize=11, labelpad=10)
    axes[7].tick_params(axis="y", labelsize=12)
    axes[7].set_ylim([0, 1.2e-5])

    for position in term_normalized:
        axes[8].hlines(
            y=2,
            xmin=position - 50,
            xmax=position + 50,
            linewidth=10,
            color="rebeccapurple",
        )
    axes[8].set_ylim([-2, 6])
    axes[8].tick_params(axis="y", left=False, labelleft=False)
    axes[8].set_ylabel(
        f"Ter.   \nn = {len(term_normalized)}",
        fontsize=12,
        rotation=0,
        labelpad=10,
        ha="right",
        va="center",
    )

    _, term_counts = forks_analysis_utils.calculate_number_events(
        term_normalized, window_event, step_event, LENGTH_REPEAT
    )
    term_density = np.divide(
        term_counts,
        coverage_binned * window_event,
        out=np.zeros_like(term_counts, dtype=float),
        where=coverage_binned > 0,
    )
    axes[9].plot(event_x, term_density, color="rebeccapurple")
    axes[9].set_ylabel("Ter.  \ndensity", fontsize=11, labelpad=10)
    axes[9].tick_params(axis="y", labelsize=12)
    axes[9].set_ylim([0, 1.1e-5])

    forks_analysis_utils.plot_rdna_landmarks(axes[10], y=-2, num_repeats=1)
    axes[10].set_ylim([-3, -1])
    axes[10].axes.get_yaxis().set_visible(False)
    axes[10].set_xlabel("Position (bp)", fontsize=11)
    axes[10].set_xlim(left=0, right=LENGTH_REPEAT + 1)
    figure.tight_layout()
    figure.savefig(output_path, dpi=300)
    plt.close(figure)
    return init_positions, term_positions


def main() -> None:
    arguments = parse_arguments()
    annotation_samples, bam_samples = validate_inputs(arguments)
    forks_analysis_utils = importlib.import_module("forks_analysis_utils")
    _, fork_annotations, _ = forks_analysis_utils.load_sample_annotations(
        annotation_samples
    )
    read_bounds = load_read_bounds(arguments.reads_pickle)
    fork_annotations = fork_annotations.merge(
        read_bounds,
        on="read_id",
        how="left",
    )
    methylation_reads = load_methylation_reads(
        bam_samples,
        arguments.chromosome,
    )

    annotated_read_ids = set(fork_annotations["read_id"])
    annotated_reads = methylation_reads[
        methylation_reads["read_id"].isin(annotated_read_ids)
    ].copy()

    arguments.output_dir.mkdir(parents=True, exist_ok=True)
    for profile_type in ("unmeth", "meth"):
        classified_reads = classify_reads(
            annotated_reads, arguments.threshold, profile_type
        )
        read_ids = set(classified_reads["read_id"])
        selected_annotations = fork_annotations[
            fork_annotations["read_id"].isin(read_ids)
        ].copy()

        figure_path = arguments.output_dir / (
            f"{arguments.name_prefix}_{profile_type}.png"
        )
        stats_path = arguments.output_dir / (
            f"{arguments.name_prefix}_{profile_type}_stats.txt"
        )
        init_positions, term_positions = plot_profile(
            profile_type,
            selected_annotations,
            classified_reads,
            figure_path,
            arguments.num_rdna_repeats,
            arguments.bin_size,
            arguments.window_event,
            arguments.step_event,
        )
        write_statistics(
            stats_path,
            profile_type,
            selected_annotations["read_id"].nunique(),
            init_positions,
            term_positions,
        )
        print(f"Saved {profile_type} profile: {figure_path}")
        print(f"Saved {profile_type} statistics: {stats_path}")


if __name__ == "__main__":
    main()
