"""Shared functions for fork annotation and read-signal analysis."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyreadr
import rpy2.robjects as robjects

LENGTH_REPEAT = 44838
READ_SIGNAL_TRACKS = (
    ("mdl1", "Megalodon_model1", "#ff7f24"),
    ("mdl3", "Megalodon_model2", "#9970c1"),
    ("mdl8", "Megalodon_model3", "#64a860"),
    ("dnascent", "DNAscent", "#cc545e"),
)


def extract_annotations(path, sample_name):
    """Read annotation tables and retain one annotator's fork segments per read."""
    rds_paths = sorted(Path(path).rglob("*.rds"))
    if not rds_paths:
        raise FileNotFoundError(f"No .rds annotation files found under {path}.")

    tables = []
    for rds_path in rds_paths:
        result = pyreadr.read_r(str(rds_path))
        if None not in result:
            raise ValueError(f"No data frame found in annotation file {rds_path}.")
        table = result[None]
        if not table.empty:
            tables.append(table)
    if not tables:
        raise ValueError(f"No non-empty annotation tables found under {path}.")

    all_annotations = pd.concat(tables, ignore_index=True)
    all_annotations["sample_name"] = sample_name

    x0 = all_annotations["x0"]
    x1 = all_annotations["x1"]
    x2 = all_annotations["x2"]

    fork_annotations = all_annotations
    fork_annotations = fork_annotations[~((x2 > x0) & (x2 < x1))]
    fork_annotations = fork_annotations[~((x2 > x1) & (x2 < x0))]
    fork_annotations = fork_annotations[~((x0 > x1) & (x0 < x2))]
    fork_annotations = fork_annotations[~((x0 > x2) & (x0 < x1))]
    fork_annotations = fork_annotations.dropna(
        subset=["x0", "x1", "x2"]
    ).reset_index(drop=True)

    # Keep all fork annotations from one annotator for each read.
    fork_annotations = (
        fork_annotations.groupby(["read_id", "person"], as_index=False)
        .agg(lambda column: list(column))
        .drop_duplicates(subset=["read_id"])
    )
    annotation_columns = [
        column
        for column in fork_annotations.columns
        if column not in {"read_id", "person"}
    ]
    fork_annotations = fork_annotations.explode(
        annotation_columns,
        ignore_index=True,
    )

    uncertain_annotations = all_annotations
    uncertain_annotations = uncertain_annotations[
        ((x2 > x0) & (x2 < x1))
        | ((x2 > x1) & (x2 < x0))
        | ((x0 > x1) & (x0 < x2))
        | ((x0 > x2) & (x0 < x1))
    ]
    uncertain_annotations = uncertain_annotations.dropna(
        subset=["x0", "x1", "x2"]
    ).reset_index(drop=True)

    if (fork_annotations["x2"] == fork_annotations["x0"]).any():
        raise ValueError(
            f"Sample '{sample_name}' contains fork annotations with x0 equal to x2."
        )
    fork_annotations["direction"] = np.sign(fork_annotations["x2"] - fork_annotations["x0"]).astype(int)
    fork_annotations = fork_annotations.sort_values(
        ["read_id", "x0"], ascending = [True, True], ignore_index=True
    )
    return all_annotations, fork_annotations, uncertain_annotations


def load_sample_annotations(samples):
    all_tables = []
    fork_tables = []
    uncertain_tables = []
    for sample_name, annotation_dir in samples:
        all_annotations, fork_annotations, uncertain_annotations = (
            extract_annotations(annotation_dir, sample_name)
        )
        all_tables.append(all_annotations)
        fork_tables.append(fork_annotations)
        uncertain_tables.append(uncertain_annotations)
    return (
        pd.concat(all_tables, ignore_index=True),
        pd.concat(fork_tables, ignore_index=True),
        pd.concat(uncertain_tables, ignore_index=True),
    )


def load_read_coordinates(path, fork_annotations):
    """Attach read bounds from the pickle."""
    if not path.is_file():
        raise FileNotFoundError(f"Reads pickle does not exist: {path}")
    reads = pd.read_pickle(path)
    required_columns = {"read_id", "read_inf", "read_sup"}
    missing_columns = required_columns - set(reads.columns)
    if missing_columns:
        raise ValueError(
            f"Reads pickle is missing columns: {', '.join(sorted(missing_columns))}."
        )

    coordinates = reads[["read_id","read_inf", "read_sup"]].drop_duplicates(
        subset="read_id", keep="first"
    )
    return fork_annotations.merge(coordinates, on="read_id", how="left")


def read_sample_paths(sample_arguments):
    """Parse and validate repeated NAME=PATH command-line values."""
    samples = []
    sample_names = set()
    for argument in sample_arguments:
        name, separator, path = argument.partition("=")
        if not separator or not name.strip() or not path.strip():
            raise ValueError(f"'{argument}' must use the format NAME=PATH.")
        name = name.strip()
        sample_path = Path(path.strip())
        if not sample_path.is_dir():
            raise FileNotFoundError(
                f"Sample directory for sample '{name}' does not exist: "
                f"{sample_path}"
            )
        sample_names.add(name)
        samples.append((name, sample_path))
    return samples


def load_reads_rds(path):
    """Load a nested read-data RDS."""
    read_rds = robjects.r["readRDS"]
    r_data = read_rds(str(path))
    # The RDS stores each read as a data-frame row with a nested signal list.
    return pd.DataFrame.from_records(r_data, index=r_data.names, columns=r_data[0]).T


def extract_signal_tracks(read_data):
    """Split the nested signal column into the four model tracks used downstream."""
    track_names = {
        "x_mdl1": "rDNA_model1_v1",
        "x_mdl3": "rDNA_model3_v1",
        "x_mdl8": "rDNA_model8_v1",
        "x_dnascent": "rDNA_DNAscent_v1",
        "y_mdl1": "rDNA_model1_v1",
        "y_mdl3": "rDNA_model3_v1",
        "y_mdl8": "rDNA_model8_v1",
        "y_dnascent": "rDNA_DNAscent_v1",
    }
    tracks = {column: [] for column in track_names}
    # For each read, extract the x and signal arrays for each track and append them to the corresponding lists
    # in the tracks dictionary.
    for signal in read_data["signal"]:
        signal_frame = pd.DataFrame.from_records(signal, index=signal.names).T
        signal_frame = signal_frame.rename(columns={"sample": "track_name"})
        for column, track_name in track_names.items():
            signal_column = "x" if column.startswith("x_") else "signal"
            tracks[column].append(signal_frame.loc[signal_frame["track_name"] == track_name, signal_column].to_numpy())
    return tracks


def create_reads_dataframe(samples, annotation_samples):
    """Build sample-labelled read bounds and signal tracks for annotated reads."""
    # Annotation_samples are used to keep in the dataframe only the reads presenting annotations
    annotation_paths = dict(annotation_samples)
    if set(annotation_paths) != {name for name, _ in samples}:
        raise ValueError(
            "Read and annotation sample names must match exactly. "
            f"Reads: {sorted(name for name, _ in samples)}; "
            f"annotations: {sorted(annotation_paths)}."
        )
    read_tables = []
    for sample_name, reads_dir in samples:
        _, forks, uncertain = extract_annotations(annotation_paths[sample_name], sample_name)
        annotated_read_ids = set(forks["read_id"]) | set(uncertain["read_id"])

        rds_paths = sorted(reads_dir.rglob("*.rds"))
        if not rds_paths:
            raise FileNotFoundError(f"No .rds read files found under {reads_dir}.")
        sample_tables = []
        for rds_path in rds_paths:
            read_data = load_reads_rds(rds_path)
            read_data = read_data[read_data["read_id"].isin(annotated_read_ids)].reset_index(drop=True)
            if read_data.empty:
                continue
            read_data["sample_name"] = sample_name
            # Add signal track columns to the read_data dataframe by extracting them from the nested signal column.
            for column, values in extract_signal_tracks(read_data).items():
                read_data[column] = values
            # Drop the original nested signal column to reduce memory usage, as the individual track columns are now available.
            read_data = read_data.drop(columns=["signal"])
            # Append the processed read_data for this sample to the sample_tables list.
            sample_tables.append(read_data)
        read_tables.extend(sample_tables)

    return pd.concat(read_tables, ignore_index=True)


def calculate_number_events(event_array, window, step, repeat_length):
    """Count events in successive windows across one repeat."""
    number_event = []
    for start in range(0, repeat_length, step):
        number_event.append(np.sum((event_array >= start) & (event_array < start + window)))
    x_number_event = (np.arange(0, repeat_length, step)
        + np.arange(step, repeat_length + step, step)) / 2
    return x_number_event, number_event


def print_cov_rfd_withtotcov_single_repeat(
    df_all_forks_annotations,
    num_rdna_repeats,
    bin_size,
    ylim_left,
    ylim_right,
    ylim_tot,
    color_left,
    color_right,
    color_tot,
    color_init,
    color_term,
    fig_common,
    ax_common,
    pos_yinit_graph,
    pos_yterm_graph,
    window_event,
    step_event,
):
    """Plot the read/fork coverage, RFD, initiation and termination tracks."""
    length_repeat = LENGTH_REPEAT
    annotations = df_all_forks_annotations.sort_values(
        ["sample_name", "read_id", "x0"]
    ).reset_index(drop=True)

    # Count initiation and termination events per read, and normalize to one repeat.
    init_events = []
    term_events = []
    for (sample_name, read_id), read_forks in annotations.groupby(
        ["sample_name", "read_id"], sort=False
    ):
        directions = read_forks["direction"].to_numpy()
        for index in range(len(directions) - 1):
            if directions[index : index + 2].tolist() == [-1, 1]:
                positions = read_forks["x0"].to_numpy()
                init_events.append(
                    {
                        "read_id": read_id,
                        "sample_name": sample_name,
                        "position": (positions[index] + positions[index + 1]) / 2,
                    }
                )
            if directions[index : index + 2].tolist() == [1, -1]:
                positions = read_forks["x2"].to_numpy()
                term_events.append(
                    {
                        "read_id": read_id,
                        "sample_name": sample_name,
                        "position": (positions[index] + positions[index + 1]) / 2,
                    }
                )

    event_columns = ["read_id", "sample_name", "position"]
    init_df = pd.DataFrame(init_events, columns=event_columns)
    term_df = pd.DataFrame(term_events, columns=event_columns)
    init_df["position_norm"] = ((init_df["position"] - 1) % length_repeat) + 1
    term_df["position_norm"] = ((term_df["position"] - 1) % length_repeat) + 1

    # Compute read coverage across the entire reference implied by the number of rDNA repeats.
    # The coverage is then summed across all repeats to get the coverage per position in one repeat.
    length_ref = length_repeat * num_rdna_repeats
    coverage = np.zeros(length_ref)
    # I select one annotation per read to avoid double-counting reads with multiple forks for the coverage calculation.
    read_bounds = annotations.drop_duplicates(["sample_name", "read_id"])
    for read in read_bounds.itertuples(index=False):
        start = int(min(read.read_inf, read.read_sup))
        end = int(max(read.read_inf, read.read_sup))
        coverage[start:end] += 1

    coverage_reads = np.zeros(length_repeat)
    for start in range(0, length_ref, length_repeat):
        segment = coverage[start : start + length_repeat].copy()
        coverage_reads[: len(segment)] += segment

    coverage_frame = pd.DataFrame(
        {
            "x": np.arange(1, length_repeat + 1),
            "y": coverage_reads,
        }
    )
    coverage_values = coverage_frame["y"].to_numpy()

    ax_common[0].plot(
        coverage_frame.index,
        coverage_values,
        color="grey",
        linewidth=1.5,
    )
    ax_common[0].set_ylim([0, 2000])
    ax_common[0].set_ylabel("Read coverage\n(fold)", fontsize=11)
    ax_common[0].tick_params(axis="y", labelsize=12)

    # Compute fork coverage
    # If bin_size > 1, the coverage is calculated at the bin level, then averaged over the bin to get the average coverage per base in the bin.
    cov_df = []
    for fork in annotations.itertuples(index=False):
        if fork.direction == -1:
            start_fork, end_fork, direction = int(fork.x2), int(fork.x0), "left"
        else:
            start_fork, end_fork, direction = int(fork.x0), int(fork.x2), "right"
        cov_df.append(
            {
                "sample_name": fork.sample_name,
                "read_id": fork.read_id,
                "x": np.arange(start_fork, end_fork),
                "direction": direction,
            }
        )

    cov_df = pd.DataFrame(cov_df).explode("x")
    cov_df["x_single"] = ((cov_df["x"] - 1) % length_repeat) + 1
    counts_per_base = (
        cov_df.groupby(["x_single", "direction"])["read_id"]
        .nunique()
        .unstack(fill_value=0)
        .reindex(range(1, length_repeat + 1), fill_value=0)
    )
    for direction in ("left", "right"):
        if direction not in counts_per_base:
            counts_per_base[direction] = 0
    counts_per_base["x_bin"] = (
        np.ceil(counts_per_base.index / bin_size) * bin_size
    )
    counts = counts_per_base.groupby("x_bin")[["left", "right"]].mean()
    left_coverage = counts["left"].to_numpy()
    right_coverage = counts["right"].to_numpy()
    total_coverage = left_coverage + right_coverage

    ax_common[2].plot(counts.index, left_coverage, color_left, linewidth=1.5)
    ax_common[2].set_ylim([0, ylim_left])
    ax_common[2].set_ylabel("Leftward fork\ncoverage\n(fold)", fontsize=11)
    ax_common[2].tick_params(axis="y", labelsize=12)
    ax_common[3].plot(counts.index, right_coverage, color_right, linewidth=1.5)
    ax_common[3].set_ylim([0, ylim_right])
    ax_common[3].set_ylabel("Rightward fork\ncoverage\n(fold)", fontsize=11)
    ax_common[3].tick_params(axis="y", labelsize=12)
    ax_common[1].plot(counts.index, total_coverage, color_tot, linewidth=1.5)
    ax_common[1].set_ylim([0, ylim_tot])
    ax_common[1].set_ylabel("Fork\ncoverage (fold)", fontsize=11)
    ax_common[1].tick_params(axis="y", labelsize=12)

    # Compute RFD
    denominator = right_coverage + left_coverage
    rfd = np.divide(
        right_coverage - left_coverage,
        denominator,
        out=np.full(denominator.shape, np.nan, dtype=float),
        where=denominator != 0,
    )
    x_rfd = counts.index.to_numpy()
    ax_common[4].plot(x_rfd[rfd >= 0], rfd[rfd >= 0], "o", color=color_right, markersize=1)
    ax_common[4].plot(x_rfd[rfd < 0], rfd[rfd < 0], "o", color=color_left, markersize=1)
    low_coverage = (left_coverage + right_coverage) < 10
    ax_common[4].plot(x_rfd[low_coverage], rfd[low_coverage], "o", color=color_tot, markersize=1)
    ax_common[4].set_ylabel("RFD", fontsize=11)
    ax_common[4].set_ylim([-1, 1])
    ax_common[4].hlines(y=0, xmin=0, xmax=length_repeat + 1, linewidth=0.5)
    ax_common[4].tick_params(axis="y", labelsize=12)

    # Compute initiation and termination events and densities
    init_positions = init_df["position_norm"].to_numpy()
    for position in init_positions:
        ax_common[5].hlines(
            y=pos_yinit_graph,
            xmin=position - 50,
            xmax=position + 50,
            linewidth=10,
            color=color_init,
        )
    ax_common[5].set_ylim([-2, 6])
    ax_common[5].tick_params(axis="y", left=False, labelleft=False)
    ax_common[5].set_ylabel(
        f"Ini.   \nn = {len(init_positions)}",
        fontsize=12,
        rotation=0,
        labelpad=10,
        ha="right",
        va="center",
    )

    _, count_init = calculate_number_events(init_positions, window_event, step_event, length_repeat)
    coverage_binned = np.array([
            np.nanmean(coverage_values[start : start + window_event])
            for start in range(0, length_repeat, step_event)
        ])
    init_density = np.divide(
        count_init,
        coverage_binned * window_event,
        out=np.zeros_like(count_init, dtype=float),
        where=coverage_binned > 0,
    )
    event_x = np.arange(0, length_repeat, step_event) + window_event / 2
    ax_common[6].plot(event_x, init_density, color=color_init)
    ax_common[6].set_ylabel("Ini. \ndensity", fontsize=11, labelpad=10)
    ax_common[6].tick_params(axis="y", labelsize=12)

    term_positions = term_df["position_norm"].to_numpy()
    for position in term_positions:
        ax_common[7].hlines(
            y=pos_yterm_graph,
            xmin=position - 50,
            xmax=position + 50,
            linewidth=10,
            color=color_term,
        )
    ax_common[7].set_ylim([-2, 6])
    ax_common[7].tick_params(axis="y", left=False, labelleft=False)
    ax_common[7].set_ylabel(
        f"Ter.   \nn = {len(term_positions)}",
        fontsize=12,
        rotation=0,
        labelpad=10,
        ha="right",
        va="center",
    )

    _, count_term = calculate_number_events(
        term_positions, window_event, step_event, length_repeat
    )
    term_density = np.divide(
        count_term,
        coverage_binned * window_event,
        out=np.zeros_like(count_term, dtype=float),
        where=coverage_binned > 0,
    )
    ax_common[8].plot(event_x, term_density, color=color_term)
    ax_common[8].set_ylabel("Ter.  \ndensity", fontsize=11, labelpad=10)
    ax_common[8].tick_params(axis="y", labelsize=12)

    landmark_axis = ax_common[-1]
    plot_rdna_landmarks(landmark_axis, y=-2, num_repeats=1)
    landmark_axis.set_ylim([-3, -1])
    landmark_axis.axes.get_yaxis().set_visible(False)
    landmark_axis.set_xlabel("Position (bp)", fontsize=11)
    landmark_axis.set_xlim(left=0, right=length_repeat + 1)
    fig_common.tight_layout()
    return init_df, term_df


def build_statistics(all_annotations, fork_annotations, uncertain_annotations, init_df, term_df):
    samples = sorted(all_annotations["sample_name"].dropna().unique())
    rows = []
    for sample_name in ["ALL", *samples]:
        if sample_name == "ALL":
            all_sample = all_annotations
            forks_sample = fork_annotations
            uncertain_sample = uncertain_annotations
            init_sample = init_df
            term_sample = term_df
        else:
            all_sample = all_annotations[all_annotations["sample_name"] == sample_name]
            forks_sample = fork_annotations[fork_annotations["sample_name"] == sample_name]
            uncertain_sample = uncertain_annotations[uncertain_annotations["sample_name"] == sample_name]
            init_sample = init_df[init_df["sample_name"] == sample_name]
            term_sample = term_df[term_df["sample_name"] == sample_name]
        rows.append(
            {
                "sample": sample_name,
                "reads_annotated": all_sample[["sample_name", "read_id"]].drop_duplicates().shape[0],
                "fork_annotations": len(forks_sample),
                "reads_with_forks": forks_sample[["sample_name", "read_id"]].drop_duplicates().shape[0],
                "uncertain_annotations": len(uncertain_sample),
                "reads_with_uncertain_annotations": uncertain_sample[["sample_name", "read_id"]].drop_duplicates().shape[0],
                "initiations": len(init_sample),
                "terminations": len(term_sample),
            }
        )
    return pd.DataFrame(rows)


def plot_rdna_landmarks(axis, y=-0.08, num_repeats=10):
    """Draw rRNA genes, control elements, and Sal boxes for each repeat."""
    # rRNA genes
    rrna_genes = ((3658, 5526), (6596, 6753), (7933, 12971))
    # Upstream control element
    upstream_control_element = ((44683, 44731),)
    # Core control element, split across the repeat boundary
    core_control_element = ((44794, 44838), (1, 18))
    # Sal boxes - replication fork barriers
    sal_boxes = (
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
    )
    region_groups = (
        (rrna_genes, "grey", 0),
        (upstream_control_element, "k", 50),
        (core_control_element, "k", 50),
        (sal_boxes, "b", 50),
    )
    for repeat in range(num_repeats):
        offset = repeat * LENGTH_REPEAT
        for intervals, color, padding in region_groups:
            for start, end in intervals:
                axis.hlines(
                    y=y,
                    xmin=start - padding + offset,
                    xmax=end + padding + offset,
                    linewidth=10,
                    color=color,
                )


def plot_annotated_read(axis, fork_annotations, read_data, sample_name, read_id):
    """Plot fork annotations, events, and signal tracks for one read."""
    read_forks = fork_annotations[
        (fork_annotations["sample_name"] == sample_name)
        & (fork_annotations["read_id"] == read_id)
    ].sort_values("x0").reset_index(drop=True)

    for fork in read_forks.itertuples(index=False):
        x0, x1, x2 = fork.x0, fork.x1, fork.x2
        if fork.direction == 1:
            color = "r"
            axis.annotate(
                "",
                xy=(x2, 0.9),
                xytext=(x0, 0.9),
                arrowprops={
                    "arrowstyle": "-|>",
                    "color": color,
                    "lw": 2,
                    "shrinkA": 0,
                    "shrinkB": 0,
                    "mutation_scale": 12,
                },
            )
            axis.vlines(x=[x0, x1], ymin=0.88, ymax=0.92, linewidth=2, color=color)
            axis.text(x0 - 400, 0.95, "$x_0$", color=color, fontsize=15)
            axis.text(x1 - 200, 0.95, "$x_1$", color=color, fontsize=15)
            axis.text(x2 - 950, 0.95, "$x_2$", color=color, fontsize=15)
        elif fork.direction == -1:
            color = "b"
            axis.annotate(
                "",
                xy=(x2, 0.9),
                xytext=(x0, 0.9),
                arrowprops={
                    "arrowstyle": "-|>",
                    "color": color,
                    "lw": 2,
                    "shrinkA": 0,
                    "shrinkB": 0,
                    "mutation_scale": 12,
                },
            )
            axis.vlines(x=[x0, x1], ymin=0.88, ymax=0.92, linewidth=2, color=color)
            axis.text(x0 - 100, 0.95, "$x_0$", color=color, fontsize=15)
            axis.text(x1 - 300, 0.95, "$x_1$", color=color, fontsize=15)
            axis.text(x2, 0.95, "$x_2$", color=color, fontsize=15)

    for index in range(len(read_forks) - 1):
        direction_1 = read_forks.iloc[index]["direction"]
        direction_2 = read_forks.iloc[index + 1]["direction"]
        if direction_1 == -1 and direction_2 == 1:
            initiation_position = (
                read_forks.iloc[index]["x0"] + read_forks.iloc[index + 1]["x0"]
            ) / 2
            axis.vlines(
                x=initiation_position,
                ymin=0.70,
                ymax=0.80,
                color="mediumseagreen",
                linewidth=3,
            )
        elif direction_1 == 1 and direction_2 == -1:
            termination_position = (
                read_forks.iloc[index]["x2"] + read_forks.iloc[index + 1]["x2"]
            ) / 2
            axis.vlines(
                x=termination_position,
                ymin=0.70,
                ymax=0.80,
                color="rebeccapurple",
                linewidth=3,
            )

    signal_x = []
    for suffix, label, color in READ_SIGNAL_TRACKS:
        x_values = np.asarray(read_data[f"x_{suffix}"]).reshape(-1)
        y_values = np.asarray(read_data[f"y_{suffix}"]).reshape(-1)
        if not x_values.size or not y_values.size:
            continue
        axis.plot(x_values, y_values, color=color, linewidth=2, label=label)
        signal_x.append(x_values)

    plot_rdna_landmarks(axis)
    axis.set_ylim([-0.15, 1.05])
    if signal_x:
        finite_x = np.concatenate(signal_x)
        finite_x = finite_x[np.isfinite(finite_x)]
        if finite_x.size:
            axis.set_xlim(np.min(finite_x) - 50, np.max(finite_x) + 50)

    axis.set_title(f"{sample_name} | {read_id}")
    axis.set_ylabel("BrdU signal", fontsize=14)
    axis.set_xlabel("Position (bp)", fontsize=14)
    axis.tick_params(axis="x", labelsize=14)
    axis.tick_params(axis="y", labelsize=14)
    if axis.get_legend_handles_labels()[0]:
        axis.legend(fontsize=12, loc="upper right")
