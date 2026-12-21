# Based on code provided by Clara Lage

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd

from Dictionaries_allreads import DictionaryData
from MP_allreads import MatchingPursuit
from bam_tools import load_read_bam_multi


error_base = 0.75
minimum_height_of_forks = 0.2
max_score_thres = 0.78

t1 = 1
t2 = 3
noise = 0.02
hight = 0.35
size_dic_value = 10
K = 10
min_alpha = minimum_height_of_forks / hight


def process_model(bam_path, model_name, output_path, dictionary, dictionary_data):
    data = load_read_bam_multi(
        bam_path,
        res=100,
        chs=["chr10R"],
        tqdm_do=True,
        threads=1,
        remove_less_than=0,
    )

    filtered = {}
    for read_id, read_data in data.items():
        if len(read_data[1]["B"]) < 100 or read_data[0]["mapped_chrom"] == "chrM":
            continue
        filtered[read_id] = read_data

    read_names = []
    alpha_vec = []
    score_vec = []
    size_vec = []
    na_vec = []

    start = time.time()
    size_sample = len(list(filtered.keys()))
    print(f"{model_name}: {size_sample} reads after length filtering")

    for r, read_name in enumerate(filtered):
        if r % 10000 == 0:
            print(f"{model_name}: read {r}")

        Brdu = filtered[read_name][1]["B"]
        na_number = len(np.isnan(Brdu)[np.isnan(Brdu) == True])
        Brdu[np.isnan(Brdu)] = 0
        size = len(Brdu)

        if len(Brdu) > 100 and np.max(Brdu) > 0.1:
            MP = MatchingPursuit(dictionary, Brdu, dat=dictionary_data)
            alpha, _, score = MP.MP(error=error_base)

            if np.max(score) > error_base and np.max(alpha[:, :]) > min_alpha:
                read_names.append(read_name)
                alpha_vec.append(alpha)
                score_vec.append(score)
                size_vec.append(size)
                na_vec.append(na_number)

    df_mp = pd.DataFrame(
        {
            "read_id": read_names,
            "alpha": alpha_vec,
            "score": score_vec,
            "size": size_vec,
            "na_number": na_vec,
            "error_base": [error_base] * len(read_names),
            "min_alpha": [min_alpha] * len(read_names),
            "tau1": [t1] * len(read_names),
            "tau2": [t2] * len(read_names),
            "noise": [noise] * len(read_names),
            "hight": [hight] * len(read_names),
            "K": [K] * len(read_names),
            "size_dic": [size_dic_value] * len(read_names),
            "minimum_height_of_forks": [minimum_height_of_forks]
            * len(read_names),
        }
    )
    df_mp.to_pickle(output_path)
    print(f"{model_name}: selected {len(df_mp)} reads; elapsed {time.time() - start:.1f} s")
    return df_mp


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Select the union of reads passing Matching Pursuit preselection "
            "for models 3 and 8."
        )
    )
    parser.add_argument("--sample", required=True, help="Sample name used in output filenames.")
    parser.add_argument("--bam-model3", required=True, type=Path, help="Raw model 3 BAM file.")
    parser.add_argument("--bam-model8", required=True, type=Path, help="Raw model 8 BAM file.")
    parser.add_argument(
        "--output-dir",
        required=True,
        type=Path,
        help="Directory for model result pickles and the union read-ID list.",
    )
    args = parser.parse_args()

    for bam_path in (args.bam_model3, args.bam_model8):
        if not bam_path.is_file():
            parser.error(f"BAM file does not exist: {bam_path}")

    args.output_dir.mkdir(parents=True, exist_ok=True)

    dictionary_data = DictionaryData(
        K,
        tau1=t1,
        tau2=t2,
        a=noise,
        h=hight,
        size_dic=size_dic_value,
    )
    dictionary = dictionary_data.GenerateConvDictionary()

    df3 = process_model(
        args.bam_model3,
        "model 3",
        args.output_dir / f"MPresults_{args.sample}_model3.df",
        dictionary,
        dictionary_data,
    )
    df8 = process_model(
        args.bam_model8,
        "model 8",
        args.output_dir / f"MPresults_{args.sample}_model8.df",
        dictionary,
        dictionary_data,
    )

    df3["max_score"] = df3["score"].apply(np.max)
    df8["max_score"] = df8["score"].apply(np.max)
    read_id3 = df3[df3.max_score > max_score_thres].read_id.values
    read_id8 = df8[df8.max_score > max_score_thres].read_id.values
    union_read_id = list(set(np.concatenate([read_id3, read_id8])))

    union_path = args.output_dir / f"union_readid_{args.sample}_MP.txt"
    with union_path.open("w") as output_file:
        for read_id in union_read_id:
            output_file.write(f"{read_id}\n")

    print(f"Wrote {len(union_read_id)} read IDs to {union_path}")


if __name__ == "__main__":
    main()
