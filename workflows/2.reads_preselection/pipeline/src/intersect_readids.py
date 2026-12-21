#!/usr/bin/env python3

import argparse
from pathlib import Path


def read_ids(path):
    with Path(path).open() as input_file:
        return {line.strip() for line in input_file if line.strip()}


def main():
    parser = argparse.ArgumentParser(
        description="Intersect the quantile-selected read IDs with MP-selected IDs."
    )
    parser.add_argument("--read_id_union", required=True)
    parser.add_argument("--read_id_mp", required=True)
    parser.add_argument("--output", default="listid_intersection.txt")
    args = parser.parse_args()

    union_read_ids = read_ids(args.read_id_union)
    mp_read_ids = read_ids(args.read_id_mp)
    intersection = sorted(union_read_ids & mp_read_ids)

    with Path(args.output).open("w") as output_file:
        for read_id in intersection:
            output_file.write(f"{read_id}\n")

    print(f"Wrote {len(intersection)} intersecting read IDs to {args.output}")


if __name__ == "__main__":
    main()
