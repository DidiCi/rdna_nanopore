#!/bin/bash

set -euo pipefail

if [[ $# -ne 5 ]]; then
    echo "To use: $0 INPUT REF OUTPUT CFG GUPPY_SERVER_PATH" >&2
    exit 1
fi

INPUT=$1
REF=$2
OUTPUT=$3
CFG=$4
GUPPY_SERVER_PATH=$5

conda activate rdna-basecalling

megalodon "$INPUT" \
    --outputs mod_mappings \
    --reference "$REF" \
    --output-dir "$OUTPUT" \
    --guppy-server-path "$GUPPY_SERVER_PATH" \
    --guppy-config "$CFG" \
    --mod-motif m CG 0 \
    --disable-mod-calibration --overwrite --device cuda:0 --processes 18 \
    --guppy-timeout 900 --mod-min-prob 0

conda deactivate