#!/bin/bash

set -euo pipefail

if [[ $# -ne 4 ]]; then
    echo "To use: $0 INPUT REF OUTPUT GUPPY_SERVER_PATH" >&2
    exit 1
fi

INPUT=$1
REF=$2
OUTPUT=$3
GUPPY_SERVER_PATH=$4

conda activate rdna-basecalling

megalodon "$INPUT" \
    --outputs basecalls mod_basecalls mod_mappings \
    --reference "$REF" \
    --output-dir "${OUTPUT}_mdl1_me2.3.4_gu4.5.4_ma2.26" \
    --guppy-server-path "$GUPPY_SERVER_PATH" \
    --guppy-config BrdU_modl1_dna_r9.4.1_450bps_modbases_hac.cfg \
    --disable-mod-calibration --overwrite --device cuda:0 --processes 20 \
    --guppy-timeout 90 --mod-min-prob 0

megalodon "$INPUT" \
    --outputs basecalls mod_basecalls mod_mappings \
    --reference "$REF" \
    --output-dir "${OUTPUT}_mdl3_me2.3.4_gu4.5.4_ma2.26" \
    --guppy-server-path "$GUPPY_SERVER_PATH" \
    --guppy-config BrdU_modl3_dna_r9.4.1_450bps_modbases_hac.cfg \
    --disable-mod-calibration --overwrite --device cuda:0 --processes 20 \
    --guppy-timeout 90 --mod-min-prob 0

megalodon "$INPUT" \
    --outputs basecalls mod_basecalls mod_mappings \
    --reference "$REF" \
    --output-dir "${OUTPUT}_mdl8_me2.3.4_gu4.5.4_ma2.26" \
    --guppy-server-path "$GUPPY_SERVER_PATH" \
    --guppy-config BrdU_modl8_dna_r9.4.1.cfg \
    --disable-mod-calibration --overwrite --device cuda:0 --processes 20 \
    --guppy-timeout 90 --mod-min-prob 0

conda deactivate