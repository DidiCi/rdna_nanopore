#!/usr/bin/env bash
set -euo pipefail

usage() {
	printf 'To run the mapping analysis: %s SAMPLE_NAME FASTQ_PATH REFERENCE_PATH OUTPUT_DIR [REFERENCE_NAME] [THREADS]\n' "$0" >&2
}

if [[ $# -lt 4 || $# -gt 6 ]]; then
	usage
	exit 1
fi

SAMPLE_NAME=$1
FASTQ_PATH=$2
REFERENCE_PATH=$3
OUTPUT_DIR=$4
REFERENCE_NAME=${5:-$(basename "$REFERENCE_PATH")}
THREADS=${6:-10}

command -v minimap2 >/dev/null
command -v samtools >/dev/null
command -v bedtools >/dev/null

REFERENCE_NAME=${REFERENCE_NAME%.fa}
REFERENCE_NAME=${REFERENCE_NAME%.fasta}
REFERENCE_NAME=${REFERENCE_NAME%.fna}
OUTPUT_DIR="$OUTPUT_DIR/coverage/$REFERENCE_NAME"
mkdir -p "$OUTPUT_DIR"

# Define output files once to keep the workflow readable.
SAM_FILE="$OUTPUT_DIR/${SAMPLE_NAME}_${REFERENCE_NAME}.sam"
BAM_FILE="$OUTPUT_DIR/${SAMPLE_NAME}_${REFERENCE_NAME}.bam"
SORTED_BAM="$OUTPUT_DIR/${SAMPLE_NAME}_${REFERENCE_NAME}.sort.bam"
NOSEC_BAM="$OUTPUT_DIR/${SAMPLE_NAME}_${REFERENCE_NAME}_nosec.sort.bam"
NOSUPSEC_BAM="$OUTPUT_DIR/${SAMPLE_NAME}_${REFERENCE_NAME}_nosupsec.sort.bam"

# Map reads to the selected reference.
minimap2 -ax map-ont -t "$THREADS" "$REFERENCE_PATH" "$FASTQ_PATH" > "$SAM_FILE"

# Convert, sort, and filter the alignment.
samtools view -b --threads "$THREADS" "$SAM_FILE" > "$BAM_FILE"
samtools sort "$BAM_FILE" -o "$SORTED_BAM"
# Filter out secondary alignments for downstream analysis.
samtools view -b --threads "$THREADS" -F 0x100 "$SORTED_BAM" > "$NOSEC_BAM"
# Filter out secondary and supplementary alignments for downstream analysis.
samtools view -b --threads "$THREADS" -F 0x900 "$SORTED_BAM" > "$NOSUPSEC_BAM"

rm "$SAM_FILE" "$BAM_FILE"

# Index BAM files for downstream analysis.
samtools index "$SORTED_BAM"
samtools index "$NOSEC_BAM"
samtools index "$NOSUPSEC_BAM"

# Calculate genome coverage.
bedtools genomecov -ibam "$SORTED_BAM" -bga > "${SORTED_BAM%.bam}.bedgraph"
bedtools genomecov -ibam "$NOSEC_BAM" -bga > "${NOSEC_BAM%.bam}.bedgraph"
bedtools genomecov -ibam "$NOSUPSEC_BAM" -bga > "${NOSUPSEC_BAM%.bam}.bedgraph"

# Save mapping statistics.
samtools flagstat "$SORTED_BAM" > "$OUTPUT_DIR/stat_mapping_${SAMPLE_NAME}_${REFERENCE_NAME}.txt"
samtools flagstat "$NOSEC_BAM" > "$OUTPUT_DIR/stat_mapping_${SAMPLE_NAME}_${REFERENCE_NAME}_nosec.txt"
samtools flagstat "$NOSUPSEC_BAM" > "$OUTPUT_DIR/stat_mapping_${SAMPLE_NAME}_${REFERENCE_NAME}_nosupsec.txt"









