# Sequence analysis

## Description

This workflow maps nanopore long reads to an rDNA reference and summarises the
resulting alignments and coverage.

It consists of three steps:

1. Map reads and calculate coverage with `mapping_analysis_rdna_enrich.bash`.
2. Plot coverage from one or more BedGraph files with `plot_coverage.py`.
3. Calculate read and mapping statistics from a BAM file with `mapping_stats.py`.

`coverage_analysis_utils.py` contains functions shared by the Python scripts.

## Requirements

The Bash script `mapping_analysis_rdna_enrich.bash` requires these command-line tools to be available in `PATH`:

- `minimap2`
- `samtools`
- `bedtools`

The Python scripts use the `rdna-analysis` Conda environment, which
also supports workflows 4, 5, and 6. Create and activate it from the
repository root:

```bash
conda env create -f workflows/0.sequence_analysis/environment-analysis.yml
conda activate rdna-analysis
```

## Run the workflow

### 1. Map reads and calculate coverage

`mapping_analysis_rdna_enrich.bash` maps a FASTQ file to a reference FASTA file, calculates BedGraph coverage, and writes mapping statistics.

```bash
bash mapping_analysis_rdna_enrich.bash \
    SAMPLE_NAME \
    FASTQ_PATH \
    REFERENCE_PATH \
    OUTPUT_DIR \
    [REFERENCE_NAME] \
    [THREADS]
```

If `REFERENCE_NAME` is omitted, it is taken from the reference filename. If
`THREADS` is omitted, the default is 10.

The output directory contains the sorted BAM files and indexes, BedGraph files,
and mapping-statistics text files:

```text
OUTPUT_DIR/
└── coverage/
    └── REFERENCE_NAME/
        ├── SAMPLE_REFERENCE.sort.bam
        ├── SAMPLE_REFERENCE.sort.bam.bai
        ├── SAMPLE_REFERENCE_nosec.sort.bam
        ├── SAMPLE_REFERENCE_nosec.sort.bam.bai
        ├── SAMPLE_REFERENCE_nosupsec.sort.bam
        ├── SAMPLE_REFERENCE_nosupsec.sort.bam.bai
        ├── SAMPLE_REFERENCE.sort.bedgraph
        ├── SAMPLE_REFERENCE_nosec.sort.bedgraph
        ├── SAMPLE_REFERENCE_nosupsec.sort.bedgraph
        ├── stat_mapping_SAMPLE_REFERENCE.txt
        ├── stat_mapping_SAMPLE_REFERENCE_nosec.txt
        └── stat_mapping_SAMPLE_REFERENCE_nosupsec.txt
```

### 2. Plot coverage

`plot_coverage.py` reads one or more BedGraph files and creates a coverage
figure. Pass each input file as `LABEL=FILE`; the label is used in the figure legend.

Run it from the repository root:

```bash
python workflows/0.sequence_analysis/plot_coverage.py \
    --coverage "Control=data/coverage/control.bedgraph.gz" \
    --coverage "Sample1=data/coverage/sample1.bedgraph.gz" \
    --output results/0.sequence_analysis/coverage.tiff
```

The options are:

- `--coverage LABEL=FILE`: repeat this option for each sample.
- `--output`: output image path.
- `--chromosome`: reference contig to analyse; default is `chr10R`.
- `--repeat-length`: rDNA repeat length in bp; default is `44838`.
- `--window`: rolling-mean window in bp; default is `500`.

### 3. Calculate mapping statistics

`mapping_stats.py` calculates statistics on the alignments from the BAM file.

Run it from the repository root:

```bash
python workflows/0.sequence_analysis/mapping_stats.py \
    --bam results/0.sequence_analysis/coverage/REFERENCE_NAME/SAMPLE_NAME_REFERENCE_NAME.sort.bam \
    --sample-name SAMPLE_NAME \
    --output-dir results/0.sequence_analysis \
    --chromosome chr10R \
    --repeat-length 44838
```

The script prints the statistics to the terminal and writes
`OUTPUT_DIR/SAMPLE_mapping_statistics.csv`.
