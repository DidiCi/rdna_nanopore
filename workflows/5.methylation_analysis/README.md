# Methylation analysis

## Description

This workflow contains a script for analysing methylation in rDNA reads. It
loads methylation values from one or more BAM files, calculates the mean
methylation for each rDNA repeat and intergenic spacer, and creates the
requested profile plots, summary statistics, and Markov-chain simulations.

## Requirements

This workflow shares the `rdna-analysis` Conda environment with workflows 0, 4
and 6. Create and activate it from the repository root if needed:

```bash
conda env create -f workflows/0.sequence_analysis/environment-analysis.yml
conda activate rdna-analysis
```

## Run the analysis

Pass one or more BAM files with `--bam` and choose an output directory:

```powershell
python workflows\5.methylation_analysis\methylation_analysis.py `
    --bam data\sample1_methylation.bam `
    --bam data\sample2_methylation.bam `
    --chromosome chr10R `
    --output-dir results\5.methylation_analysis
```

By default, the script uses a resolution of 100 bp, considers 10 rDNA
repeats, applies a methylation threshold of 0.5 to transcription-unit repeat
means, and runs two Markov simulations.
`--chromosome` selects the reference sequence containing the rDNA array; use
`--seed` to make the simulations reproducible.

The output directory contains:

- `mean_methylation_transcription_unit.png`: mean methylation distribution over
  the transcription unit.
- `mean_methylation_intergenic_spacer.png`: mean methylation distribution
  over the intergenic spacer.
- `average_profile_unmethylated_repeats.png` and
  `average_profile_methylated_repeats.png`: average profiles
  for repeat positions classified as unmethylated or methylated.
- `theoretical_geometric_repeat_run_lengths.png`: theoretical geometric
  distributions for methylated and unmethylated repeat runs.
- `methylation_statistics.txt`: methylation proportions and counts, adjacent
  repeat transition statistics, chi-square test, and both simulation results.

Run the script with `--help` to see all available options.
