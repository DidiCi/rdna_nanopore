# Methylation versus replication

## Description

This workflow compares rDNA replication profiles for annotated reads classified
as methylated or unmethylated in the transcription unit. It creates one figure for each methylation class.

## Requirements

This workflow shares the `rdna-analysis` Conda environment with workflows 0, 4
and 5. Create and activate it from the repository root if needed:

```bash
conda env create -f workflows/0.sequence_analysis/environment-analysis.yml
conda activate rdna-analysis
```

## Inputs

The script requires: 

- One annotation directory per sample, containing `.rds` fork-annotation
  files.
- The methylation BAM corresponding to each annotation sample.
- The pickle created by
  `workflows/4.forks_analysis/create_reads_pickle.py` for the same samples.

The sample names supplied for annotations and BAM files must match exactly.

## Run the analysis

Pass matching `--sample` and `--bam` entries for each sample:

```powershell
python workflows\6.methylation_vs_replication\methylation_vs_replication.py `
    --sample "SAMPLE_A=data\SAMPLE_A\tracks_done" `
    --sample "SAMPLE_B=data\SAMPLE_B\tracks_done" `
    --bam "SAMPLE_A=data\SAMPLE_A\methylation.bam" `
    --bam "SAMPLE_B=data\SAMPLE_B\methylation.bam" `
    --reads-pickle results\df_chunk.pkl `
    --output-dir results\6.methylation_vs_replication
```

Use `--help` to see all available options.

## Outputs

The output directory contains:

- `profile_TU_unmeth.png` and `profile_TU_meth.png`: replication profiles for
  unmethylated and methylated reads, respectively.
- `profile_TU_unmeth_stats.txt` and `profile_TU_meth_stats.txt`: files containing the number of annotated reads, initiations, and terminations, along
with initiation and termination counts in the intergenic spacer (IGS),
transcription unit (TU), and replication fork barrier (RFB).
