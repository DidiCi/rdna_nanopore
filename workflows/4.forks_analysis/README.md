# Fork analysis

## Description

This workflow contains scripts for analysing fork annotations and BrdU signal
tracks for rDNA reads. The workflow
summarises annotations, plot coverage/RFD, and create a PDF of randomly
selected annotated reads.

The scripts share functions in `forks_analysis_utils.py`. Workflows 4, 5, and 6 use the
same Conda environment, defined in
`workflows/0.sequence_analysis/environment-analysis.yml`.

## Requirements

Create and activate the shared Conda environment from the repository root:

```bash
conda env create -f workflows/0.sequence_analysis/environment-analysis.yml
conda activate rdna-analysis
```

## Run the workflow

1. Run `create_reads_pickle.py` to prepare a pickle file for the subsequent analyses.
2. Use the resulting pickle with `annotation_stats_and_plot_rfd.py` to calculate
   annotation statistics and create the coverage/RFD figure.
3. Use the same pickle with `plot_random_reads.py` to create a PDF containing
   one randomly selected annotated read per page.

If a read has annotations from multiple annotators, one
annotator is retained for that read, along with all of that annotator's fork
segments.

### 1. Create the reusable read pickle

Pass matching `--reads` and `--annotations` entries for every sample. The name
before `=` must match for each pair:

```powershell
python workflows\4.forks_analysis\create_reads_pickle.py `
    --reads "DC46=data\DC46\reads_done" `
    --reads "DC47=data\DC47\reads_done" `
    --annotations "DC46=data\DC46\tracks_done" `
    --annotations "DC47=data\DC47\tracks_done" `
    --output results\df_chunk.pkl
```

### 2. Summarise annotations and plot coverage/RFD

Pass one `--sample NAME=ANNOTATION_DIR` option for each sample, together with
the pickle created in step 1:

```powershell
python workflows\4.forks_analysis\annotation_stats_and_plot_rfd.py `
    --sample "DC46=data\DC46\tracks_done" `
    --sample "DC47=data\DC47\tracks_done" `
    --reads-pickle results\df_chunk.pkl `
    --output-dir results\4.forks_analysis
```

The output directory contains:

- `annotation_statistics.csv`: pooled (`ALL`) and per-sample counts of
  annotated reads, fork annotations, uncertain annotations, initiations, and
  terminations.
- `fork_coverage_rfd.tiff`: read and fork coverage, replication fork directionality profile,
  initiation/termination positions and densities, and rDNA landmarks.

### 3. Plot random annotated reads

Pass the same sample annotation directories and reads pickle. By default, the
script selects 20 reads at random and writes one read per PDF page:

```powershell
python workflows\4.forks_analysis\plot_random_reads.py `
    --sample "DC46=data\DC46\tracks_done" `
    --sample "DC47=data\DC47\tracks_done" `
    --reads-pickle results\df_chunk.pkl `
    --output results\random_reads.pdf
```

Use `--number-reads` to choose a different number of reads. Each page shows the
selected read's model signal tracks, fork directions and coordinates,
initiation/termination marks, and rDNA landmarks.

Run any script with `--help` to see all available options.
