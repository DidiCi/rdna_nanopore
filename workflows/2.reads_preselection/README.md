# Read preselection

## Description

This workflow selects rDNA reads for annotation using Matching Pursuit (MP)
and quantile-based criteria. The Nextflow pipeline intersects the selected
read IDs, filters BAM and DNAscent data, and prepares annotation input files.

## Requirements

The MP script uses the `rdna-read-preselection` Conda environment. Create and
activate it from the repository root:

```bash
conda env create -f workflows/2.reads_preselection/environment-read-preselection.yml
conda activate rdna-read-preselection
```

The pipeline also requires Nextflow and `samtools`, which are not included in
the Conda environment.

## Run the workflow

### Matching Pursuit preselection

Run the MP script from the repository root, providing the sample name, model 3
and model 8 BAM files, and output directory:

```powershell
python workflows\2.reads_preselection\matching_pursuit_preselection.py `
    --sample SAMPLE `
    --bam-model3 data\SAMPLE\model3.bam `
    --bam-model8 data\SAMPLE\model8.bam `
    --output-dir results\2.reads_preselection\SAMPLE
```

The script produces `MPresults_SAMPLE_model3.df`,
`MPresults_SAMPLE_model8.df`, and `union_readid_SAMPLE_MP.txt`. Use the union
list as input to the Nextflow pipeline. Run `--help` for the available
options.

### Quantile-filtering and annotation preparation

Run the pipeline for one sample at a time. Copy
`workflows/2.reads_preselection/pipeline/quantile_analysis.example.config`,
then compile the file with the information
for the sample to be analyzed. The MP-list path must
point to the `union_readid_SAMPLE_MP.txt` produced above. The example config
uses local execution; for cluster execution, use a specific config with the
appropriate executor and resource settings.

Run from the repository root, setting the pipeline file, Nextflow work
directory, and config path:

```bash
nextflowFile=/absolute/path/to/workflows/2.reads_preselection/pipeline/quantile_analysis_pipeline.nf
nextflowWorkDir=/absolute/path/to/nextflow-work
nextflowConfig=/absolute/path/to/SAMPLE.config
nextflow run "$nextflowFile" -w "$nextflowWorkDir" -c "$nextflowConfig"
```

The workflow writes the read IDs selected by both methods to
`listid_intersection.txt` and prepares the corresponding reads for annotation
in `annotation_chunks/`, ready to use in the annotation workflow.
