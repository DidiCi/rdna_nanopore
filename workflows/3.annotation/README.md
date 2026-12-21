# Annotation

## Description

This workflow provides a Shiny application for manually annotating replication
forks in rDNA read datasets.

The application displays positional landmarks based on the reference sequence
used in the paper. If a different reference is used, update or delete the landmark
coordinates.

The application loads prepared `.rds` files, displays read signals, and allows
users to record fork positions. Annotations are saved as `.rds` files for
downstream analysis.

## Requirements

Create and activate the `rdna-annotation` Conda environment from the
repository root:

```bash
conda env create -f workflows/3.annotation/environment-annotation.yml
conda activate rdna-annotation
```

## Input data

The application uses local storage by default. Create a separate folder for
each sample, with a copy of `app.R`, `samples.csv`, and the input data:

```text
workflows/3.annotation/
├── <SAMPLE_NAME_1>/
│   ├── app.R
│   ├── samples.csv
│   ├── data_<SAMPLE_NAME_1>/
│   │   └── reads_toannotate/
│   │       └── chunk_1.rds
└── <SAMPLE_NAME_2>/
    ├── app.R
    ├── samples.csv
    ├── data_<SAMPLE_NAME_2>/
    │   └── reads_toannotate/
    │       └── chunk_1.rds

```

The name in each `data_<SAMPLE_NAME>` directory must also appear in the
`sample` column of the corresponding `samples.csv`.

Example `samples.csv`:

```csv
sample,strain,pulse_duration,pulse_conc,chase_conc,notes
<SAMPLE_NAME>,human,4min+2hours,100uM,1000UM,<...>
```

## Run the application

From the selected sample directory, run:

```bash
Rscript app.R
```

Then open the following address in a browser:

```text
http://localhost:9999
```

## Outputs

When running locally, the application creates these directories in the
selected sample folder; you do not need to create them in advance:

```text
<SAMPLE_NAME>/
├── reads_annotating/
├── reads_done/
└── tracks_done/
```

During annotation, input files are temporarily moved to `reads_annotating/`.

After saving an annotation:

- the annotated fork table is written to `tracks_done/`;
- the processed input file is moved to `reads_done/`.

The annotation output filename contains the input name, date and time, and annotator name.
