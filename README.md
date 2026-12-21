# rDNA analysis workflows

## Description

This repository contains workflows and scripts for analysing nanopore
sequencing data from rDNA. The workflows are organised by analysis step. They can be run independently where appropriate. 
Instructions for downloading the input data and the reference used are available in the paper.

## Workflows

| Folder | Description |
|---|---|
| `workflows/0.sequence_analysis` | Maps nanopore reads to a reference, calculates and plots coverage, and reports mapping statistics. |
| `workflows/1.basecalling` | Runs Megalodon basecalling for BrdU and DNA methylation using the supplied Conda environment. A GPU is required. |
| `workflows/2.reads_preselection` | Selects reads using Matching Pursuit and quantile-based selection, then prepare reads for annotation. |
| `workflows/3.annotation` | Provides a Shiny application for manually annotating replication forks in prepared read data. |
| `workflows/4.forks_analysis` | Analyses annotated reads and replication data, including fork statistics and replication profiles. |
| `workflows/5.methylation_analysis` | Analyses methylation in rDNA repeats, including methylation profiles, statistics, and Markov-chain simulations. |
| `workflows/6.methylation_vs_replication` | Compares replication profiles between reads classified by methylation of the transcription unit. |


## Installation

Clone or download the repository. Create and activate the Conda environment
specified for the workflow you want to run. Some workflows also require
software that is not installed through their Conda environment, such as
Nextflow or command-line mapping tools. For detailed instructions, see the
README in the corresponding workflow folder. Workflows 0, 4, 5, and 6 share the
`rdna-analysis` Conda environment defined in
`workflows/0.sequence_analysis/environment-analysis.yml`.

## Acknowledgements

I would like to thank Jean-Michel Arbona, Alan Tourancheau, Clara Lage,
Laurent Lacroix, and Etienne Jean for sharing code that contributed to these
workflows. Some of this code is used as provided, while other parts have been
adapted for the analyses in this repository.
