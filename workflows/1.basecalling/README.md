# Basecalling

## Description

This workflow contains two Bash scripts for BrdU and DNA methylation
basecalling with Megalodon 2.3.4, Guppy 4.5.4, and Mappy 2.26.

## Requirements

The scripts require:

- the Conda environment `rdna-basecalling`;
- a GPU.

For custom nanopore models, copy both the `.cfg` file and the model file into the Guppy `data` directory.

To create the Conda environment from the supplied YAML file, run:

```bash
conda env create -f workflows/1.basecalling/environment-basecalling.yml
```

## Run the scripts

### BrdU basecalling

`basecalling_brdu.sh` runs three consecutive Megalodon analyses using BrdU
models 1, 2, and 3. Each analysis writes basecalls, modified basecalls, and
mappings.

Run the script with:

```bash
bash basecalling_brdu.sh INPUT REF OUTPUT GUPPY_SERVER_PATH
```

### DNA methylation

`basecalling_methylation.sh` runs one Megalodon analysis using the specified
Guppy configuration. It reports methylation at CG motifs with
`--mod-motif m CG 0`.

Run the script with:

```bash
bash basecalling_methylation.sh INPUT REF OUTPUT CFG GUPPY_SERVER_PATH
```