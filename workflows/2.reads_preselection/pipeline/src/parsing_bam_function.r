#!/usr/bin/env Rscript
# Code provided by Laurent Lacroix

' Rscript to parse megalodon data.

Usage:
    parsing_bam_function -i=FILE -p=PATH

Mandatory arguments:
    -i FILE, --in_file FILE  Bam file
    -p PATH, --path PATH  Path of bam file

' -> doc
library(docopt)
args = docopt(doc)
suppressWarnings(suppressMessages(library(tidyverse)))

nc=10L

setwd(args$path)

`%+%` <- paste0
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[[1]])))
source(file.path(script_dir, "Parsing_function4megalodon_nosmooth.r"))

outf <- strsplit(args$in_file, split = '.bam')
mega_parsing(bam.in=args$in_file,out.file=outf,ncores=nc)
gc()

### cleaning

# This part of the script used our parsing function
# the nc parameter should be used to set the number of core available
# keeping in mind that R uses a lot of memory.
# the parsing script output both smoothed and raw BrdU probability data.
