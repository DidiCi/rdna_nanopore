# Code provided by Alan Tourancheau

library(dplyr)
library(foreach)
library(tibble)
library(purrr)
library(RcppRoll)
library(tidyr)
library(stringr)
library(progressr)
library(doFuture)
library(readr)
library(doMC)

nb_threads <- 29

registerDoFuture()

options(future.rng.onMisuse="ignore")
handlers(global = TRUE)

read.rDNA.data <- function(path_data, sample_id, sample_col, length_rDNA){
    nfs_data <- readRDS(path_data) %>%
        dplyr::filter(chrom=="chr10R") %>%
        # mutate(start=start %% length_rDNA, end=end %% length_rDNA) %>%
        # mutate(signalr=map(signalr, ~ dplyr::mutate(.x, positions=positions %% length_rDNA, signal=signal, Bprob=Bprob)))
        mutate(signalr=map(signalr, ~ dplyr::rename(.x, avg=signal))) %>%
        mutate(signalr=map(signalr, ~ dplyr::mutate(.x, positions=positions - (min(positions) %/% length_rDNA) * length_rDNA, Bprob=Bprob)))

    nfs_data$sample <- sample_id
    nfs_data$sample_col <- sample_col

    return(nfs_data)
}

dnascent.smoothing <- function(signal){
    signal <- tibble(x=seq(min(signal$x), max(signal$x))) %>%
        left_join(signal, by="x") %>%
        mutate(Bprob=y, positions=x - (min(x) %/% length_rDNA) * length_rDNA) %>%
        mutate(avg=roll_mean(Bprob, by=1, align="center", n=100, na.rm=TRUE, fill=NA)) %>%
        # mutate(signal=roll_mean(avg, by=1, align="center", weights=dnorm(1:2500,1251,300), normalize=TRUE, na.rm=TRUE, fill=NA)) %>%
        # mutate(signal=roll_mean(avg, by=1, align="center", n=200, na.rm=TRUE, fill=NA)) %>%
        drop_na() %>%
        dplyr::select(-y, -x) %>%
        dplyr::select(positions, Bprob, avg)

    return(signal)
}

local.smoothing <- function(signal){
    signal <- tibble(x=seq(min(signal$x), max(signal$x))) %>%
        left_join(signal, by="x") %>%
        # mutate(avg=roll_mean(raw, by=1, align="center", n=100, na.rm=TRUE, fill=NA)) %>%
        mutate(signal=roll_mean(avg, by=1, align="center", n=200, na.rm=TRUE, fill=NA)) %>%
        drop_na()

    return(signal)
}

prepare.annotation.rDNA.complete <- function(datasets_path, length_rDNA, sample_id, list_file_id, list_file_col){
    list_path_file <- list.files(path=datasets_path, pattern="_smdata.rds", full.names=TRUE)
    nfs_data_all <- foreach(data_idx=seq(1, length(list_path_file)), .combine=rbind) %do% {
        nfs_data <- read.rDNA.data(list_path_file[data_idx], list_file_id[data_idx], list_file_col[data_idx], length_rDNA)

        return(nfs_data)
    }

    list_path_file <- list.files(path=datasets_path, pattern="tsv.gz", full.names=TRUE)
    registerDoMC(nb_threads)
    dnascent_data_chr10R <- foreach(data_idx=seq(1, length(list_path_file)), .combine=rbind) %dopar% {
        print(paste0(data_idx,"/",length(list_path_file)))
        nested_data <- read_tsv(list_path_file[data_idx], show_col_types=FALSE, progress=FALSE) %>%
            # dplyr::filter(read_id %in% list_read_id$V1) %>%
            dplyr::filter(chrom=="chr10R") %>%
            group_by(read_id, chrom, start, end, strand) %>%
            nest(data = c(x, y)) %>%
            ungroup()

        return(nested_data)
    }
    registerDoSEQ()
    saveRDS(dnascent_data_chr10R, file=paste0(datasets_path, "/all_reads.chr10R.RDS"))

    dnascent_data_chr10R_clean <- dnascent_data_chr10R %>%
        ungroup() %>%
        mutate(signalr=list(data), strand=ifelse(strand=="fwd","+","-"), gap_pos=NA, sample="rDNA_DNAscent_v1", sample_col=list_file_col[match("rDNA_DNAscent_v1", list_file_id)]) %>%
        dplyr::select("read_id","chrom","start","end","strand","gap_pos","signalr","sample","sample_col") %>%
        mutate(signalr=map(signalr[[1]], dnascent.smoothing))

    final_dataset <- rbind(nfs_data_all, dnascent_data_chr10R_clean) %>%
        dplyr::rename("read_chrm"="chrom", "read_strand"="strand", "read_start"="start", "read_end"="end", "signal"="signalr") %>%
        dplyr::filter(!is.na(read_id)) %>%
        mutate(signal=map(signal, ~ dplyr::rename(.x, x=positions, raw=Bprob))) %>%
        mutate(signal=map(signal, local.smoothing)) %>%
        mutate(signal=map2(signal, sample, ~ mutate(.x, sample=.y))) %>%
        mutate(signal=map2(signal, sample_col, ~ mutate(.x, sample_col=.y))) %>%
        group_by(read_id, read_chrm, read_strand) %>%
        dplyr::filter(n() >= 3 & any(read_end - read_start >= 10000)) %>%
        summarise(read_start=min(read_start), read_end=max(read_end), signal=list(bind_rows(signal) %>% arrange(x)), .groups="drop") %>%
        rowwise() %>%
        mutate(read_inf=min(unlist(signal$x), na.rm=TRUE), read_sup=max(unlist(signal$x), na.rm=TRUE)) %>%
        mutate(sample=sample_id) %>%
        # dplyr::filter((read_inf!=read_start) | (read_sup!=read_end))
        ungroup() %>%
        dplyr::select("read_id","read_chrm","read_strand","read_start","read_end","read_inf","read_sup","signal","sample")

    # Nextflow publishes this process directory as the annotation_chunks folder.
    save_dir <- paste0(dirname(datasets_path), "/annotation_chunks")
    dir.create(save_dir, recursive=TRUE, showWarnings=FALSE)

    write(c(paste0("Nb_reads_DNAscent: ",nrow(dnascent_data_chr10R_clean)), paste0("Nb_reads_final: ",nrow(final_dataset))), file=paste0(save_dir,"/stats.txt"))

    chunks <- split(final_dataset, ceiling(seq_len(nrow(final_dataset))/50))
    lapply(seq_along(chunks), function(i) {
      file_name <- sprintf("%s/chunk_%d.rds", save_dir, i)
      saveRDS(chunks[[i]], file_name)
    })

    cat("Saved", length(chunks), "chunks to", save_dir, "\n")
}

# Pipeline supplies one folder containing only intersection-filtered BAM and DNAscent outputs.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1) {
    stop("Usage: Rscript prepare_annotation.R <intersection_inputs_directory>")
}

datasets_path <- args[[1]]
length_rDNA <- 44838
sample_id <- "rDNA_all_model_v1"
list_file_id <- c("rDNA_model1_v1","rDNA_model3_v1","rDNA_model8_v1","rDNA_DNAscent_v1")
list_file_col <- c("#ff7f24","#9970c1","#64a860","#cc545e")

if (length(list.files(path=datasets_path, pattern="_smdata.rds", full.names=TRUE)) != 3) {
    stop("Expected the three parsed BAM _smdata.rds files in the input directory.")
}
if (length(list.files(path=datasets_path, pattern="tsv.gz", full.names=TRUE)) != 1) {
    stop("Expected one intersection-filtered DNAscent TSV.GZ file in the input directory.")
}

prepare.annotation.rDNA.complete(datasets_path, length_rDNA, sample_id, list_file_id, list_file_col)
