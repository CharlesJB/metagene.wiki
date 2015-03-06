With _metagene_ package, it is easy to extract the genomic profiles from BAM files.

It can be done in few simple steps:

## 1. Loading _metagene_ package

The _metagene_ package is mandatory. So, _metagene_ should be installed and loaded.

    library(metagene)

## 2. Preparing BAM files

Aligned sequences are usually stored in BAM files. The BAM file(s) corresponding of the ChIP-Seq of interest have to be loaded.

    bam_files <- c(system.file("extdata/H3K4me1.bam", package = "ProfilesMetagene"),
                   system.file("extdata/H3K27ac.bam", package = "ProfilesMetagene"))

## 2. Selecting regions of interest

Usually, ChIP-Seq analysis are only done in regions of interest, such as TSS. So, regions of interest can be specified so that only those regions are extracted from BAM files. In this example, regions are kept in a text file and tranformed into GRanges objects. However, regions can come under different formats, such as BED files and GRanges objects.

    library(GenomicRanges)
    regions <- system.file("extdata/tidy_enhancers.txt", package = "ProfilesMetagene")
    regions <- read.table(regions, header = TRUE)
    regions <- makeGRangesFromDataFrame(regions, start.field = "chromStart",
                   end.field = "chromEnd")

## 3. Creating _metagene_ object

A _metagene_ object is created using the BAM files and regions as parameters.

    suppressMessages(library(metagene))
    mg <- metagene$new(regions = regions, bam_files = bam_files, cores = 4)

## 4. Extracting ChIP-Seq profiles

The _metagene_ object contains function which enable the coverage extraction.

    profiles <- mg$coverages()