# Enrichment of the H3K27ac histone mark in active and bivalent transcription start sites (TSS) #

## Introduction

There are 2 kinds of experimental designs that can be used for a _metagene_ analysis. This document will introduce the first kind, which is the comparison of two groups of regions from the same ChIP-Seq sample.

In this vignette, the enrichment of the H3K27ac histone mark in two groups of transcription start sites (TSS), active and bivalent, will be compared.

### 1. Load _metagene_ package

In R, we must first load the _metagene_ package:

    ```
    library(metagene)
    ```
 
### 2. Load CHIP-Seq dataset
   
We will use the TSS as defined by the Roadmap Consortium (Romanoski _et al._, 2015), for more details on how the data were downloaded, please see the R/get_regions.R file.

   ```
   #data(TssA)   # Active TSS
   #data(TssBiv) # Bivalent TSS
   load("../data/TssA.RData")   # Active TSS
   load("../data/TssBiv.RData") # Bivalent TSS

   # We will make sure that all the regions have the same size to avoid having to
   # scale them during the metagene analysis
   TssA <- GenomicRanges::resize(TssA, 1000, fix = "center")
   TssBiv <- GenomicRanges::resize(TssBiv, 1000, fix = "center")
   regions <- GenomicRanges::GRangesList(TssA, TssBiv)
   names(regions) <- c("TssA", "TssBiv")
   regions
   ```
### 2. Load CHIP-Seq dataset
   
We will use the TSS as defined by the Roadmap Consortium (Romanoski _et al._, 2015), for more details on how the data were downloaded, please see the R/get_regions.R file.


###  _metagene_ analysis



## References

Romanoski, C. E. et al. (2015). Epigenomics: Roadmap for regulation. Nature, 518(7539), 314–316.