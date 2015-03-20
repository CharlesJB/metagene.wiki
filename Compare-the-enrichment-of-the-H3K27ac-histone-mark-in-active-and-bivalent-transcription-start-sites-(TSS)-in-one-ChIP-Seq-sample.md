# Enrichment of the H3K27ac histone mark in active and bivalent transcription start sites (TSS) #

## Introduction

There are 2 kinds of experimental designs that can be used for a _metagene_ analysis. This document will introduce the first kind, which is the comparison of two groups of regions from the same ChIP-Seq sample.

In this vignette, the enrichment of the H3K27ac histone mark in two groups of transcription start sites (TSS), active and bivalent, will be compared.

### 1. Load _metagene_ package

In R, we must first load the _metagene_ package:

    ```
    library(metagene)
    ```
 
### 2. Load TSS of interests
   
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

Regions should look like that : 

```
## GRangesList object of length 2:
## $TssA 
## GRanges object with 23968 ranges and 1 metadata column:
##           seqnames               ranges strand   |        name
##              <Rle>            <IRanges>  <Rle>   | <character>
##       [1]    chr10     [119301, 120300]      *   |      1_TssA
##       [2]    chr10     [121801, 122800]      *   |      1_TssA
##       [3]    chr10     [180401, 181400]      *   |      1_TssA
##       [4]    chr10     [181701, 182700]      *   |      1_TssA
##       [5]    chr10     [375101, 376100]      *   |      1_TssA
##       ...      ...                  ...    ... ...         ...
##   [23964]     chrY [21695401, 21696400]      *   |      1_TssA
##   [23965]     chrY [21696801, 21697800]      *   |      1_TssA
##   [23966]     chrY [21729101, 21730100]      *   |      1_TssA
##   [23967]     chrY [21906201, 21907200]      *   |      1_TssA
##   [23968]     chrY [22737101, 22738100]      *   |      1_TssA
## 
## ...
## <1 more element>
## -------
## seqinfo: 25 sequences from an unspecified genome; no seqlengths
```

### 3 Loading ChIP-Seq dataset

For the ChIP-Seq of the H3K27ac histone mark, we will use the [Add accessions] file from ENCODE. The _ENCFF000AKF.bam_ and _ENCFF000AKI.bam_ files are two replicates from the same experiment and _ENCFF000AHC.bam_ and _ENCFF000AHD.bam_ are the recommended control files.

```
bam_files <- c("../inst/extdata/ENCFF000AKF.bam",
               "../inst/extdata/ENCFF000AKI.bam",
               "../inst/extdata/ENCFF000AHC.bam",
               "../inst/extdata/ENCFF000AHD.bam")
bam_files
```


### 3 _metagene_ analysis



## References

Romanoski, C. E. et al. (2015). Epigenomics: Roadmap for regulation. Nature, 518(7539), 314–316.