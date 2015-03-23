# Enrichment of the H3K27ac and H4K27me3 histone marks in active transcription start sites (TSS) #

## Introduction ##

There are 2 kind of experimental designs that can be used for a _metagene_ analysis. This document will introduce the second kind, which is the comparison of the same group of regions between 2 ChIP-Seq experiments.

For this vignette, we will compare the enrichment of the H3K27ac and H4K27me3 histones marks in active transcription start sites (TSS). More information about those data can be found here : [http://egg2.wustl.edu/roadmap/web_portal/chr_state_learning.html#exp_18state](http://egg2.wustl.edu/roadmap/web_portal/chr_state_learning.html#exp_18state)

This example illustrates how _metagene_ can statistically test differences between 2 ChIP-Seq experiments when testing the same group of regions.

### 1. Load _metagene_ package

In R, we must first load the _packrat_ package which enable data usage:

```
suppressMessages(library(packrat))
packrat::on("../")
```
```
## Packrat mode on. Using library in directory:
## - "/Users/Charles/projects/metageneVignettes/packrat/lib"
```

Then, we can load _metagene_ package:

```
suppressMessages(library(metagene))
``` 

### 2. Load datasets

We will use the TSS as defined by the Roadmap Consortium (Romanoski et al, 2015), for
more details on how the data were downloaded, please see the `R/get_regions.R` file.

```
#data(TssA)   # Active TSS
load("../data/TssA.RData")   # Active TSS

# We will make sure that all the regions have the same size to avoid having to
# scale them during the metagene analysis
TssA <- GenomicRanges::resize(TssA, 1000, fix = "center")
regions <- GenomicRanges::GRangesList(TssA)
names(regions) <- c("TssA")
regions
```

Regions should look like that :

```
## GRangesList object of length 1:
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
## -------
## seqinfo: 25 sequences from an unspecified genome; no seqlengths
```

### 3. Loading ChIP-Seq dataset

For the ChIP-Seq of the H3K27ac histone mark, we will use the [Add accessions] file from ENCODE. The `ENCFF000AKF.bam` and `ENCFF000AKI.bam` files are two replicates from the same experiment and `ENCFF000AHC.bam` and `ENCFF000AHD.bam` are the recommanded control files.

```
bam_files <- c("../inst/extdata/ENCFF000AKF.bam",
               "../inst/extdata/ENCFF000AKI.bam",
               "../inst/extdata/ENCFF000VGB.bam",
               "../inst/extdata/ENCFF000VFS.bam")
bam_files
```

```
## [1] "../inst/extdata/ENCFF000AKF.bam" "../inst/extdata/ENCFF000AKI.bam"
## [3] "../inst/extdata/ENCFF000VGB.bam" "../inst/extdata/ENCFF000VFS.bam"
```

Since multiple samples should be included in the same profile (we need to
combine the replicates), we have to produce a `design` so that `metagene` can
know how to deal correctly with each file.

```{r produceDesign}
design <- data.frame(samples = bam_files,
                     H3K27ac = c(1,1,0,0),
                     H3K27me3 = c(0,0,1,1))
design
```

```
##                           samples H3K27ac H3K27me3
## 1 ../inst/extdata/ENCFF000AKF.bam       1        0
## 2 ../inst/extdata/ENCFF000AKI.bam       1        0
## 3 ../inst/extdata/ENCFF000VGB.bam       0        1
## 4 ../inst/extdata/ENCFF000VFS.bam       0        1
```

### 3. _metagene_ analysis

The design is not used when we call the constructor of metagene (using metagene$new). The goal of this first step is to extract the coverage from the BAM files listed in `bam_files` and to do the normalisation of the signal. Since this step can be computationally intensive, we do not want to do it every time we want to experiment with a new design. Thus, it is a good idea to extract the coverage from every BAM file in a single step, save the result in RData format and then explore different design.

```
mg <- metagene$new(regions = regions, bam_files = bam_files, cores = 2)
# We could save this object to avoid re-doing this computationally intensive
# step:
#save(mg, file = "mg.RData")
```

### 4. _metagene_ graph 

Rhe `plot` function allows you to create the `metagene` plot. By default, the
plot will contain a profile for every combination of group of regions and bam
file. In this vignette, we have 4 bam files (2 replicates for H3K27ac and 2
replicates for H3K27me3) and one group of regions (`TssA`). Which means that if
we do not use a design, metagene will produce 4 profiles.

In this case, we only want to produce a profile for each histone mark (i.e. we
want to combine the replicates), we have defined the groups of bam files in the
design.

```
df <- mg$plot(design = design, bin_size = 10)
```
 
## References ##

Romanoski, C. E. et al. (2015). Epigenomics: Roadmap for regulation. Nature, 518(7539), 314–316.