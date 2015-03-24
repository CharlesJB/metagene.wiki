# Enrichment of the H3K27ac histone mark in active and bivalent transcription start sites (TSS) #

## Introduction

There are 2 kinds of experimental designs that can be used for a _metagene_ analysis. This document will introduce the first kind, which is the comparison of two groups of regions from the same ChIP-Seq sample.

In this vignette, the enrichment of the H3K27ac histone mark in two groups of transcription start sites (TSS), active and bivalent, will be compared. More information about those data can be found here : <br> [http://egg2.wustl.edu/roadmap/web_portal/chr_state_learning.html#exp_18state](http://egg2.wustl.edu/roadmap/web_portal/chr_state_learning.html#exp_18state)

This example illustrates how metagene can statistically test differences between groups of profiles within an experiment.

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

### 2. Load TSS of interests
   
We will use the TSS as defined by the Roadmap Consortium (Romanoski _et al._, 2015). For more details on how the data have been downloaded, please see the `R/get_regions.R` file. 

Two groups of regions, active TSS and bivalent TSS, will be used.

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

Regions should look like that: 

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

### 3. Loading ChIP-Seq dataset

For the ChIP-Seq of the H3K27ac histone mark, we will use the `ENCFF000AKF`, `ENCFF000AKI`, `ENCFF000AHC` and  `ENCFF000AHD` files from ENCODE. The `ENCFF000AKF.bam` and `ENCFF000AKI.bam` files are two replicates from the same experiment and `ENCFF000AHC.bam` and `ENCFF000AHD.bam` are the recommended control files.

```
bam_files <- c("../inst/extdata/ENCFF000AKF.bam",
               "../inst/extdata/ENCFF000AKI.bam",
               "../inst/extdata/ENCFF000AHC.bam",
               "../inst/extdata/ENCFF000AHD.bam")
bam_files
```

The _bam_files_ object should have 4 elements:

```
## [1] "../inst/extdata/ENCFF000AKF.bam" "../inst/extdata/ENCFF000AKI.bam"
## [3] "../inst/extdata/ENCFF000AHC.bam" "../inst/extdata/ENCFF000AHD.bam"
```

### 4. Experimental design

Since multiple samples should be included in the same profile (we need to combine the replicates and remove the control), we have to produce a design so that _metagene_ will know how to deal correctly with each file.

```
design <- data.frame(samples = bam_files, H3K27ac = c(1,1,2,2))
design
```

The `design` uses 1 for a dataset and 2 for a control. It should look like:

```
##                           samples H3K27ac
## 1 ../inst/extdata/ENCFF000AKF.bam       1
## 2 ../inst/extdata/ENCFF000AKI.bam       1
## 3 ../inst/extdata/ENCFF000AHC.bam       2
## 4 ../inst/extdata/ENCFF000AHD.bam       2
```
### 3 _metagene_ analysis

The first step is to create a `metagene` object using `metagene$new()` function. The goal of this first _metagene_ step is to extract the coverage from all BAM files in the `bam_files` object and to normalize the signal. Since this step can be computationally intensive, we do not want to do it every time we want to experiment with a new design. Thus, it is a good idea to extract the coverage from every BAM files in a single step, save the results in RData format and then explore different designs. The `design` object will be used in next steps.

```
mg <- metagene$new(regions = regions, bam_files = bam_files, cores = 2)
# We could save this object to avoid re-doing this computationally intensive
# step:
#save(mg, file = "mg.RData")
```

### 4. _metagene_ graph TssA vs TssBis

The `plot()` function allows us to create a _metagene_ graph. By default, the graph will contain a profile for each combination of group of regions and BAM file. In this example, we have 2 groups of regions (TssA and TssBiv) and 4 BAM files (2 samples and 2 controls).

Since we only want to produce a single profile for the TssA and TssBiv groups of regions, we have to use the `design` we produced previously. Other than the samples column that contains the names of the BAM files, there is only one column in the `design` object. This means that there will only be 1 profile plotted for each group of regions (2 profiles in this example).

```
df <- mg$plot(design = design, bin_size = 10)
```
```
## [1] "H3K27ac_TssA"
## [1] "H3K27ac_TssBiv"
```

![H3K27ac graph](https://github.com/CharlesJB/metagene_img/blob/master/H3K27ac/H3K27ac_tssA_vs_tssBiv.png)

The `metagene` object can be saved:
```
save(mg, file = "mg.RData")
```

### 5. _metagene_ graph TssA only

If we only wanted to plot the profile for one group of region, we could have specified it using the `regions_group` parameter. This parameter is a vector of the names of the regions we want to keep for the current _metagene_ plot.

```
df <- mg$plot(design = design, regions_group = "TssA")
```
```
## [1] "H3K27ac_TssA"
```

![H3K27ac tssA graph](https://github.com/CharlesJB/metagene_img/blob/master/H3K27ac/H3K27ac_tssA.png)

## References

Romanoski, C. E. et al. (2015). Epigenomics: Roadmap for regulation. Nature, 518(7539), 314–316.