# Analyse the profile of ChIP peaks binding to TSS regions

## 1. One sample example

We want to analyse the profile of ChIP peaks binding sites of the CREB (cAMP response element-binding protein) transcription factor for a all known TSS regions in mouse. Our protocol includes one sample:
an CREB enriched sample and a control sample without enrichment.

We have already run the trimming, alignment steps. So, we have access to the aligned BAM file.

In R:

1. First, we load the metagene package:
```
library(metagene)
```

2. We then create a vector containing the alignment file (BAM file) used in the analysis:
```
bamFileCREB <- system.file("CREB.bam")
bamFiles <- c(bamFileCREB)
```
3. All TSS features have to be retrieve (this step might take a while) and associate to the read density from the alignment file. The distance around TSS to include in the plot is fixed to 10000 by the maxDistance parameter. 
```
groupsFeatures <- parseFeatures(bamFiles=bamFiles, features=features,  
                                specie="mouse", maxDistance=10000)
```
All steps will
Step 1: Prepare bam files... Done!
Step 2: Prepare regions... Done!
Step 3: Parse bam files...
[1] "allTSS"
[1] "Current bam: /home/astrid/R/x86_64-pc-linux-gnu-library/3.1/metagene/extdata/align1_rep1.bam"
```


## Case-control example

We want to analyse the profile of ChIP peaks binding sites of the CREB (cAMP response element-binding protein) transcription factor for a all known TSS regions in mouse. Our protocol includes two samples:
an CREB enriched sample and a control sample without enrichment.

We have already run the trimming, alignment steps. So, we have access to FastQ files and BAM files.

In R:

1. First, we load the metagene package:
```
library(metagene)
```

2. We then create a vector containing the 2 alignment files (BAM files) used in the analysis:
```
bamFileCREB <- system.file("CREB.bam")
bamFileCTRL <- system.file("ctrl.bam")
bamFiles <- c(bamFileCREB, bamFileCTRL)
```