# Analyse the profile of ChIP peaks binding to TSS regions

## One sample example

We want to analyse the profile of ChIP peaks binding sites of the CREB (cAMP response element-binding protein) transcription factor for a all known TSS regions in mouse. Our protocol includes one sample:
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



## One sample example

We want to analyse the profile of ChIP peaks binding sites of the CREB (cAMP response element-binding protein) transcription factor for a all known TSS regions in mouse. Our protocol includes one sample:
an CREB enriched sample and a control sample without enrichment.

We have already run the trimming, alignment steps. So, we have access to FastQ files and BAM files.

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