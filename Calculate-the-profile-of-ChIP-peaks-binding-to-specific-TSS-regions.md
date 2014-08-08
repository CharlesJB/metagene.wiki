# Analyse the profile of ChIP peaks binding to TSS regions

## Cas-Control example

We want to analyse the profile of ChIP peaks binding sites of the CREB (cAMP response element-binding protein) transcription factor for a group of TSS regions of interests. Your protocol includes two samples:
an CREB enriched sample and a control sample without enrichment.

We have already run the trimming, alignment and peaks calling steps. 

In R:

1. First, we load the metagene package:
```
library(metagene)
```

2. We create a vector containing the 2 alignment files used in the analysis:
```
bamFileCREB <- system.file("CREB.bam")
bamFileCTRL <- system.file("ctrl.bam")
bamFiles <- c(bamFileCREB, bamFileCTRL)
```



## Cas-Control with replicate example