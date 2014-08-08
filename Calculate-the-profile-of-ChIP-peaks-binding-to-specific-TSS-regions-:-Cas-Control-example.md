# Analyse the profile of ChIP peaks binding to TSS regions

## Cas-Control example

You wan to analyse the profile of ChIP peaks binding sites of the CREB (cAMP response element-binding protein) transcription factor for a group of TSS regions of interests. Your protocol includes two samples:
an CREB enriched sample and a control sample without enrichment.

You have already run the trimming, aligment and peaks calling steps. 

In R:

1. Load metagene package
```
library(metagene)
```

2. You have to create a vector containing the 2 alignment files used in the analysis :
```
bamFileCREB <- system.file("CREB.bam")
bamFileCTRL <- system.file("ctrl.bam")
bamFiles <- c(bamFileCREB, bamFileCTRL)
```



## Cas-Control with replicate example