We used [FUMA](https://fuma.ctglab.nl/) to: 
1. Use FUMA ([Watanabe et al., 2017](https://www.nature.com/articles/s41467-017-01261-5); version 1.5.0e) to extract the number of lead SNPs associated with the latent factor from the original and the down-sampled models (in our study, EXT and EXT-minus-23andme). [Default settings](https://fuma.ctglab.nl/tutorial#snp2gene) were used. These settings should match those used to conduct the gene-based analyses reported in the original study. 

2. For each of the summary statistics of EXT and EXTminus23andMe, we performed gene-property analyses on the latent factors of the models with full and down-sampled data with multi-marker analysis of genomic annotation ([MAGMA](https://fuma.ctglab.nl/tutorial#magma:~:text=1%5D)) v1.6 using the FUMA software. Specifically, we tested the relationships between 54 tissue-specific ([GTEXv8](https://www.gtexportal.org/home/datasets))
gene expression profiles and gene associations and then tested the relationships between tissue-specific gene expression profiles and disease-gene associations across 11 developmental stages ([BrainSpan](http://www.brainspan.org/)) from brain samples. We ran Spearman rank correlations on the point estimates to compare results between the original and down-sampled summary statistics.

See this [page](https://fuma.ctglab.nl/tutorial#snp2gene) to perform the analyses. 

