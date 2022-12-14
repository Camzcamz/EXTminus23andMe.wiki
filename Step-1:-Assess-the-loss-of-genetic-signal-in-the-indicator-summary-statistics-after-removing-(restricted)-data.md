To assess the loss of signal in the summary statistics of the indicators for which you removed (restricted) data, you should:
1. Report the change in sample size of the summary statistics with and without restricted data. If you are interested in binary traits, make sure you are correctly calculating the N effective (Neff) and the sum of Neff by visiting this [`page`](https://github.com/GenomicSEM/GenomicSEM/wiki/2.1-Calculating-Sum-of-Effective-Sample-Size-and-Preparing-GWAS-Summary-Statistics)!
 
2. Using LD Score regression ([`Bulik et al., 2015`](https://www.nature.com/articles/ng.3211)), compare the following parameters between the summary statistics with and without restricted data removed:

* The genetic signal (mean χ2, LDSC intercept, and attenuation ratio) 
* The SNP heritability
* The genetic correlations between indicators