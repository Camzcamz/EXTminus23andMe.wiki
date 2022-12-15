## 1. Report the change in sample size of the summary statistics with and without restricted data. 

If you are interested in binary traits, make sure you are correctly calculating the N effective (Neff) and the sum of Neff by visiting this [`page`](https://github.com/GenomicSEM/GenomicSEM/wiki/2.1-Calculating-Sum-of-Effective-Sample-Size-and-Preparing-GWAS-Summary-Statistics)!
 
## 2. Using LD Score regression ([`Bulik et al., 2015`](https://www.nature.com/articles/ng.3211)), compare the following parameters between the summary statistics with and without restricted data removed:

* The genetic signal (mean χ2, LDSC intercept, and attenuation ratio) 
* The SNP heritability
* The genetic correlations between indicators

### 2.1. Munge each of your summary statistics using terminal

First, make sure that [`ldsc`](https://github.com/bulik/ldsc) is downloaded and that the `w_hm3.snplist`, which you can download [here](https://utexas.app.box.com/s/vkd36n197m8klbaio3yzoxsee6sxo11v/folder/48313001768), is in your `data` folder.

Activate the conda environment with LDSC’s dependencies

```
conda activate ldsc
```

Munge statistics of each of your indicators after replacing your `path_to_ldsc`, `path_to_sumstats`, `path_to_munged_output`, and `path_to_hm3`. As an example, we used the ADHD summary statistics. 

```
path_to_ldsc/ldsc/munge_sumstats.py   --sumstats path_to_sumstats/ADHD_sumstats.txt   --out path_to_munged_output/ADHD_sumstats.sumstats.gz   --chunksize 500000   --merge-alleles path_to_hm3/w_hm3.snplist
```
