## 1. Apply the original paper's factor model structure to the indicators' summary statistics without restricted data. 

The following code was adapted by [Camille Michèle Williams](https://github.com/Camzcamz) from Richard Karlsson Linnér ([`Linnér et al., 2021`](https://www.nature.com/articles/s41593-021-00908-3))

### 1.1. Run the factor model on the summary statistics of the indicators without restricted data

You'll need the LDSC scores calculated in European ancestries individuals from the 1000 Genomes Project (`eur_w_ld_chr`), the HapMap3 reference file, and the 1000Genomes-based allele frequency reference files you can run the following script in R. 

You can add the (`eur_w_ld_chr`) folder in your `data` folder with the following code using the terminal. You can download the `w_hm3.snplist.bz2` and `reference.1000G.maf.0.005.txt` files from [here](https://utexas.app.box.com/s/vkd36n197m8klbaio3yzoxsee6sxo11v). 

```
wget https://data.broadinstitute.org/alkesgroup/LDSCORE/eur_w_ld_chr.tar.bz2
tar -xvf eur_w_ld_chr.tar.bz2
```

Once you have the LD scores, the HapMap3 reference file, and the 1000Genomes-based allele frequency reference files you can run the following script in R. For details on Genomic SEM please see this [page](https://github.com/GenomicSEM/GenomicSEM/wiki/3.-Models-without-Individual-SNP-effects).  

```
library(data.table)
library(GenomicSEM)

# set paths to reference data
hm3 = "data/w_hm3.snplist.bz2"
ld = "data/eur_w_ld_chr/"
wld = "data/eur_w_ld_chr/"
ref = "data/reference.1000G.maf.0.005.txt"

# set SNP filters for analysis
info.filter = 0.90
maf.filter = 0.01

# note: the following vectors will refer to the input variables in the same order.
# note: the following code assumes that sample size is reported in the sumstats.
# identify the summary statistics to be used as input for Genomic SEM analyses.
files = c("data/CLEANED.A_ADHD_PGC_2017_no_OR.tbl",
          "data/CLEANED.UKB_A_AGE_FIRST_SEX.gz",
          "data/EXTERNALIZING_MA_Problematic_drinking_2019_08_29.tbl.gz",
          "data/EXTERNALIZING_MA_EVER_CANNABIS_STRINGER+UKB_2022_03_03.tbl.gz",
          "data/EXTERNALIZING_MA_SMOKE_EVER.GSCAN+UKB.2022_03_03.tbl.gz",
          "data/CLEANED.UKB_G_NUM_SEX_PARTNERS.gz",
          "data/EXTERNALIZING_MA_General_Risk_Tolerance_2019_10_03.tbl.gz")

# set names for input traits
trait.names = c("ADHD",
                "AGE_FIRST_SEX_REV_CODED",
                "ALCOHOL_PROB",
                "EVER_CANNABIS",
                "EVER_SMOKER",
                "NUM_SEX_PARTNER",
                "RISK_TOL")

# set names of munged traits
traits = c("ADHD.sumstats.gz",
           "AGE_FIRST_SEX_REV_CODED.sumstats.gz",
           "ALCOHOL_PROB.sumstats.gz",
           "EVER_CANNABIS.sumstats.gz",
           "EVER_SMOKER.sumstats.gz",
           "NUM_SEX_PARTNER.sumstats.gz",
           "RISK_TOL.sumstats.gz")

# set sample size for input traits.
sample.prev = c(.36, NA, NA, .265, .499, NA, .26)
population.prev = c(.05, NA, NA, .22, .46, NA, .26)

# set flags for multivariate GWAS.
se.logit = c(T, F, F, F, F, F, F)
OLS = c(T, T, T, F, F, T, F)
linprob = c(F, F, F, T, T, F, T)

# munge the summary statistics files##
munge(files = files,
      hm3 = hm3,
      trait.names = trait.names,
      info.filter = info.filter,
      maf.filter = maf.filter)

# run LDSC
LDSCoutput <- ldsc(traits = traits,
                   sample.prev = sample.prev,
                   population.prev = population.prev,
                   ld = ld,
                   wld = wld,
                   trait.names = trait.names)

# Save a single object to a file
saveRDS(LDSCoutput,file="data/LDSCoutput.rds")

```

### 1.2. Estimate SNP Effects

## 2. Examine changes in model fit and parameters compared to the original model

The following code was written by [Camille Michèle Williams](https://github.com/Camzcamz). 

