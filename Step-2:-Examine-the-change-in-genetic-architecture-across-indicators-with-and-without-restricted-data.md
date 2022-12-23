## 1. Apply the original paper's factor model structure to the indicators' summary statistics without restricted data. 

The following code was adapted by [Camille Michèle Williams](https://github.com/Camzcamz) from Richard Karlsson Linnér ([`Karlsson Linnér et al., 2021`](https://www.nature.com/articles/s41593-021-00908-3))

You'll need the LDSC scores calculated in European ancestries individuals from the 1000 Genomes Project (`eur_w_ld_chr`) to run the following script in R. 

You can download the `eur_w_ld_chr` folder [here](https://utexas.app.box.com/s/vkd36n197m8klbaio3yzoxsee6sxo11v). 

Once you have this folder and you made sure that you have the latest versions of the following packages, you can run the following script in R. 

For details on Genomic SEM please see this [page](https://github.com/GenomicSEM/GenomicSEM/wiki/3.-Models-without-Individual-SNP-effects).  

```
library(data.table)
library(GenomicSEM)
```

### 1.1. munge the summary statistics 
```
# provide the path to the summary statistics
files = c("data/CLEANED.A_ADHD_PGC_2017_no_OR.tbl",
          "data/CLEANED.UKB_A_AGE_FIRST_SEX.gz",
          "data/EXTERNALIZING_MA_Problematic_drinking_2019_08_29.tbl.gz",
          "data/EXTERNALIZING_MA_EVER_CANNABIS_STRINGER+UKB_2022_03_03.tbl.gz",
          "data/EXTERNALIZING_MA_SMOKE_EVER.GSCAN+UKB.2022_03_03.tbl.gz",
          "data/CLEANED.UKB_G_NUM_SEX_PARTNERS.gz",
          "data/EXTERNALIZING_MA_General_Risk_Tolerance_2019_10_03.tbl.gz")

# set names for input traits.
trait.names = c("ADHD",
                "AGE_FIRST_SEX_REV_CODED",
                "ALCOHOL_PROB",
                "EVER_CANNABIS",
                "EVER_SMOKER",
                "NUM_SEX_PARTNER",
                "RISK_TOL")

# set sample size for input traits.
sample.prev = c(.36, NA, NA, .265, .499, NA, .26)
population.prev = c(.05, NA, NA, .22, .46, NA, .26)

# set the reference data
info.filter = 0.90
maf.filter = 0.01
hm3 = "data/w_hm3.snplist.bz2"

# munge the summary statistics files
munge(files = files,
      hm3 = hm3,
      trait.names = trait.names,
      info.filter = info.filter,
      maf.filter = maf.filter)
```

### 1.2. Run the multivariable LDSC
```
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

# set paths to reference data
ld = "data/eur_w_ld_chr/"
wld = "data/eur_w_ld_chr/"

# run LDSC
LDSCoutput <- ldsc(traits = traits,
                   sample.prev = sample.prev,
                   population.prev = population.prev,
                   ld = ld,
                   wld = wld,
                   trait.names = trait.names)

# Save a single object to a file
saveRDS(LDSCoutput,file="data/LDSCoutput_1.rds")

```

### 3. Run Genomic SEM without estimating SNP effects

```
LDSCoutput <- readRDS("data/LDSCoutput_1.rds")

extgwasmodel <- 'EXTERNALIZING =~ NA*ADHD+ AGE_FIRST_SEX_REV_CODED+ ALCOHOL_PROB+ EVER_CANNABIS+ EVER_SMOKER+ NUM_SEX_PARTNER+ RISK_TOL
                 EXTERNALIZING ~~ 1*EXTERNALIZING
                 ALCOHOL_PROB~~ EVER_SMOKER
                 EVER_CANNABIS~~ AGE_FIRST_SEX_REV_CODED'

CommonFactor_gsem <- usermodel(covstruc = LDSCoutput, estimation = "DWLS", model = extgwasmodel,
                                                       CFIcalc = TRUE, imp_cov = FALSE)

#print the results and model fit, respectively
CommonFactor_gsem$results
CommonFactor_gsem$modelfit

# save output to make a table 
fwrite(as.data.frame(CommonFactor_gsem$results), "data/LDSCoutput_1_results.csv")
```

## 2. Examine changes in model fit and parameters compared to the original model

For this step, you should compare the model fit and the results from your `CommonFactor_gsem` output to the model fit and the results of the output of the model with restricted data. You can make a table (Table S2) and a graph (Fig.2).

