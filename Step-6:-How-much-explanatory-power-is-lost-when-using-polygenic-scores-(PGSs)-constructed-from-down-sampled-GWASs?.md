The following section was written by Holly Poore unless otherwise indicated. The wrapper was written by Hyeokmoon Kweon.

## 1. You'll first need to calculate polygenic scores (PGSs) for the latent factor(s) from the model with down-sampled data. 

Polygenic scores can be calculated using different methods. We used [`PRS-CS`](https://github.com/getian107/PRScs) ([Ge et al., 2019](https://www.nature.com/articles/s41467-019-09718-5)). 

## PRS-CS wrapper for EXT-23andme 
This [wrapper](https://github.com/Camzcamz/EXTminus23andMe/upload/main/PRSCs) runs the PRS-CS procedure and creates a polygenic index for EXT-23andme for the prediction sample. The [folder](https://github.com/Camzcamz/EXTminus23andMe/upload/main/PRSCs) contains the PRS-CS source codes (version as of Jun 4, 2021) downloaded from https://github.com/getian107/PRScs. Please make sure you cite the original PRS-CS paper: https://www.nature.com/articles/s41467-019-09718-5

Please ensure you have the following dependencies: [plink 1.9](https://www.cog-genomics.org/plink/) and python packages ([scipy](https://scipy.org/install/), [h5py](https://docs.h5py.org/en/latest/build.html)). The plink must be in the path: see "UNIX/Linux notes" in https://zzz.bwh.harvard.edu/plink/download.shtml or you must set the path to the plink file.

`
conda activate PRSCs
`

### Required inputs
1. plink files (.bed, .bim, .fam) of your prediction sample 
2. EUR LD reference file provided by the PRS-CS authors. To download EUR LD reference files in terminal:

` wget -O ldblk_1kg_eur.tar.gz https://www.dropbox.com/s/mt6var0z96vb6fv/ldblk_1kg_eur.tar.gz?dl=1 && tar -xzvf ldblk_1kg_eur.tar.gz && rm ldblk_1kg_eur.tar.gz`

#### Using the wrapper:
You need to set 5 parameters:

BFILE: plink file prefix of your prediction sample
REF: path to EUR LD reference file folder
OUT: prefix for the output file
NTHREADS: number of threads (one thread for each chromosome)
PLINK_PATH: replace this with the path to plink software if plink is not in the path 

  `BFILE=./MY_PLINK_FILE  
   REF=./ldblk_1kg_eur 
   OUT=OUTPUT 
   NTHREADS=22 
   PLINK_PATH=plink `

### Run example bash file
   `bash PRSCS_WRAPPER.sh ${BFILE} ${REF} ${OUT} ${NTHREADS} ${PLINK_PATH}`

# Output
The output will be generated as : `OUT.profile`

See https://www.cog-genomics.org/plink/1.9/formats#profile for the detail.

 
# 2. PGS Analyses with Down-Sampled Summary Statistics
In the following script, we demonstrate how we estimated the associations between polygenic scores derived from down-sampled summary statistics and phenotypes of interest in a hold-out target sample. We replaced real variable names with placeholders to protect the data in the target sample. In this example, we used six, three dichotomous and three contious, phenotypes. 

This script was originally developed by Peter Barr and Richard Karlsson Linnér and adapted for this purpose by Holly Poore.

## 1. Prepare your workspace and load packages
```
# set your working directory
setwd ("")

# load packages
require(tidyverse)
require(data.table)
require(boot)
require(DescTools)
require(lme4)
require(MuMIn)
require(sjstats)
```
## 2. Load your data and prepare your variables
Your data should include the following variables: covariates (e.g., sex, age, ancestry PCs, etc), phenotypes of interest, and PGS. Scripts in this example used family data, so we also included a family ID to account for the non-independence of observations. 

```
# load your data
dat <-  fread("")

# standardize PGS variable and recode vectors as factors for dichotomous variables
dat = dat %>%
    mutate(PGS_z = (PGS-mean(PGS))/sd(PGS),
           pheno1 = factor(pheno1),
           pheno2 = factor(pheno2),
           pheno3 = factor(pheno3))

# create list of variable names as they appear in your data file
phenos  <- c("pheno1", "pheno2", "pheno3", "pheno4", "pheno5", "pheno6")

# create a list of long-form variables names for your phenos
pheno_labels <-  c("longname1", "longname2", "longname3", "longname4", "longname5", "longname6")

# name your PGS variable to be called later
pgs <- "PGS_z"
```

## 3. Run association analyses 
Note: We chose to use the `lmer` and `glmer` functions to account for family structure. `lmer` is appropriate for continuous variables and `glmer` is appropriate for dichotomous variables. If the observations in your data are independent, you can use `lm` and `glm`.

### 3.1 Run base model with covariates only
Loop through dichotomous and continuous variables in your `phenos` list and estimate associations between each variable and your covariates. The covariates we use are: sex, age, and ten ancestry PCs. 

```lm_base <- lapply(phenos,  function(y) {
  if(class(dat[, y]) == "factor"){
    form <- paste0(y, " ~ SEX + AGE + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 + (1 | FAM_ID)" )
    glmer(form, data = dat, family = binomial(link = "logit"), control=glmerControl(optimizer="bobyqa", optCtrl=list(maxfun=2e5)))
  }
  else if(class(dat[, y]) == "numeric" | class(dat[, y]) == "integer"){
    form <- paste0(y, " ~ SEX + AGE + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 + (1 | FAM_ID)" )
    lmer(form, data = dat, REML = FALSE)
  }
})
```

### 3.2 Run full model with covariates and PGS
Loop through  dichotomous and continuous variables in your `phenos` list and estimate associations of each variables with your covariates and PGS. 

```
lm_pgs <- lapply(phenos,  function(y) {
  if(class(dat[, y]) == "factor"){
    form <- paste0(y, " ~ SEX + AGE + ", pgs, " + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 + (1 | FAM_ID)" )
    glmer(form, data = dat, family = binomial(link = "logit"), control=glmerControl(optimizer="bobyqa", optCtrl=list(maxfun=2e5)))
  }
  else if(class(dat[, y]) == "numeric" | class(dat[, y]) == "integer"){
    form <- paste0(y, " ~ SEX + AGE + ", pgs, " + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 + (1 | FAM_ID)" )
    lmer(form, data = dat, REML = FALSE)
  }
})
```
## 4. Table results
Table results from above regressions and calculate incremental 
```
results_table <- NULL # initialize empty df
for (i in 1:length(lm_pgs)){
  if(class(lm_pgs[[i]])[1] == "glmerMod"){
    lme_results <- round(cbind("Beta" = (c(exp(summary(lm_pgs[[i]])$coefficients[4,1]))), 
                               "SE" = (c(summary(lm_pgs[[i]])$coefficients[4,2])), 
                               "P" = 2 * pnorm(abs(summary(lm_pgs[[i]])$coefficients[4,3]), 
                                               lower.tail = F),
                               "Full_R_Square" = unname(performance::r2(lm_pgs[[i]])[[2]]),
                               "Base_R_Square" = unname(performance::r2(lm_base[[i]])[[2]])),
                         
                         5)
    results_table <- as.data.frame(rbind(results_table, lme_results))
  }
  else if(class(lm_pgs[[i]])[1] == "lmerMod"){
    lme_results <- round(cbind("Beta" = (c(summary(lm_pgs[[i]])$coefficients[4,1])), 
                               "SE" = (c(summary(lm_pgs[[i]])$coefficients[4,2])), 
                               "P" = 2 * pnorm(abs(summary(lm_pgs[[i]])$coefficients[4,3]), 
                                               lower.tail = F),
                               "Full_R_Square" = unname(performance::r2(lm_pgs[[i]])[[2]]),
                               "Base_R_Square" = unname(performance::r2(lm_base[[i]])[[2]])), 
                         5)
    results_table <- as.data.frame(rbind(results_table, lme_results))
  }
}

# Add information to results table  
results_table$pheno <- phenos
results_table$pheno_labels <- pheno_labels
results_table$delta_r2 <- results_table$Full_R_Square - results_table$Base_R_Square
results_table <- results_table

fwrite(results_table, "") #your output file name
```



## 5. Calculate bootstrapped confidence intervals for incremental r-squared estimates
Incremental r-square refers to the difference between the r-square for the full model the r-square for the base model (thus, the proportion of variance in the phenotype uniquely explained by the PGS)

### 5.1 Set seed and parameters
```
# set seed 
 set.seed(seed = 424242)

# set parameters 
  bootstrap_it <- 1000 # can be changed
  options(max.print = 1000)
  input.pheno <- phenos

```
### 5.2 Define two bootstrapping functions to calculate incremental r-squared for `lmer` and `glmer` models

#### 5.2.1 Define function for continuous variables (using `lmer`)
```

incr_rsq_lme <- function(baseline.regression, pgs.regression, data, df, R2, indices) {
  
    # error handling
    skip_to_next <- FALSE
    tryCatch(expr = {
    
        # Since we're using family data, we need to select families and not individuals 
        # indices allows boot to select sample, with replacement
        fams_sample <- data[indices,]
        fams_sample$pseudoFID <- paste0("f", seq(1:nrow(fams_sample)))
    
        # create boot sample with repeated observations
        d <- merge(x = fams_sample, y = df, by.x = "fam", by.y = "fam", all.x = T, all.y = F)
        
        ## create pseudo FID for all families to attain the similar number of fixed effects
        # replace FAM with pseudoFID
        d$fam <- as.factor(d$pseudoFID)
        
        lme.baseline.out <- lmer(formula = baseline.regression, data = d, REML = FALSE)
        
        lme.pgs.out <- lmer(formula = pgs.regression, data = d, REML = FALSE)
        
        return(as.numeric(unname(performance::r2(lme.pgs.out)[[2]])) - unname(performance::r2(lme.baseline.out)[[2]]))
    
    }, error=function(e) {skip_to_next <<- TRUE})
  
    if(skip_to_next) { return(R2); next } 
  
} # END OF FUNCTION incr_rsq_lme 
```

#### 5.2.2 Define function for dichotomous variables (using `glmer`)

```
incr_rsq_glme <- function(baseline.regression, pgs.regression, data, df, R2, indices) {
  
    # error handling
    skip_to_next <- FALSE
    tryCatch(expr = {
    
        ## Since we're using family data, we need to select families and not individuals 
        # indices allows boot to select sample, with replacement
        fams_sample <- data[indices,]
        fams_sample$pseudoFID <- paste0("f", seq(1:nrow(fams_sample)))

        ## create boot sample with repeated observations
        d <- merge(x = fams_sample, y = df, by.x = "fam", by.y = "fam", all.x = T, all.y = F)

         ## create pseudo FID for all families to attain the similar number of fixed effects
         d$fam <- as.factor(d$pseudoFID)
    
        lme.baseline.out <- glmer(formula = baseline.regression, data = d, family = binomial(link = 'logit'),     control = glmerControl(optimizer="bobyqa", optCtrl=list(maxfun=2e5)))
    
        lme.pgs.out <- glmer(formula = pgs.regression, data = d, family = binomial(link = 'logit'), control = glmerControl(optimizer="bobyqa", optCtrl=list(maxfun=2e5)))
    
        return(as.numeric(unname(performance::r2(lme.pgs.out)[[2]])) - unname(performance::r2(lme.baseline.out)[[2]]))
    
    }, error=function(e) {skip_to_next <<- TRUE})
  
    if(skip_to_next) { return(R2); next } 
  
} ## END OF FUNCTION incr_rsq_glme 
```
### 5.3 Run function to calculate bootstrapped confidence intervals

#### 5.3.1 Calculate bootstrapped confidence intervals for dichotomous phenotypes
```
print("Starting GLMM analysis...")
cpu_var <- 12
print("Number of cores specified:")
print(cpu_var)

for(pheno in binary_pheno_index) {
    
    print(Sys.time())
    
    print("#====================================================================#")
    print(pheno)
    print("Mean of pheno:")
    print(mean(dat[,pheno], na.rm = T))
    print("SD of pheno:")
    print(sd(dat[,pheno], na.rm = T))
    print("Min of pheno:")
    print(min(dat[,pheno], na.rm = T))
    print("Max of pheno:")
    print(max(dat[,pheno], na.rm = T))

    # Baseline model formula
    baseline.regression <- as.formula(paste(pheno, "~ SEX + AGE + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 + (1 | fam)"))

    # PGS model formula
    pgs.regression <- as.formula(paste(pheno, "~ SEX + AGE + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 + ", pgs, " + (1 | fam)"))

    # Estimate PGS model and save model frame
    pgs.out <- glmer(pgs.regression, data = dat, family = binomial(link = 'logit'), control=glmerControl    (optimizer="bobyqa", optCtrl=list(maxfun=2e5)))

    full_model_temp_data <- data.frame(pgs.out@frame)

    # Remember to report N after removal of perfect classification (nT)
    print("Summary:")

    # Estimate baseline model
    baseline.out <- glmer(formula = baseline.regression, data = full_model_temp_data, family = binomial(link = 'logit'), control=glmerControl(optimizer="bobyqa", optCtrl=list(maxfun=2e5))) 

    # Print incremental r-square to log
    full_model_temp_data <- data.frame(full_model_temp_data)
    print("Mean of pheno:")
    print(mean(full_model_temp_data[,1], na.rm = T)) 
    print("SD of pheno:")
    print(sd(full_model_temp_data[,1], na.rm = T))
    print("Min of pheno:")
    print(min(full_model_temp_data[,1], na.rm = T))
    print("Max of pheno:")
    print(max(full_model_temp_data[,1], na.rm = T))
    
    print("Sample-size:")
    N <- nrow(full_model_temp_data)
    print(N)
    
    print("Baseline R2:")
    baseline.out.r2 <- unname(performance::r2(baseline.out)[[2]])
    print(baseline.out.r2)
    
    print("PGS R2:")
    pgs.out.r2 <- unname(performance::r2(pgs.out)[[2]])
    print(pgs.out.r2)
    
    print("Incremental R2:")
    print(pgs.out.r2 - baseline.out.r2)
    R2_boot <- pgs.out.r2 - baseline.out.r2
    
    if(bootstrap_it != 0) {

        # Attach number of family members to list of FID with complete obervations to sample from in bootstrap
        fams_to_sample <- data.frame(fam = unique(as.character(full_model_temp_data$fam)))
        fams_to_sample$memberspseudo <- "2orMore" 
        fams_to_sample$fam <- as.character(fams_to_sample$fam)

        # Run bootstrap over families
        print("Running boot with R iterations...")
        print(paste("R = ", bootstrap_it))
         print(Sys.time())
        temp_boot_object <- boot(baseline.regression = baseline.regression,
                                    pgs.regression = pgs.regression,
                                    data = fams_to_sample, 
                                    df = setDF(full_model_temp_data),
                                    R2 = R2_boot,
                                    statistic = incr_rsq_glme, 
                                    R = bootstrap_it,
                                    parallel = "multicore", 
                                    ncpus=cpu_var)
        print("Finished boot.")
        print(Sys.time())

        # Get bootstrapped confidence intervals
        ci_temp <- boot.ci(temp_boot_object, conf = 0.95, type="perc")[4]
        print(ci_temp)
        print("CI lower:")
        print(ci_temp$percent[4])
        print("CI upper:")
        print(ci_temp$percent[5])
      
        temp <- cbind(pheno, baseline.out.r2, pgs.out.r2, ci_temp$percent[4], ci_temp$percent[5])
        r_square <- rbind(r_square, temp)
      
      
    } ## END OF: if(bootstrap_it != 0) 
    print("#====================================================================#")
    
    print(Sys.time())
    
} ## END OF LOOP OVER PHENOTYPES ##
```

#### 5.3.2 Calculate bootstrapped confidence intervals for continuous phenotypes
```
print("Starting LMM analysis...")
cpu_var <- 12
print("Number of cores specified:")
print(cpu_var)

for(pheno in continuous_pheno_index) {
    
    print(Sys.time())
    
    print("#====================================================================#")
    print(pheno)
    print("Mean of pheno:")
    print(mean(dat[,pheno], na.rm = T))
    print("SD of pheno:")
    print(sd(dat[,pheno], na.rm = T))
    print("Min of pheno:")
    print(min(dat[,pheno], na.rm = T))
    print("Max of pheno:")
    print(max(dat[,pheno], na.rm = T))

    # Baseline model formula
    baseline.regression <- as.formula(paste(pheno, "~ SEX + AGE + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 + (1 | fam)"))

    # PGS model formula 
    pgs.regression <- as.formula(paste(pheno, "~ SEX + AGE + PC1 + PC2 + PC3 + PC4 + PC5 + PC6 + PC7 + PC8 + PC9 + PC10 + ", pgs, " + (1 | fam)"))

    # Estimate PGS model and save model frame
    pgs.out <- lmer(pgs.regression, data = dat, REML = FALSE)
    full_model_temp_data <- data.frame(pgs.out@frame)

    # Remember to report N after removal of perfect classification (nT)
    print("Summary:")

    # Estimate baseline model
    baseline.out <- lmer(formula = baseline.regression, data = full_model_temp_data, REML = FALSE)

    # Print incremental r-square to log
    full_model_temp_data <- data.frame(full_model_temp_data)
    print("Mean of pheno:")
    print(mean(full_model_temp_data[,1], na.rm = T))
    print("SD of pheno:")
    print(sd(full_model_temp_data[,1], na.rm = T))
    print("Min of pheno:")
    print(min(full_model_temp_data[,1], na.rm = T))
    print("Max of pheno:")
    print(max(full_model_temp_data[,1], na.rm = T))
    
    print("Sample-size:")
    N <- nrow(full_model_temp_data)
    print(N)
    
    print("Baseline R2:")
    baseline.out.r2 <- unname(performance::r2(baseline.out)[[2]])
    print(baseline.out.r2)
    
    print("PGS R2:")
    pgs.out.r2 <- unname(performance::r2(pgs.out)[[2]])
    print(pgs.out.r2)
    
    print("Incremental R2:")
    print(pgs.out.r2 - baseline.out.r2)
    R2_boot <- pgs.out.r2 - baseline.out.r2
    
    if(bootstrap_it != 0) {

        # Attach number of family members to list of FID with complete obs to sample from in bootstrap
        fams_to_sample <- data.frame(fam = unique(as.character(full_model_temp_data$fam)))
        fams_to_sample$memberspseudo <- "2orMore" 
        fams_to_sample$fam <- as.character(fams_to_sample$fam)

        # Run bootstrap over families
        print("Running boot with R iterations...")
        print(paste("R = ", bootstrap_it))
        print(Sys.time())
        temp_boot_object <- boot(baseline.regression = baseline.regression,
                                        pgs.regression = pgs.regression,
                                        data = fams_to_sample, 
                                        df = setDF(full_model_temp_data),
                                        R2 = R2_boot,
                                        statistic = incr_rsq_lme, 
                                        R = bootstrap_it,
                                        parallel = "multicore", 
                                        ncpus=cpu_var)
        print("Finished boot.")
        print(Sys.time())

        # Get bootstrapped confidence intervals
        ci_temp <- boot.ci(temp_boot_object, conf = 0.95, type="perc")[4]
        print(ci_temp)
        print("CI lower:")
        print(ci_temp$percent[4])
        print("CI upper:")
        print(ci_temp$percent[5])
        
        temp <- cbind(pheno, baseline.out.r2, pgs.out.r2, ci_temp$percent[4], ci_temp$percent[5])
        r_square <- rbind(r_square, temp)
        
        
    } ## END OF: if(bootstrap_it != 0) 

    print("#====================================================================#")
    
    sink()
    print("Closing sink...")
    print(Sys.time())
    
} #
```

### 5.4 Table and Save Results
```
r_square %>% 
    data.frame() %>%
    select(pheno, base_r2 = baseline.out.r2, r2 = pgs.out.r2, ci_ll = V4, ci_ul = V5) %>%
    mutate(Sample = 'COGA') %>%
    write.csv(., 'filename', row.names = FALSE, quote = FALSE)
```


