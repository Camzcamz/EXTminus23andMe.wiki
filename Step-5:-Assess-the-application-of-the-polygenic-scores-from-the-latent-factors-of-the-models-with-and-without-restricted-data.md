
# 1. You'll first need to calculate polygenic scores (PGSs) for the latent factors of the model without restricted data. 

Polygenic scores can be calculated using different methods. We used PRS-CS. Hyeokmoon Kweon wrote a wrapper function to calculate them:[EXT_PRSCS_wrapper.zip](https://github.com/Camzcamz/EXTminus23andMe/blob/main/EXT_PRSCS_wrapper.zip).
 
2. You'll need to estimate the variance accounted for by each latent factor PGS across the same phenotypes that were examined in the original paper. 