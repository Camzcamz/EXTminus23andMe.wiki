
## 1. You'll first need to calculate polygenic scores (PGSs) for the latent factors of the model without restricted data. 

Polygenic scores can be calculated using different methods. We used [`PRS-CS`](https://github.com/getian107/PRScs) ([Ge et al., 2019](https://www.nature.com/articles/s41467-019-09718-5)). 

To simplify the calculation of the PGSs, Hyeokmoon Kweon wrote a wrapper function: 
[EXT_PRSCS_wrapper.zip](https://github.com/Camzcamz/EXTminus23andMe/blob/main/EXT_PRSCS_wrapper.zip).
 
## 2. You'll need to estimate the variance accounted for by each latent factor PGS across the same phenotypes that were examined in the original paper. 