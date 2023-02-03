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

 
## 2. You'll need to estimate the variance accounted for by each latent factor PGS across the phenotypes examined in the original paper. 