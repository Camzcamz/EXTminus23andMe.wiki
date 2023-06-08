
# Extra: Example code for data visuals 

***  

This script (written by Peter Tanksley) provides example code for the data visualizations used in the article (DOI:), specifically Figures 1, 3 and 4. These examples are based on hypothetical datafiles containing output from LDSC and results from polygenic prediction models. These examples demonstrate the process of data wrangling and visualization approaches used in the article. The examples are meant to provide insight into how the original visualizations were made in the hopes that anyone hoping to produce similar visualizations would have a head start on the process. As such, specific stylistic choices are almost entirely omitted; only the fundamentals of what is needed to reproduce the figures is covered below. 

We (the authors) invite you to adapt the examples below for your own specific needs, making stylistic choices as you see fit.

Have fun!

***

Install/load R packages used in the session. 

```
install.packages("pacman")
library(pacman)
p_load(ggridges,
       ggstar,
       grid,
       patchwork,
       rio,
       tidyverse)
```

# Example 1
## Matrices of bivariate _rG_, _h2_, and SE for indicator GWAS (Figure 1)

Files (.csv) needed: 
1. Bivariate LDSC output of indicator GWAS (rG and SE estimates)
2. Univariate LDSC output of indicator GWAS (h2)

### Step 1 - Read in bivariate rg results from LDSC (phenotype names, rG, and SE)
```
ldsc_bivar <- import("ldsc_bivariate_full.csv.csv") 
head(ldsc_bivar)

  trait1 trait2 rg     se
1 A      B      0.6    0.02
2 A      C      0.71   0.19 
3 A      D      0.52   0.11 
4 A      E      0.18   0.08 
5 A      F      0.74   0.2  
6 F      B      0.82   0.16 

```

### Step 2 - Create the mixed matrix (lower=rG, upper=SE) (check ordering)

#### Step 2.1 - Format rG into matrix
```
mat1_rg <- ldsc_bivar %>% 
  select(trait1,trait2,rg) %>% 
  arrange(trait2, trait1) %>%
  pivot_wider(names_from=trait1, 
              values_from=rg) %>% 
  select(-trait2) %>% 
  as.matrix()
```

#### Step 2.2 - Format SE into matrix
```
mat1_se <- ldsc_bivar %>% 
  select(trait1,trait2,se) %>% 
  arrange(trait2, trait1) %>%
  pivot_wider(names_from=trait1, 
              values_from=se) %>% 
  select(-trait2) %>% 
  as.matrix()
```

#### Step 2.3 - extract lower (rG) and upper (SE) triangles and combine
```
mat1 <- matrix(NA, 7,7) #rows/cols should be number of indicator GWAS
mat1[lower.tri(mat1)] <- mat1_rg[lower.tri(mat1_rg)] 
mat1[upper.tri(mat1)] <- mat1_se[upper.tri(mat1_se)] 
```

### Step 3 - Add h2 of indicator GWAS to main diagonal

#### Step 3.1 - Read in univariate LDSC output (trait, h2)
```
ldsc_uni <- import("sumstats_complete_ldsc_univariate.csv") %>% 
  column_to_rownames("trait")

head(ldsc_uni)
   h2
A  0.13
B  0.32
C  0.06
D  0.33
E  0.25
F  0.25
```

#### Step 3.2 - Bind h2 to diagonals (confirm correct ordering of indicator GWAS)
```
diag(mat1) <- ldsc_uni$h2
rownames(mat1) <- rownames(ldsc_uni)
colnames(mat1) <- rownames(ldsc_uni)
```
### Step 4 - Repeat steps 1-3 for downsampled indicator GWAS to create mat2

### Step 5 - Subtract mat2 from mat1 to create mat_diff
```
mat_diff <- mat1 - mat2
```

### Step 6 - Visualize

* Option #1: corrplot (no formatting needed)
* Option #2: ggplot2 (convert to tidy [long] format)

#### Option #2 Example:
```
#reshape mixed matrix into "tidy" (long) format
mat1_tidy <- as_tibble(mat1, rownames = "id") %>% 
  pivot_longer(-id) %>% 
  arrange(id, name)

#visualize matrix with ggplot2
mat1_plot <- ggplot(mat1_tidy, aes(name, id, fill=value)) +
  #upper/lower triangles
  geom_tile() +
  geom_text(aes(label=sprintf("%.2f", round(value, 2))), size=3) +
  #main diagonal
  geom_tile(data = . %>% filter(id==name), color="black", fill="grey40", size=.5) +
  geom_text(data = . %>% filter(id==name), aes(label=sprintf("%.2f", round(value, 2))), size=3, color="white") +
  theme(axis.title.x.top = element_blank(),
        axis.title.y = element_blank(),
        axis.title.x.bottom = element_text(face = "bold"),
        axis.ticks = element_blank(),
        axis.text.x.top = element_text(face = "bold", size = 10, angle = 45, vjust = .5, color="black"),
        axis.text.x.bottom = element_blank(),
        axis.text.y = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA, size = 1)) +
  scale_x_discrete(position = "top") +
  scale_y_discrete(limits=rev) +
  scale_color_identity() +
  coord_fixed(expand = FALSE) +
  scale_fill_gradientn(colours = c("red", "white", "navyblue"),
                       limits = c(-1,1)) +
  guides(x.sec = guide_axis_manual(title="Full GWAS"),
         fill = "none")
```
Repeat the above script for mat2_plot and mat_diff_plot

### Step 7 - Combine matrices (optional: include "-" and "+" symbols)

#### Optional: annotation objects
```
minus <- textGrob("-", gp = gpar(col = "black", fontsize = 50))
equals <- textGrob("=", gp = gpar(col = "black", fontsize = 50))
```

#### Combine
```
fig1 <- mat1_plot + (wrap_elements(minus))  + mat2_plot + (wrap_elements(equals)) + mat_diff_plot + 
  plot_layout(guides = "collect",
              widths = c(5,.5,5,.5,5)) & 
  theme(legend.position = "right",
        legend.key.height = unit(1.25, "cm"))
```

# Example 2 
## Coefficient plot of rG with external traits (Figure 3)

Files (.csv) needed:
1. Bivariate LDSC output of full GWAS and external traits (rG and SE estimates)
2. Bivariate LDSC output of downsampled GWAS and external traits (rG and SE estimates)

### Step 1 - Read bivariate LDSC output (full and downsampled (ds)) and merge
```
ldsc_full <- import("ldsc_bivariate_full_external.csv") 

# Take a look at the raw dataframe
head(ldsc_full)
   trait1     trait2        rg    se  
1  latent_var external_var1 0.63  0.17 
2  latent_var external_var2 0.26  0.1  
3  latent_var external_var3 0.83  0.18 
4  latent_var external_var4 0.54  0.17 
5  latent_var external_var5 0.64  0.01 
6  latent_var external_var6 0.21  0.13 

# Change variables names and drop latent variable (it should be a constant across all rows)
ldsc_full <- ldsc_full %>%
  select(-trait1, "external_gwas"=trait2, "rg_full"=rg, "se_full"=se)

#repeat above steps for correlations with downsampled sumstats
ldsc_ds <- import("ldsc_bivariate_ds_external.csv") %>% 
  select(-trait1, "external_gwas"=trait2, "rg_ds"=rg, "se_ds"=se)

#merge
ldsc_both <- full_join(ldsc_full, ldsc_ds, by="external_gwas")
```

### Step 2 - Compute upper/lower bounds for confidence intervals
```
ldsc_both <- ldsc_both %>% 
  mutate(ub_full = rg_full + 1.96*se_full,
         lb_full = rg_full - 1.96*se_full,
         ub_ds = rg_ds + 1.96*se_ds,
         lb_ds = rg_ds - 1.96*se_ds)
```

### Step 3 - Visualize (main coefficient plot, two marginal kernel density plots)

#### Step 3.1 - Coefficient plot
```
coef_plot <- ggplot(ldsc_both, aes(rg_ds, rg_full, col=rg_full)) +
  geom_errorbar(aes(xmax = ub_full, xmin = lb_full), 
                color="grey",  width=0.02) +
  geom_errorbar(aes(ymax = ub_ds, ymin = lb_ds), 
                color="grey",  width=0.02) +
  geom_point(size=3) +
  geom_abline(slope = 1, intercept = 0) +
  theme_classic() +
  theme(legend.position = "none") +
  labs(x=expression(italic(r[g]) ~ "with Downsampled GWAS"),
       y=expression(italic(r[g]) ~ "with Full")) +
  annotate("segment", x=0, xend=0, y=-1, yend = 0, linetype="dotted") +
  annotate("segment", x=-1, xend=0, y=0, yend = 0, linetype="dotted") 
```

#### Step 3.2 - Marginal kernel density plots 

***
**Note**: 
There are several methods for appending marginal density plots to a ggplot2 object. At the time of writing, however, the authors are aware of only one method to produce these plots while also using a gradient fill. That method relies on the package "ggridges" and is described below. If a gradient fill is not required, users are encouraged to explore the "ggside" package.
***
```
marginal_full <- ldsc_both %>% 
  mutate(name = as.factor("name")) %>% 
  ggplot(aes(rg_full, name, fill=after_stat(x))) +
  geom_density_ridges_gradient()+
  theme_void() +
  theme(legend.position = "none",
        plot.margin = margin(0,0,0,0)) +
  scale_fill_gradientn(limits = c(-1,1), colours = c("red", "white", "navyblue")) +
  coord_flip(expand = FALSE, clip = "off") #change orientation of axes

marginal_ds <- ldsc_both %>% 
  mutate(name = as.factor("name")) %>% 
  ggplot(aes(rg_ds, name, fill=after_stat(x))) +
  geom_density_ridges_gradient()+
  theme_void() +
  theme(legend.position = "none",
        plot.margin = margin(0,0,0,0)) +
  scale_fill_gradientn(limits = c(-1,1), colours = c("red", "white", "navyblue")) +
  coord_cartesian(expand = FALSE, clip = "off")
```

### Step 4 - Bind coefficient and marginal kernel density plots together

#### Step 4.1 - Define layout for patchwork object 

* A=coef_plot
* B=marginal_full
* C=marginal_ds
* #=blank space

```
layout <- "
CCC##
CCC##
AAABB
AAABB
AAABB
"
```
### Step 4.2 - Bind plots according to layout
```
fig3 <- coef_plot + marginal_full + marginal_ds + plot_layout(design = layout)
```

# Example 3 
## Polygenic prediction plot

We combined metrics of performance (r2) and precision (95% CI) to compare how well full and downsampled PGSs predicted related phenotypes in a target sample. Specifically, we computed the ratio of r2 (r2_ds/r2_full)for each phenotype prediction and the absolute (%) overlap between the 95% cis of the r2. The code below shows how these were computed and visualized. 

Files (.csv) needed:
1. Phenotypic predictions using PGS from full GWAS 
2. Phenotypic predictions using PGS from downsampled GWAS

### Step 1 - Read in full and downsampled phenotype predictions (r2, r2_ub, r2_lb) and merge
```
pheno_full <- import("pheno_pred_full.csv")

# Take a look at the raw dataframe of results of models using full sample sumstats
head(pheno_full)
   pheno   r2    se   lb     ub
1  pheno_1 0.51  0.14 0.236  0.784
2  pheno_2 0.76  0.07 0.623  0.897
3  pheno_3 0.35  0.13 0.0952 0.605
4  pheno_4 0.73  0.08 0.573  0.887
5  pheno_5 0.46  0.15 0.166  0.754
6  pheno_6 0.89  0.06 0.772  1.01 

#Rename variables 
pheno_full <- pheno_full %>%
  select(pheno, "r2_full" = r2, "r2_ub_full" = ub, "r2_lb_full" = lb)

# Repeat for results of models using downsampled sumstats
pheno_ds <- import("pheno_pred_ds.csv") %>% 
  select(pheno, "r2_ds" = r2, "r2_ub_ds" = ub, "r2_lb_ds" = lb)

# Merge full and downsampled 
pheno_pred <- full_join(pheno_full, pheno_ds, by = "pheno")
```

### Step 2 - Compute r2 ratio and absolute (%) overlap in 95% ci of the r2s
```
pheno_final <- pheno_pred %>% 
  #ratio
  mutate(r2_ratio = r2_ds/r2_full) %>% 
  #absolute (%) overlap
  mutate(r2_ci_range = pmax(r2_ub_full, r2_ub_ds) - pmin(r2_lb_full, r2_lb_ds),
         r2_ci_overlap = pmin(r2_ub_full, r2_ub_ds) - pmax(r2_lb_full, r2_lb_ds)) %>% 
  mutate(r2_ci_pct_overlap = (r2_overlap/r2_range)*100) %>%
  select(-c(r2_ci_range, r2_ci_overlap))
```

### Step 3 - Visualize 
```
fig4 <- ggplot(pheno_final, aes(r2_ratio, r2, col=pheno, fill=pheno)) +
  geom_vline(xintercept = 1, linetype="dashed", linewidth=1) +
  geom_vline(xintercept = c(.5, 1.5), linetype="dotted") +
  geom_star(starshape = "hexagon", starstroke=1, size=5) + #because "hexagons are the bestagons"
  theme_classic() +
  labs(y = "CI Overlap (%)",
       x = expression(bold(paste("Ratio of ", Delta, bolditalic(R^2)))))
```

