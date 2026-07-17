# load in packages
devtools::install_github("tiffanymtang/coMDS", ref = "ee703cb8", subdir = "coMDS", force = TRUE)

library(coMDS)
library(dplyr)
library(ggplot2)
library(Rtsne)
library(umap)
library(patchwork)

# set seed
set.seed(331)

dr_list <- list(
  genes = genes_df,
  phenotypes = phenotypes_df
)

comds_out <- coMDS(embed_list = dr_list, ndim = 2)

plot_coMDS(comds_out)
