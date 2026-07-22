library(readr)
library(coMDS)
library(ggplot2)


Sys.setenv("VROOM_CONNECTION_SIZE" = 50000000)

DATA_DIR <- here::here("data", "processed")
RESULTS_DIR <- here::here("results")

#### Load in data ####

# phenotypes
phenotype_dist_df <- read_csv(
  file.path(RESULTS_DIR, "phenotype_distance_matrix.csv"),
  show_col_types = FALSE
)

# genes
gene_dist_df <- read_csv(
  file.path(RESULTS_DIR, "gene_distance_matrix.csv"),
  show_col_types = FALSE
)

# clinical descriptions
clinical_dist_df <- read_csv(
  file.path(RESULTS_DIR, "clinical_distance_matrix.csv"),
  show_col_types = FALSE
)

# disease categories
disease_categories_df <- read_csv(
  file.path(DATA_DIR, "disease_categories.csv"),
  show_col_types = FALSE
)

#### Align Diseases across Data Sources ####
keep_diseases <- intersect(
  phenotype_dist_df$DisorderName,
  gene_dist_df$DisorderName
) |>
  intersect(
    clinical_dist_df$DisorderName
  )
str(keep_diseases)

keep_diseases_df <- data.frame(DisorderName = keep_diseases)

# align distance matrices
phenotype_dist <- phenotype_dist_df |> 
  tibble::column_to_rownames("DisorderName") |> 
  as.matrix()
phenotype_dist <- phenotype_dist[keep_diseases, keep_diseases]

gene_dist <- gene_dist_df |> 
  tibble::column_to_rownames("DisorderName") |> 
  as.matrix()
gene_dist <- gene_dist[keep_diseases, keep_diseases]

clinical_dist <- clinical_dist_df |> 
  tibble::column_to_rownames("DisorderName") |> 
  as.matrix()
clinical_dist <- clinical_dist[keep_diseases, keep_diseases]
  
disease_categories <- dplyr::left_join(
  keep_diseases_df, disease_categories_df, by = "DisorderName"
)

#### Clean up disease categories ####
MIN_SAMPLES_PER_CATEGORY <- 5
disease_category_freq <- table(disease_categories$Categories)
sum(is.na(disease_categories$Categories))
misc_categories <- names(disease_category_freq)[disease_category_freq <= MIN_SAMPLES_PER_CATEGORY]
disease_categories$Categories[disease_categories$Categories %in% misc_categories] <- "Other"
disease_categories$Categories[is.na(disease_categories$Categories)] <- "Other"
table(disease_categories$Categories)

#### Look at each distance matrix separately ####

# tSNE
tsne_phenotype <- Rtsne::Rtsne(phenotype_dist, is_distance = TRUE, perplexity = 30)
tsne_gene <- Rtsne::Rtsne(gene_dist, is_distance = TRUE, perplexity = 30)
tsne_clinical <- Rtsne::Rtsne(clinical_dist, is_distance = TRUE, perplexity = 30)

p <- ggplot(as.data.frame(tsne_phenotype$Y)) +
  aes(x = V1, y = V2, color = disease_categories$Categories) +
  geom_point() +
  theme_minimal() +
  labs(
    x = "tSNE Component 1",
    y = "tSNE Component 2"
  )

# MDS
mds_phenotype <- cmdscale(phenotype_dist, k = 2)
mds_gene <- cmdscale(gene_dist, k = 2)
mds_clinical <- cmdscale(clinical_dist, k = 2)

p <- ggplot(as.data.frame(mds_phenotype)) +
  aes(x = V1, y = V2, color = disease_categories$Categories) +
  geom_point() +
  theme_minimal() +
  labs(
    x = "MDS Component 1",
    y = "MDS Component 2"
  )

#### Fit CoMDS ####
dr_list <- list(
  phenotypes = phenotype_dist,
  genes = gene_dist,
  clinical = clinical_dist
)

comds_out <- coMDS(dr_list, ndim = 2)
saveRDS(comds_out, file = file.path(RESULTS_DIR, "coMDS_output.rds"))
# plot_coMDS(comds_out, color = disease_categories$Categories)

coords <- as.data.frame(comds_out$gspace) |> 
  dplyr::mutate(
    Categories = disease_categories$Categories
  )
coords$disease <- rownames(comds_out$gspace)

### 7. Plot using ggplot2
p <- ggplot(coords, aes(x = V1, y = V2, color = Categories)) +
  geom_point(alpha = 0.7, size = 1.5) +
  theme_minimal() +
  labs(
    title = "coMDS 2D Embedding",
    x = "Dimension 1",
    y = "Dimension 2"
  )

print(p)
plotly::ggplotly(p)

### 8. Save outputs
write.csv(coords, "coMDS_2D_embedding.csv", row.names = FALSE)
ggsave("coMDS_2D_plot.png", plot = p, width = 8, height = 6, dpi = 300)
