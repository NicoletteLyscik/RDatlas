library(readr)
library(coMDS)
library(ggplot2)
library(here)

Sys.setenv("VROOM_CONNECTION_SIZE" = 50000000)

# Directories
RESULTS_DIR <- here("results")
DATA_DIR    <- here("data", "processed")

### Load data
phenotype_dist_df <- read_csv(file.path(RESULTS_DIR, "phenotype_distance_matrix.csv"),show_col_types = FALSE)
gene_dist_df      <- read_csv(file.path(RESULTS_DIR, "gene_distance_matrix.csv"), show_col_types = FALSE)
clinical_dist_df  <- read_csv(file.path(DATA_DIR, "clinical_distance_matrix.csv"), show_col_types = FALSE)
disease_categories_df <- read_csv(file.path(DATA_DIR, "disease_categories.csv"), show_col_types = FALSE)

### Align diseases across datasets
keep_diseases <- Reduce(
  intersect,
  list(
    phenotype_dist_df$DisorderName,
    gene_dist_df$DisorderName,
    clinical_dist_df$DisorderName
  )
)

### Convert distance matrices to aligned matrices
phenotype_dist <- as.matrix(phenotype_dist_df |> tibble::column_to_rownames("DisorderName"))[keep_diseases, keep_diseases]
gene_dist      <- as.matrix(gene_dist_df      |> tibble::column_to_rownames("DisorderName"))[keep_diseases, keep_diseases]
clinical_dist  <- as.matrix(clinical_dist_df  |> tibble::column_to_rownames("DisorderName"))[keep_diseases, keep_diseases]

### Disease categories
disease_categories <- dplyr::left_join(
  data.frame(DisorderName = keep_diseases),
  disease_categories_df,
  by = "DisorderName"
)

### Clean categories
MIN_SAMPLES <- 5
freq <- table(disease_categories$Categories)
small <- names(freq)[freq <= MIN_SAMPLES]

disease_categories$Categories[disease_categories$Categories %in% small] <- "Other"
disease_categories$Categories[is.na(disease_categories$Categories)] <- "Other"

### t-SNE embeddings
set.seed(123)
tsne_phenotype <- Rtsne::Rtsne(phenotype_dist, is_distance = TRUE, perplexity = 30)
set.seed(123)
tsne_gene <- Rtsne::Rtsne(gene_dist, is_distance = TRUE, perplexity = 30)
set.seed(123)
tsne_clinical <- Rtsne::Rtsne(clinical_dist, is_distance = TRUE, perplexity = 30)

rownames(tsne_phenotype$Y) <- keep_diseases
rownames(tsne_gene$Y)      <- keep_diseases
rownames(tsne_clinical$Y)  <- keep_diseases

### MDS (optional visualization)
mds_phenotype <- cmdscale(phenotype_dist, k = 2)

ggplot(as.data.frame(mds_phenotype)) +
  aes(x = V1, y = V2, color = disease_categories$Categories) +
  geom_point() +
  theme_minimal()

### Build t-SNE distance matrices
tsne_dist_list <- list(
  phenotypes = dist(tsne_phenotype$Y),
  genes      = dist(tsne_gene$Y),
  clinical   = dist(tsne_clinical$Y)
)

### CoMDS
comds_out <- coMDS::coMDS(D_list = tsne_dist_list, ndim = 2)
saveRDS(comds_out, file = file.path(RESULTS_DIR, "coMDS_output.rds"))

rownames(comds_out$gspace) <- keep_diseases

coords <- as.data.frame(comds_out$gspace) |>
  dplyr::rename(V1 = CoMDS1, V2 = CoMDS2) |>
  dplyr::mutate(
    disease = rownames(comds_out$gspace),
    Categories = disease_categories$Categories[
      match(disease, disease_categories$DisorderName)
    ]
  )

### Plot
p <- ggplot(coords, aes(
  x = V1, y = V2, color = Categories,
  text = paste0("Disorder: ", disease, "\nCategory: ", Categories)
)) +
  geom_point(alpha = 0.7, size = 1.5) +
  theme_minimal() +
  labs(title = "Rare Disease Atlas", x = "Dimension 1", y = "Dimension 2")

plotly::ggplotly(p, tooltip = "text")

### Save outputs
write.csv(coords, "coMDS_2D_embedding.csv", row.names = FALSE)
ggsave("coMDS_2D_plot.png", plot = p, width = 8, height = 6, dpi = 300)
