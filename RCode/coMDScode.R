library(readr)
library(coMDS)
library(ggplot)

# Read CSVs 
phenotypes_df <- read_csv(
  "biobert_disease_similarity_phenotypes_shared.csv",
  show_col_types = FALSE
)

genes_df <- read_csv(
  "biobert_disease_similarity_genes_shared.csv",
  show_col_types = FALSE
)

# Convert first column to row names, then to matrices
phenotypes_mat <- as.matrix(as.data.frame(phenotypes_df[ , -1]))
rownames(phenotypes_mat) <- phenotypes_df[[1]]

genes_mat <- as.matrix(as.data.frame(genes_df[ , -1]))
rownames(genes_mat) <- genes_df[[1]]

# Match row names and create list
colnames(phenotypes_mat) <- colnames(phenotypes_df)[-1]
colnames(genes_mat) <- colnames(genes_df)[-1]

dr_list <- list(
  phenotypes = phenotypes_mat,
  genes = genes_mat
)

#  Run coMDS
comds_out <- coMDS(dr_list, ndim = 2)

# Extract coordinates 
coords <- as.data.frame(comds_out$Y)
coords$disease <- rownames(comds_out$Y)

#  Plot with ggplot (coMDS_plot was not working)
p <- ggplot(coords, aes(x = V1, y = V2)) +
  geom_point(alpha = 0.7, size = 1.5) +
  theme_minimal() +
  labs(
    title = "coMDS 2D Embedding",
    x = "Dimension 1",
    y = "Dimension 2"
  )

print(p)

# Save outputs
write.csv(coords, "coMDS_2D_embedding.csv", row.names = FALSE)
ggsave("coMDS_2D_plot.png", plot = p, width = 8, height = 6, dpi = 300)
