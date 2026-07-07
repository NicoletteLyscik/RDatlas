library(readr)
library(coMDS)
library(ggplot2)


Sys.setenv("VROOM_CONNECTION_SIZE" = 50000000)


### 1. Read CSVs
phenotypes_df <- read_csv(
  "biobert_sentence_similarity_phenotypes.csv",
  show_col_types = FALSE
)

genes_df <- read_csv(
  "biobert_sentence_similarity_genes.csv",
  show_col_types = FALSE
)


### 2. Clean disease labels (TA requirement)
clean_labels <- function(x) {
  x <- trimws(x)                     # remove leading/trailing spaces
  x <- gsub("_", " ", x)             # replace underscores
  x <- gsub("\\s+", " ", x)          # collapse multiple spaces
  x
}

phenotypes_df[[1]] <- clean_labels(phenotypes_df[[1]])
genes_df[[1]] <- clean_labels(genes_df[[1]])

### 3. Convert first column to rownames, then to matrices
phenotypes_mat <- as.matrix(phenotypes_df[, -1])
rownames(phenotypes_mat) <- phenotypes_df[[1]]
colnames(phenotypes_mat) <- colnames(phenotypes_df)[-1]

genes_mat <- as.matrix(genes_df[, -1])
rownames(genes_mat) <- genes_df[[1]]
colnames(genes_mat) <- colnames(genes_df)[-1]

### 4. Create list for coMDS
dr_list <- list(
  phenotypes = phenotypes_mat,
  genes = genes_mat
)

### 5. Run coMDS
comds_out <- coMDS(dr_list, ndim = 2)

### 6. Extract 2D coordinates (TA correction)
coords <- as.data.frame(comds_out$gspace)
coords$disease <- rownames(comds_out$gspace)

### 7. Plot using ggplot2
p <- ggplot(coords, aes(x = V1, y = V2)) +
  geom_point(alpha = 0.7, size = 1.5) +
  theme_minimal() +
  labs(
    title = "coMDS 2D Embedding",
    x = "Dimension 1",
    y = "Dimension 2"
  )

print(p)

### 8. Save outputs
write.csv(coords, "coMDS_2D_embedding.csv", row.names = FALSE)
ggsave("coMDS_2D_plot.png", plot = p, width = 8, height = 6, dpi = 300)

### 9. Optional: TA-approved coMDS plot
plot_coMDS(comds_out)
