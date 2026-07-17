Sys.setenv("VROOM_CONNECTION_SIZE" = 5000000)

### 1. Read CSVs
phenotypes_df <- readr::read_csv(
  "biobert_disease_similarity_phenotypes_shared.csv",
  show_col_types = FALSE
)

genes_df <- readr::read_csv(
  "biobert_disease_similarity_genes_shared.csv",
  show_col_types = FALSE
)

### 2. Clean disease labels 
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
message("Starting coMDS on full dataset at: ", Sys.time())
comds_out <- coMDS::coMDS(dr_list, ndim = 2)
message("Finished coMDS at: ", Sys.time())

### 6. Add disease classifications
disease_order_out <- rownames(genes_mat)
classification <- readr::read_csv("rare_disease_categories.csv", show_col_types = FALSE)

category_vec <- classification$Category[match(tolower(disease_order_out), tolower(classification$Disease))]

### 7. Plot 
coMDS::plot_coMDS(comds_out, color = category_vec, type = "scores")

### 8. Build a data frame for plotting from actual coMDS output
head(rownames(comds_out$gspace))
identical(rownames(comds_out$gspace), disease_order_out)  # check this

mds_coords <- as.data.frame(comds_out$gspace)
colnames(mds_coords) <- c("Dim1", "Dim2")

plot_df <- data.frame(
  disease_name = rownames(comds_out$gspace),
  Dim1 = mds_coords$Dim1,
  Dim2 = mds_coords$Dim2,
  category = category_vec
)

### 9. Interactive plotly version
plt <- ggplot2::ggplot(plot_df, ggplot2::aes(x = Dim1, y = Dim2, color = category,
                                             text = paste("Disease:", disease_name,
                                                          "<br>Category:", category))) +
  ggplot2::geom_point()

interactive_plt <- plotly::ggplotly(plt, tooltip = "text") |>
  plotly::layout(
    title = list(text = "Disease Similarity MDS"),
    legend = list(orientation = "v", x = 1.02, y = 0.5),
    hoverlabel = list(bgcolor = "white", font = list(size = 12))
  ) |>
  plotly::style(marker = list(size = 6, opacity = 0.8)) |>
  plotly::config(displayModeBar = TRUE,
                 modeBarButtonsToRemove = c("lasso2d", "select2d"))

interactive_plt