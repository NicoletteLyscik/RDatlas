library(readr)
library(coMDS)
library(ggplot2)

Sys.setenv("VROOM_CONNECTION_SIZE" = 50000000)

RESULTS_DIR <- here::here("results")
DATA_DIR    <- here::here("data", "processed")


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
  file.path(DATA_DIR, "clinical_distance_matrix.csv"),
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
#### Fit CoMDS on the phenotype/gene/clinical distance matrices ####
dist_list <- list(
  phenotypes = as.dist(phenotype_dist),
  genes = as.dist(gene_dist),
  clinical = as.dist(clinical_dist)
)
comds_out <- coMDS::coMDS(D_list = dist_list, ndim = 3)
saveRDS(comds_out, file = file.path(RESULTS_DIR, "coMDS_output.rds"))
# attach disease names/categories to the consensus embedding
rownames(comds_out$gspace) <- keep_diseases
coords <- as.data.frame(comds_out$gspace) |>
  dplyr::rename(
    V1 = CoMDS1,
    V2 = CoMDS2,
    V3 = CoMDS3
  ) |>
  dplyr::mutate(
    disease = rownames(comds_out$gspace),
    Categories = disease_categories$Categories[match(disease, disease_categories$DisorderName)]
  )
### 7. Plot using plotly (3D scatter)
# Unique categories
cats <- unique(coords$Categories)
N <- length(cats)
# distinguishable colors for an arbitrary number of categories
color_vec <- Polychrome::createPalette(N, seedcolors = c("#EE8866", "#77AADD", "#44BB99"))
color_vec <- as.character(color_vec)
# Map categories → colors
category_colors <- setNames(color_vec, cats)
# Build plot
p3d <- plotly::plot_ly(
  coords,
  x = ~V1,
  y = ~V2,
  z = ~V3,
  color = ~Categories,
  colors = category_colors,
  text = ~paste0("Disorder: ", disease, "<br>Category: ", Categories),
  hoverinfo = "text",
  type = "scatter3d",
  mode = "markers",
  marker = list(size = 3, opacity = 0.7)
) |>
  plotly::layout(
    title = "Rare Disease Atlas (3D)",
    scene = list(
      xaxis = list(title = "Dimension 1"),
      yaxis = list(title = "Dimension 2"),
      zaxis = list(title = "Dimension 3")
    )
  )
p3d
### 8. Save outputs
write.csv(coords, "coMDS_3D_embedding.csv", row.names = FALSE)
htmlwidgets::saveWidget(p3d, file.path(RESULTS_DIR, "coMDS_3D_plot.html"))