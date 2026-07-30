library(readr)
library(coMDS)
library(ggplot2)
library(Polychrome)

Sys.setenv("VROOM_CONNECTION_SIZE" = 50000000)

RESULTS_DIR <- here::here("results")
DATA_DIR    <- here::here("data", "processed")

#### Load in data ####

phenotype_dist_df <- read_csv(file.path(RESULTS_DIR, "phenotype_distance_matrix.csv"), show_col_types = FALSE)
gene_dist_df <- read_csv(file.path(RESULTS_DIR, "gene_distance_matrix.csv"), show_col_types = FALSE)
clinical_dist_df <- read_csv(file.path(DATA_DIR, "clinical_distance_matrix.csv"), show_col_types = FALSE)
disease_categories_df <- read_csv(file.path(DATA_DIR, "disease_categories.csv"), show_col_types = FALSE)
Phenotypes <- read_csv(file.path(DATA_DIR, "phenotype_sentences.csv"), show_col_types = FALSE)
Genes <- read_csv(file.path(DATA_DIR, "gene_sentences.csv"), show_col_types = FALSE)
ClinicalDefinition <- read_csv(file.path(DATA_DIR, "clinical_descriptions_data.csv"), show_col_types = FALSE)

#### Align Diseases across Data Sources ####
keep_diseases <- intersect(
  phenotype_dist_df$DisorderName,
  gene_dist_df$DisorderName
) |>
  intersect(clinical_dist_df$DisorderName)
str(keep_diseases)

keep_diseases_df <- data.frame(DisorderName = keep_diseases)

# align a distance data frame to a matrix subset to keep_diseases x keep_diseases
align_dist_matrix <- function(df, diseases) {
  m <- df |>
    tibble::column_to_rownames("DisorderName") |>
    as.matrix()
  m[diseases, diseases]
}

phenotype_dist <- align_dist_matrix(phenotype_dist_df, keep_diseases)
gene_dist <- align_dist_matrix(gene_dist_df, keep_diseases)
clinical_dist <- align_dist_matrix(clinical_dist_df, keep_diseases)

disease_categories <- dplyr::left_join(
  keep_diseases_df, disease_categories_df, by = "DisorderName"
)

#### Clean up disease categories ####
MIN_SAMPLES_PER_CATEGORY <- 10
disease_category_freq <- table(disease_categories$Categories)
sum(is.na(disease_categories$Categories))
misc_categories <- names(disease_category_freq)[disease_category_freq <= MIN_SAMPLES_PER_CATEGORY]
disease_categories$Categories[disease_categories$Categories %in% misc_categories] <- "Other"
disease_categories$Categories[is.na(disease_categories$Categories)] <- "Other"
table(disease_categories$Categories)

#### Run tSNE on each modality's distance matrix ####
run_tsne <- function(dist_mat, diseases, seed = 42, perplexity = 30, dims = 3) {
  set.seed(seed)
  ts <- Rtsne::Rtsne(dist_mat, is_distance = TRUE, perplexity = perplexity, dims = dims)
  rownames(ts$Y) <- diseases
  ts
}

tsne_phenotype <- run_tsne(phenotype_dist, keep_diseases)
tsne_gene <- run_tsne(gene_dist, keep_diseases)
tsne_clinical <- run_tsne(clinical_dist, keep_diseases)

#### Fit CoMDS on the tSNE embeddings ####
tsne_embedding_list <- list(
  phenotypes = tsne_phenotype$Y,
  genes = tsne_gene$Y,
  clinical = tsne_clinical$Y
)
comds_out <- coMDS::coMDS(embed_list = tsne_embedding_list, ndim = 3)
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
    Categories = disease_categories$Categories[match(disease, disease_categories$DisorderName)],
    Genes = gene_list_df$Sentence[match(disease, gene_list_df$DisorderName)],
    Phenotypes = phenotype_list_df$Sentence[match(disease, phenotype_list_df$DisorderName)],
    ClinicalDefinition = clinical_def_df$Sentence[match(disease, clinical_def_df$DisorderName)]
  )

html_escape <- function(x) {
  x <- ifelse(is.na(x), "(not available)", x)
  gsub("<", "&lt;", gsub(">", "&gt;", x))
}

# wrap long text onto multiple lines by inserting <br> at word boundaries
wrap_html <- function(x, width = 60) {
  x <- ifelse(is.na(x), "(not available)", x)
  vapply(x, function(s) paste(strwrap(s, width = width), collapse = "<br>"), character(1))
}

coords <- coords |>
  dplyr::mutate(
    hover_text = paste0(
      "<b>", disease, "</b> (", Categories, ")<br><br>",
      "<b>Genes:</b><br>", wrap_html(html_escape(Genes)), "<br><br>",
      "<b>Phenotypes:</b><br>", wrap_html(html_escape(Phenotypes)), "<br><br>",
      "<b>Clinical definition:</b><br>", wrap_html(html_escape(ClinicalDefinition))
    )
  )

### 7. Plot using plotly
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
  text = ~hover_text,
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
    ),
    hoverlabel = list(
      align = "left",
      font = list(size = 11)
    )
  )

p3d

### 8. Save outputs
write.csv(coords, "coMDS_3D_embedding.csv", row.names = FALSE)
htmlwidgets::saveWidget(p3d, file.path(RESULTS_DIR, "coMDS_3D_plot.html"))