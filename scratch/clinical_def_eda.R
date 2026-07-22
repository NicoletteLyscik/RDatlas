#### Setup #### 
DATA_DIR <- here::here("data")

#### Load in data ####
clinical_categories <- data.table::fread(
  file.path(DATA_DIR, "rare_disease_categories.csv"),
  data.table = FALSE
)
clinical_desc <- data.table::fread(
  file.path(DATA_DIR, "disease_clinical_def_sentences.csv"),
  data.table = FALSE
)
clinical_dist <- data.table::fread(
  file.path(DATA_DIR, "biobert_sentence_similarity_clinical_defs.csv"),
  data.table = FALSE, 
  header = TRUE
) |>
  tibble::column_to_rownames("V1")

#### fit MDS on clinical_dist ####
clinical_mds <- cmdscale(as.dist(clinical_dist), k = 2, eig = TRUE)
str(clinical_mds)
clinical_mds_df <- as.data.frame(clinical_mds$points) |>
  dplyr::rename(MDS1 = V1, MDS2 = V2) |>
  dplyr::mutate(
    .id = clinical_desc$DisorderName
  ) |>
  dplyr::left_join(
    clinical_categories,
    by = c(".id" = "Disease")
  ) |>
  tibble::as_tibble()

plt <- ggplot2::ggplot(clinical_mds_df) +
  ggplot2::aes(
    x = MDS1, y = MDS2, color = Category
  ) +
  ggplot2::geom_point() #+
  # ggplot2::guides(color = "none")
plotly::ggplotly(plt)

#### run t-SNE on clinical_dist ####
clinical_tsne <- Rtsne::Rtsne(as.dist(clinical_dist), dims = 2, perplexity = 30, verbose = TRUE, max_iter = 500)
str(clinical_tsne)
clinical_tsne_df <- as.data.frame(clinical_tsne$Y) |>
  dplyr::rename(tSNE1 = V1, tSNE2 = V2) |>
  dplyr::mutate(
    .id = clinical_desc$DisorderName
  ) |>
  dplyr::left_join(
    clinical_categories,
    by = c(".id" = "Disease")
  ) |>
  tibble::as_tibble()

plt <- ggplot2::ggplot(clinical_tsne_df) +
  ggplot2::aes(
    x = tSNE1, y = tSNE2, color = Category
  ) +
  ggplot2::geom_point() #+
  # ggplot2::guides(color = "none")
plotly::ggplotly(plt)
