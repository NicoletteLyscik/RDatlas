# 04_fit_coMDS.R
#
# What it does: builds the rare disease map. It runs t-SNE on each of the three BioBERT distance
# matrices (phenotypes, genes, clinical definitions), combines the three t-SNE embeddings into one
# consensus map with coMDS, and saves the map and an interactive plot.
#
# Requires:
#   - results/phenotype_distance_matrix.csv, gene_distance_matrix.csv, clinical_distance_matrix.csv
#     (from 03_fit_llm_embeddings.py)
#   - data/processed/: disease_categories.csv (01d), phenotype_sentences.csv (02a),
#     gene_function_summaries.csv (02b), clinical_descriptions_data.csv (01c); used for colors and hover text
#   - R packages: here, readr, Rtsne, coMDS, dplyr, tibble, plotly, htmlwidgets, Polychrome
#
# Settings: NDIM = 2 makes the 2-D map that 05a-05d evaluate; NDIM = 3 makes a 3-D map.
#
# Output (<d> is NDIM):
#   coMDS_<d>D_embedding.csv             one row per disease: map coordinates (V1, V2, ...), disease,
#                                        Categories, GeneSymbols, Phenotypes, ClinicalDefinition, hover_text
#   results/coMDS_output_<d>D.rds        the fitted coMDS object
#   results/coMDS_<d>D_plot.html         interactive plot (hover over a point for the disease details)
#
# Usage: source("scripts/04_fit_coMDS.R") from the repository root (RDatlas.Rproj)

#### Settings (edit here) ####
NDIM                     <- 2    # number of map dimensions: 2 or 3
SEED                     <- 42   # seed for t-SNE and the plot colors
PERPLEXITY               <- 30   # t-SNE perplexity
MIN_SAMPLES_PER_CATEGORY <- 10   # categories with this many diseases or fewer are grouped as "Other"

RESULTS_DIR <- here::here("results")
DATA_DIR    <- here::here("data", "processed")

Sys.setenv("VROOM_CONNECTION_SIZE" = 50000000)
read_data <- function(dir, file) readr::read_csv(file.path(dir, file), show_col_types = FALSE)

#### Load in data ####
phenotype_dist_df     <- read_data(RESULTS_DIR, "phenotype_distance_matrix.csv")
gene_dist_df          <- read_data(RESULTS_DIR, "gene_distance_matrix.csv")
clinical_dist_df      <- read_data(RESULTS_DIR, "clinical_distance_matrix.csv")
disease_categories_df <- read_data(DATA_DIR, "disease_categories.csv")
phenotypes            <- read_data(DATA_DIR, "phenotype_sentences.csv")
gene_summaries        <- read_data(DATA_DIR, "gene_function_summaries.csv")
clinical_definitions  <- read_data(DATA_DIR, "clinical_descriptions_data.csv")

#### Align diseases across data sources ####
# Keep the diseases that have all three kinds of data (for example, diseases without a gene
# summary are left out of the map).
keep_diseases <- Reduce(intersect, list(
  phenotype_dist_df$DisorderName,
  gene_dist_df$DisorderName,
  clinical_dist_df$DisorderName
))
message(length(keep_diseases), " diseases have phenotype, gene and clinical data")

# subset a distance data frame to a keep_diseases x keep_diseases matrix
align_dist_matrix <- function(df, diseases) {
  m <- df |>
    tibble::column_to_rownames("DisorderName") |>
    as.matrix()
  m[diseases, diseases]
}

phenotype_dist <- align_dist_matrix(phenotype_dist_df, keep_diseases)
gene_dist      <- align_dist_matrix(gene_dist_df, keep_diseases)
clinical_dist  <- align_dist_matrix(clinical_dist_df, keep_diseases)

#### Clean up disease categories ####
disease_categories <- dplyr::left_join(
  data.frame(DisorderName = keep_diseases), disease_categories_df, by = "DisorderName"
)
category_freq   <- table(disease_categories$Categories)
misc_categories <- names(category_freq)[category_freq <= MIN_SAMPLES_PER_CATEGORY]
disease_categories$Categories[disease_categories$Categories %in% misc_categories] <- "Other"
disease_categories$Categories[is.na(disease_categories$Categories)] <- "Other"
print(table(disease_categories$Categories))

#### t-SNE on each distance matrix ####
run_tsne <- function(dist_mat) {
  set.seed(SEED)
  ts <- Rtsne::Rtsne(dist_mat, is_distance = TRUE, perplexity = PERPLEXITY, dims = NDIM)
  rownames(ts$Y) <- keep_diseases
  ts$Y
}

tsne_embedding_list <- list(
  phenotypes = run_tsne(phenotype_dist),
  genes      = run_tsne(gene_dist),
  clinical   = run_tsne(clinical_dist)
)

#### Fit coMDS on the t-SNE embeddings ####
comds_out <- coMDS::coMDS(embed_list = tsne_embedding_list, ndim = NDIM)
saveRDS(comds_out, file = file.path(RESULTS_DIR, sprintf("coMDS_output_%dD.rds", NDIM)))

#### Build the map table (coordinates plus details about each disease) ####
coords <- as.data.frame(comds_out$gspace)
names(coords) <- paste0("V", seq_len(NDIM))
coords$disease <- keep_diseases

lookup <- function(df, column) df[[column]][match(coords$disease, df$DisorderName)]
coords$Categories         <- lookup(disease_categories, "Categories")
coords$GeneSymbols        <- lookup(gene_summaries, "GeneSymbols")
coords$Phenotypes         <- lookup(phenotypes, "Sentence")
coords$ClinicalDefinition <- lookup(clinical_definitions, "Sentence")

# Keep only the phenotype terms from a sentence, capped at n_max terms
top_phenotypes <- function(x, n_max = 8) {
  vapply(x, function(s) {
    if (is.na(s)) return("(not available)")
    s <- sub("^[^:]*:\\s*", "", s)           # drop any lead-in before a colon
    s <- sub("\\.\\s*$", "", s)              # drop the final period
    terms <- trimws(strsplit(s, "[,;]")[[1]])
    shown <- paste(utils::head(terms, n_max), collapse = ", ")
    if (length(terms) > n_max) shown <- paste0(shown, " (+", length(terms) - n_max, " more)")
    shown
  }, character(1), USE.NAMES = FALSE)
}

# Escape HTML, fill missing values, and wrap long text with <br>
format_hover <- function(x, width = 60) {
  x <- gsub(">", "&gt;", gsub("<", "&lt;", ifelse(is.na(x), "(not available)", x)))
  vapply(x, function(s) paste(strwrap(s, width = width), collapse = "<br>"),
         character(1), USE.NAMES = FALSE)
}

coords$hover_text <- paste0(
  "<b>", coords$disease, "</b> (", coords$Categories, ")<br><br>",
  "<b>Phenotypes:</b> ", format_hover(top_phenotypes(coords$Phenotypes)), "<br><br>",
  "<b>Genes:</b> ", format_hover(coords$GeneSymbols), "<br><br>",
  "<b>Clinical definition:</b><br>", format_hover(coords$ClinicalDefinition)
)

#### Interactive plot ####
# distinguishable colors for any number of categories
categories <- unique(coords$Categories)
set.seed(SEED)
category_colors <- stats::setNames(
  as.character(Polychrome::createPalette(length(categories), seedcolors = c("#EE8866", "#77AADD", "#44BB99"))),
  categories
)

if (NDIM == 2) {
  p <- plotly::plot_ly(
    coords, x = ~V1, y = ~V2, color = ~Categories, colors = category_colors,
    text = ~hover_text, hoverinfo = "text", type = "scatter", mode = "markers",
    marker = list(size = 8, opacity = 0.7)
  )
} else {
  p <- plotly::plot_ly(
    coords, x = ~V1, y = ~V2, z = ~V3, color = ~Categories, colors = category_colors,
    text = ~hover_text, hoverinfo = "text", type = "scatter3d", mode = "markers",
    marker = list(size = 3, opacity = 0.7)
  ) |>
    plotly::layout(
      title = "Rare Disease Atlas (3D)",
      scene = list(xaxis = list(title = "Dimension 1"),
                   yaxis = list(title = "Dimension 2"),
                   zaxis = list(title = "Dimension 3"))
    )
}
p <- plotly::layout(p, hoverlabel = list(align = "left", font = list(size = 11)))
p

#### Save outputs ####
write.csv(coords, here::here(sprintf("coMDS_%dD_embedding.csv", NDIM)), row.names = FALSE)
htmlwidgets::saveWidget(p, file.path(RESULTS_DIR, sprintf("coMDS_%dD_plot.html", NDIM)))
