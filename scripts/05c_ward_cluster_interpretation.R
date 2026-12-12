# 05c_ward_cluster_interpretation.R
#
# What it does: describes what each Ward cluster captures. For every cluster it tests which
# Orphanet categories and which words in disease names are over-represented (one-sided Fisher's
# exact test, Benjamini-Hochberg adjusted over all tests; adjusted p < 0.05 counts as enriched),
# and reports which K-means cluster it overlaps most. Also draws the cluster map and a category
# enrichment heatmap.
#
# Requires:
#   - coMDS_2D_embedding.csv (or `coords` in the session) with V1, V2, disease and Categories;
#     see 05a_cluster_common.R
#   - R packages: here, readr, ggplot2
#   - 05a_cluster_common.R (loaded automatically)
#
# Output (results/cluster_evaluation/): ward_cluster_summary.csv, ward_category_enrichment.csv/.png,
#   ward_name_word_enrichment.csv, ward_clusters_map.png
#
# Usage: source("scripts/05c_ward_cluster_interpretation.R") from the repository root (RDatlas.Rproj)
source(here::here("scripts", "05a_cluster_common.R"))
stopifnot("disease" %in% names(coords), "Categories" %in% names(coords))

MIN_TERM   <- 10                                      # a name word must appear in at least this many diseases to be tested
STOP_WORDS <- c("with", "without", "type", "types", "syndrome", "disease", "diseases", "disorder", "disorders",
                "rare", "associated", "due", "from", "that", "other", "specified", "unspecified", "form", "forms", "congenital")

#### Over-representation test for every (Ward cluster, item) pair ####
# `items` is a long table with columns `row` (disease index) and `item` (a category or a word).
# Returns one row per (Ward cluster, item) with the counts, odds ratio, BH-adjusted p-value and the
# share of the cluster vs. the share of all diseases that have the item.
enrich <- function(items, cluster = cl$Ward) {
  items  <- unique(items)
  n_item <- table(items$item)
  grid   <- expand.grid(Ward = sort(unique(cluster)), item = names(n_item), stringsAsFactors = FALSE)
  grid$in_cluster <- mapply(function(w, it) sum(cluster[items$row[items$item == it]] == w), grid$Ward, grid$item)
  grid$item_total <- as.integer(n_item[grid$item])
  grid$size       <- as.integer(table(cluster)[as.character(grid$Ward)])
  fit <- mapply(function(a, m, s) {                 # 2x2 table: in/out of cluster x has/lacks the item
    f <- fisher.test(matrix(c(a, m - a, s - a, n - m - s + a), 2), alternative = "greater")
    c(f$estimate, f$p.value)
  }, grid$in_cluster, grid$item_total, grid$size)
  grid$odds_ratio  <- fit[1, ]
  grid$p_adj       <- p.adjust(fit[2, ], method = "BH")
  grid$pct_cluster <- 100 * grid$in_cluster / grid$size
  grid$pct_overall <- 100 * grid$item_total / n
  grid[order(grid$Ward, grid$p_adj, -grid$odds_ratio), ]
}

# Categories: one row per (disease, category)
cat_tab <- enrich(data.frame(row = rep(seq_len(n), lengths(cats)), item = unlist(cats)))
names(cat_tab)[2] <- "category"

# Name words: lower case, 4+ letters, filler words removed
words    <- lapply(tolower(cl$disease), function(s) setdiff(grep("^[a-z]{4,}$", strsplit(s, "[^a-z]+")[[1]], value = TRUE), STOP_WORDS))
word_tab <- data.frame(row = rep(seq_len(n), lengths(words)), item = unlist(words))
word_tab <- word_tab[word_tab$item %in% names(which(table(unique(word_tab)$item) >= MIN_TERM)), ]
word_tab <- enrich(word_tab)
names(word_tab)[2] <- "word"

#### Summary per Ward cluster ####
top <- function(tab, col, w, m, fmt) {                    # top m enriched items of cluster w, as text
  d <- tab[tab$Ward == w, ]
  d <- head(d[d$p_adj < 0.05 & d$odds_ratio > 1, ], m)
  if (nrow(d) == 0) return("(nothing significant)")
  paste(sprintf(fmt, d[[col]], d$pct_cluster, d$pct_overall), collapse = "; ")
}
conf <- table(KMeans = cl$KMeans, Ward = cl$Ward)
summary_tab <- do.call(rbind, lapply(sort(unique(cl$Ward)), function(w) {
  best <- which.max(conf[, w])                      # k-means cluster that overlaps this Ward cluster most
  data.frame(Ward = w, n = sum(cl$Ward == w),
             centroid_V1 = round(mean(cl$V1[cl$Ward == w]), 2),
             centroid_V2 = round(mean(cl$V2[cl$Ward == w]), 2),
             best_kmeans = as.integer(names(best)),
             pct_of_ward_in_that_kmeans = round(100 * conf[best, w] / sum(conf[, w]), 1),
             top_categories = top(cat_tab, "category", w, 4, "%s (%.0f%% vs %.0f%%)"),
             top_words = top(word_tab, "word", w, 10, "%s (%.0f%% vs %.0f%%)"))
}))
for (i in seq_len(nrow(summary_tab))) {
  cat(sprintf("\n=== Ward cluster %d (n = %d; %.0f%% of it is k-means cluster %d) ===\n", summary_tab$Ward[i], summary_tab$n[i],
              summary_tab$pct_of_ward_in_that_kmeans[i], summary_tab$best_kmeans[i]))
  cat("Categories (% in cluster vs % overall):", summary_tab$top_categories[i], "\n")
  cat("Name words:", summary_tab$top_words[i], "\n")
}

#### Figures ####
cent <- aggregate(cbind(V1, V2) ~ Ward, data = cl, FUN = mean)
map <- ggplot2::ggplot(cl, ggplot2::aes(V1, V2, color = factor(Ward))) +
  ggplot2::geom_point(size = 0.8, alpha = 0.7) +
  ggplot2::geom_label(data = cent, ggplot2::aes(label = Ward), color = "black", fontface = "bold", size = 4) +
  ggplot2::scale_color_brewer(palette = "Dark2", name = "Ward cluster") +
  ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(size = 3, alpha = 1))) +
  ggplot2::labs(x = "coMDS 1", y = "coMDS 2", title = "Ward clusters on the coMDS map") +
  ggplot2::theme_minimal(base_size = 13)

keep <- unique(cat_tab$category[cat_tab$p_adj < 0.05 & cat_tab$odds_ratio > 1])   # categories enriched somewhere
hm   <- cat_tab[cat_tab$category %in% keep, ]
hm$log2_or <- pmin(log2(pmax(hm$odds_ratio, 1e-3)), 4)               # capped so extremes do not dominate the colors
heat <- ggplot2::ggplot(hm, ggplot2::aes(factor(Ward), category, fill = log2_or)) +
  ggplot2::geom_tile(color = "white") +
  ggplot2::geom_text(ggplot2::aes(label = ifelse(p_adj < 0.05 & odds_ratio > 1, "*", "")), size = 5) +
  ggplot2::scale_fill_gradient2(low = "#B2182B", mid = "white", high = "#1F3864", midpoint = 0, name = "log2 odds\nratio") +
  ggplot2::labs(x = "Ward cluster", y = NULL, title = "Orphanet categories over-represented in each Ward cluster", subtitle = "* = significant (BH-adjusted p < 0.05)") +
  ggplot2::theme_minimal(base_size = 12) + ggplot2::theme(panel.grid = ggplot2::element_blank())
print(map); print(heat)

#### Save ####
ggplot2::ggsave(file.path(OUT_DIR, "ward_clusters_map.png"), map, width = 8, height = 6.5, dpi = 200)
ggplot2::ggsave(file.path(OUT_DIR, "ward_category_enrichment.png"), heat, width = 9, height = 0.3 * length(keep) + 3, dpi = 200)
write.csv(summary_tab, file.path(OUT_DIR, "ward_cluster_summary.csv"), row.names = FALSE)
write.csv(cat_tab,     file.path(OUT_DIR, "ward_category_enrichment.csv"), row.names = FALSE)
write.csv(word_tab,    file.path(OUT_DIR, "ward_name_word_enrichment.csv"), row.names = FALSE)
