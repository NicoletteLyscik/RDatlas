# 05d_cluster_validation.R
#
# What it does: validates the K-means and Ward clusterings of the coMDS map in two ways.
#   1. External: agreement of each clustering with the (primary) Orphanet category (ARI, NMI,
#      purity), compared with the same measures after randomly shuffling the categories.
#   2. Internal: compactness and separation of the clusters (silhouette, within-cluster sum of
#      squares, Davies-Bouldin, Calinski-Harabasz).
#
# Requires:
#   - coMDS_2D_embedding.csv (or `coords` in the session) with V1, V2 and Categories;
#     see 05a_cluster_common.R
#   - R packages: here, readr, ggplot2, cluster
#   - 05a_cluster_common.R (loaded automatically)
#
# Output (results/cluster_evaluation/): external_validation.csv, internal_validation.csv,
#   silhouette_by_cluster.csv/.png, kmeans_vs_category.csv, ward_vs_category.csv
#
# Usage: source("scripts/05d_cluster_validation.R") from the repository root (RDatlas.Rproj)
source(here::here("scripts", "05a_cluster_common.R"))
stopifnot("Categories" %in% names(coords))

N_PERM <- 200                                          # category shuffles used as the "no relationship" baseline
labels <- list(KMeans = cl$KMeans, Ward = cl$Ward)

#### 1. External validation ####
# A disease can have several categories; its first listed one is used as its primary category.
ok <- !is.na(primary)
set.seed(SEED)
external <- do.call(rbind, lapply(names(labels), function(m) {
  obs  <- agree(labels[[m]][ok], primary[ok])
  null <- replicate(N_PERM, agree(labels[[m]][ok], sample(primary[ok])))   # same measure with shuffled categories
  data.frame(Method = m, ARI = obs["ARI"], NMI = obs["NMI"],
             ARI_shuffled = mean(null["ARI", ]), NMI_shuffled = mean(null["NMI", ]),
             Purity  = sum(apply(table(labels[[m]][ok], primary[ok]), 1, max)) / sum(ok),   # share in each cluster's most common category
             p_value = (1 + sum(null["NMI", ] >= obs["NMI"])) / (N_PERM + 1))               # permutation p-value for NMI
}))
cat("Agreement with the primary Orphanet category (shuffled = after randomly permuting categories):\n")
print(data.frame(Method = external$Method, round(external[, -1], 3)), row.names = FALSE)
for (m in names(labels)) {                       # cluster x category counts, one file per method
  write.csv(as.data.frame.matrix(table(Cluster = labels[[m]][ok], Category = primary[ok])),
            file.path(OUT_DIR, paste0(tolower(m), "_vs_category.csv")))
}

#### 2. Internal validation ####
internal <- function(lab) {                            # within-SS, Davies-Bouldin and Calinski-Harabasz for one labeling
  cent  <- do.call(rbind, lapply(split(as.data.frame(X), lab), colMeans))
  size  <- as.integer(table(lab))
  d_to  <- sqrt(rowSums((X - cent[as.character(lab), ])^2))       # distance of each disease to its own centroid
  s     <- as.numeric(tapply(d_to, lab, mean))                    # mean scatter per cluster
  dc    <- as.matrix(dist(cent))                                  # distances between centroids
  db    <- mean(sapply(seq_len(nrow(cent)), function(i) max((s[i] + s[-i]) / dc[i, -i])))
  grand <- colMeans(X)
  between <- sum(size * rowSums((cent - rep(grand, each = nrow(cent)))^2))
  within  <- sum(d_to^2)
  c(WithinSS = within, DaviesBouldin = db, CalinskiHarabasz = (between / (K - 1)) / (within / (n - K)))
}

d   <- dist(X)
sil <- lapply(labels, function(l) cluster::silhouette(l, d))
internal_tab <- do.call(rbind, lapply(names(labels), function(m) {
  data.frame(Method = m, MeanSilhouette = mean(sil[[m]][, "sil_width"]),
             PctNegativeSilhouette = 100 * mean(sil[[m]][, "sil_width"] < 0), t(internal(labels[[m]])))
}))
cat("\nInternal quality (higher silhouette and Calinski-Harabasz are better; lower within-SS and Davies-Bouldin are better):\n")
print(data.frame(Method = internal_tab$Method, round(internal_tab[, -1], 3)), row.names = FALSE)

per_cluster <- do.call(rbind, lapply(names(labels), function(m) {
  data.frame(Method = m, Cluster = as.integer(names(table(labels[[m]]))), n = as.integer(table(labels[[m]])),
             MeanSilhouette = as.numeric(tapply(sil[[m]][, "sil_width"], labels[[m]], mean)))
}))
cat("\nMean silhouette by cluster (weak clusters have low values):\n")
print(transform(per_cluster, MeanSilhouette = round(MeanSilhouette, 3)), row.names = FALSE)

fig <- ggplot2::ggplot(per_cluster, ggplot2::aes(factor(Cluster), MeanSilhouette, fill = Method)) +
  ggplot2::geom_col(width = 0.7) +
  ggplot2::facet_wrap(~ Method) +
  ggplot2::scale_fill_manual(values = c(KMeans = "#1F3864", Ward = "#C55A11"), guide = "none") +
  ggplot2::labs(x = "Cluster", y = "Mean silhouette width", title = "Cluster compactness and separation by method") +
  ggplot2::theme_minimal(base_size = 13)
print(fig)

#### Save ####
ggplot2::ggsave(file.path(OUT_DIR, "silhouette_by_cluster.png"), fig, width = 9, height = 4.5, dpi = 200)
write.csv(external,     file.path(OUT_DIR, "external_validation.csv"), row.names = FALSE)
write.csv(internal_tab, file.path(OUT_DIR, "internal_validation.csv"), row.names = FALSE)
write.csv(per_cluster,  file.path(OUT_DIR, "silhouette_by_cluster.csv"), row.names = FALSE)
