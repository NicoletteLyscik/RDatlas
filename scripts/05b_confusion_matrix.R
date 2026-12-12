# 05b_confusion_matrix.R
#
# What it does: compares the K-means and Ward clusterings of the coMDS map. It cross-tabulates the
# two sets of labels, reorders the Ward columns so the best one-to-one matches sit on the diagonal
# (Hungarian algorithm), and reports the matched agreement, ARI and NMI. Cluster numbers are
# arbitrary and neither clustering is ground truth, so this is a contingency table of two
# labelings rather than a classic confusion matrix.
#
# Requires:
#   - coMDS_2D_embedding.csv (or `coords` in the session); see 05a_cluster_common.R
#   - R packages: here, readr, ggplot2, clue
#   - 05a_cluster_common.R (loaded automatically)
#
# Output (results/cluster_evaluation/): kmeans_vs_ward_confusion.csv, kmeans_vs_ward_confusion.png
#
# Usage: source("scripts/05b_confusion_matrix.R") from the repository root (RDatlas.Rproj)
source(here::here("scripts", "05a_cluster_common.R"))

#### Confusion matrix, Ward columns reordered to maximize the diagonal ####
tab     <- table(KMeans = cl$KMeans, Ward = cl$Ward)
pairing <- clue::solve_LSAP(tab, maximum = TRUE)            # best one-to-one match of K-means to Ward clusters
tab     <- tab[, c(pairing, setdiff(seq_len(ncol(tab)), pairing))]   # matched Ward clusters first, in K-means order

#### Agreement measures ####
matched <- sum(diag(tab)) / n                 # share of diseases on the diagonal
scores  <- agree(cl$KMeans, cl$Ward)
cat("Diseases compared:", n, "\n")
cat(sprintf("Matched agreement: %.3f | ARI: %.3f | NMI: %.3f\n", matched, scores["ARI"], scores["NMI"]))
cat("\nConfusion matrix (rows = k-means, columns = Ward):\n")
print(tab)
cat("\nShare of each k-means cluster in its matched Ward cluster (%):\n")
print(round(100 * diag(tab) / rowSums(tab), 1))

#### Heatmap: cell label = count and % of the k-means cluster ####
cm     <- as.data.frame(tab)                         # columns: KMeans, Ward, Freq
cm$Pct <- 100 * cm$Freq / ave(cm$Freq, cm$KMeans, FUN = sum)
heatmap <- ggplot2::ggplot(cm, ggplot2::aes(x = Ward, y = KMeans, fill = Pct)) +
  ggplot2::geom_tile(color = "white") +
  ggplot2::geom_text(ggplot2::aes(label = sprintf("%d\n(%.0f%%)", Freq, Pct), color = Pct > 55), size = 3.4) +
  ggplot2::scale_color_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
  ggplot2::scale_fill_gradient(low = "white", high = "#1F3864", name = "% of k-means\ncluster") +
  ggplot2::scale_y_discrete(limits = rev) +
  ggplot2::labs(x = "Ward cluster (columns reordered to match k-means)", y = "K-means cluster",
                title = sprintf("K-means (K = %d) vs. Ward linkage", K),
                subtitle = sprintf("Matched agreement %.1f%%, ARI %.2f, NMI %.2f", 100 * matched, scores["ARI"], scores["NMI"])) +
  ggplot2::theme_minimal(base_size = 13) +
  ggplot2::theme(panel.grid = ggplot2::element_blank(), plot.title = ggplot2::element_text(face = "bold"))
print(heatmap)

#### Save ####
ggplot2::ggsave(file.path(OUT_DIR, "kmeans_vs_ward_confusion.png"), heatmap, width = 9, height = 7, dpi = 200)
write.csv(as.data.frame.matrix(tab), file.path(OUT_DIR, "kmeans_vs_ward_confusion.csv"))
