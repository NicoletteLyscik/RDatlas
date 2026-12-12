# 05a_cluster_common.R
#
# What it does: loads the 2-D coMDS map, clusters it with K-means and Ward hierarchical clustering
# (K = 8), saves the cluster labels, and defines agree() (ARI and NMI between two labelings).
# Scripts 05b-05d source this file, so it normally does not need to be run by itself; run on its
# own, it only writes cluster_labels.csv.
#
# Requires:
#   - coMDS_2D_embedding.csv in the repository root (written by 04_fit_coMDS.R and stored with
#     Git LFS, so run `git lfs pull` after cloning), with the columns
#       V1, V2       2-D coMDS map coordinates
#       disease      disease name (used by 05c)
#       Categories   Orphanet disease category (used by 05c and 05d)
#     Alternatively, a data frame called `coords` with these columns already in the R session.
#   - R packages: here, readr
#
# Defines (for the scripts that source it):
#   K, SEED, OUT_DIR   settings
#   X, n               coordinate matrix and number of diseases
#   cl                 disease, Categories, V1, V2 plus the KMeans and Ward cluster labels
#   cats, primary      Orphanet categories per disease, and the first one listed
#   agree(a, b)        ARI and NMI between two labelings
#
# Output: results/cluster_evaluation/cluster_labels.csv

#### Settings (edit here) ####
K           <- 8                                            # number of clusters for both methods
SEED        <- 1                                            # seed for the k-means random starts
RESULTS_DIR <- here::here("results")
OUT_DIR     <- file.path(RESULTS_DIR, "cluster_evaluation")
COORDS_PATH <- here::here("coMDS_2D_embedding.csv")
CAT_SEP     <- "\\s*[;|]\\s*"                              # regex separating several categories in one cell

#### Load the coMDS map ####
if (!exists("coords")) {
  if (!file.exists(COORDS_PATH)) stop("Cannot find ", COORDS_PATH, ". Run scripts/04_fit_coMDS.R first.")
  if (grepl("git-lfs", readLines(COORDS_PATH, n = 1, warn = FALSE))) {
    stop(COORDS_PATH, " is a Git LFS pointer, not the data. Run `git lfs pull` to download it.")
  }
  coords <- as.data.frame(readr::read_csv(COORDS_PATH, show_col_types = FALSE))
}
stopifnot(all(c("V1", "V2") %in% names(coords)))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

#### Cluster the coMDS map ####
# K-means: 50 random starts and up to 100 iterations for a stable solution.
# Ward: hierarchical clustering on Euclidean distances (ward.D2), cut at K clusters.
X <- as.matrix(coords[, c("V1", "V2")])
n <- nrow(X)
set.seed(SEED)
cl <- data.frame(coords[, intersect(c("disease", "Categories", "V1", "V2"), names(coords))],
                 KMeans = kmeans(X, centers = K, nstart = 50, iter.max = 100)$cluster,
                 Ward   = cutree(hclust(dist(X), method = "ward.D2"), k = K))
write.csv(cl, file.path(OUT_DIR, "cluster_labels.csv"), row.names = FALSE)

#### Orphanet categories (a disease can have several) ####
if ("Categories" %in% names(coords)) {
  cats    <- if (is.list(coords$Categories)) coords$Categories else strsplit(as.character(coords$Categories), CAT_SEP)
  primary <- vapply(cats, function(x) if (length(x)) x[1] else NA_character_, "")   # first listed category
}

#### Agreement between two labelings ####
# Returns the Adjusted Rand Index (ARI) and Normalized Mutual Information (NMI, arithmetic-mean normalization).
agree <- function(a, b) {
  tab   <- table(a, b)
  total <- sum(tab)
  pairs <- function(x) sum(choose(x, 2))
  expected <- pairs(rowSums(tab)) * pairs(colSums(tab)) / choose(total, 2)
  ari <- (pairs(tab) - expected) / ((pairs(rowSums(tab)) + pairs(colSums(tab))) / 2 - expected)
  p  <- tab / total
  px <- rowSums(p)
  py <- colSums(p)
  nz <- p > 0
  mi  <- sum(p[nz] * log(p[nz] / outer(px, py)[nz]))
  nmi <- mi / mean(c(-sum(px * log(px)), -sum(py * log(py))))
  c(ARI = ari, NMI = nmi)
}
