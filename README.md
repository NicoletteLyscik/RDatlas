# RDatlas

## Data Files

- genes: en_product6.xml
- phenotypes: en_product4.xml
- clinical descriptions: en_product1.xml
- disease categories: en_product7.xml

## Pipeline

The scripts in `scripts/` run in numeric order (letters mark steps that can run in parallel). Raw Orphanet files go in `data/raw/`; intermediate files go in `data/processed/` and `results/`. None of these folders are tracked by git.

| Script | What it does |
| --- | --- |
| `01a_preprocess_phenotype_data.py` | Preprocesses the phenotype data (`en_product4.xml`). |
| `01b_preprocess_gene_data.py` | Preprocesses the gene data (`en_product6.xml`). |
| `01c_preprocess_clinical_descriptions.py` | Preprocesses the clinical descriptions (`en_product1.xml`). |
| `01d_preprocess_disease_categories.py` | Extracts each disorder's broad disease category (`en_product7.xml`). |
| `02a_generate_phenotype_sentences.py`, `02b_generate_gene_sentences.py` | Turn the phenotype and gene data into one sentence per disease. |
| `03_fit_llm_embeddings.py` | Fits the language-model embeddings of the disease sentences. |
| `04_fit_coMDS.R`, `04_fit_coMDS_3D.R` | Fit coMDS on the t-SNE embeddings (2-D and 3-D); the 2-D script writes `coMDS_2D_embedding.csv`. |
| `05a_cluster_common.R`, `05b`-`05d` | Cluster evaluation of the 2-D coMDS map (see below). |

## Cluster evaluation

Evaluation of the K = 8 clusterings of the rare disease coMDS map (2,324 Orphanet diseases): K-means vs. Ward hierarchical clustering, how the clusters relate to Orphanet categories, and how well-formed they are.

### How to run

1. Open `RDatlas.Rproj` in RStudio (or start R in the repository folder).
2. Install the packages: `install.packages(c("here", "readr", "ggplot2", "clue"))` (`cluster` ships with R).
3. Make sure `coMDS_2D_embedding.csv` (written by `scripts/04_fit_coMDS.R`) is in the repository folder. It is stored with Git LFS, so run `git lfs pull` after cloning.
4. Run the scripts:

```r
source("scripts/05b_confusion_matrix.R")
source("scripts/05c_ward_cluster_interpretation.R")
source("scripts/05d_cluster_validation.R")
```

Results go to `results/cluster_evaluation/` (change `OUT_DIR` in `scripts/05a_cluster_common.R`).

| Script | What it does |
| --- | --- |
| `05a_cluster_common.R` | Shared settings (`K`, `SEED`, output folder), loads the embedding, computes the K-means and Ward labels once, and defines `agree()` (ARI and NMI). Sourced by 05b-05d; run on its own it only writes `cluster_labels.csv`. |
| `05b_confusion_matrix.R` | Confusion matrix of K-means against Ward, with Ward columns reordered (Hungarian algorithm) so the diagonal is largest; matched agreement, ARI, NMI; heatmap. |
| `05c_ward_cluster_interpretation.R` | Which Orphanet categories and disease-name words are over-represented in each Ward cluster (Fisher's exact test, Benjamini-Hochberg adjusted); map and heatmap. |
| `05d_cluster_validation.R` | External validation against the Orphanet category (ARI, NMI, purity, with a shuffled baseline) and internal validation (silhouette, within-cluster sum of squares, Davies-Bouldin, Calinski-Harabasz). |

### Methods in brief

- **K-means:** K = 8, 50 random starts, seed 1, on the two coMDS coordinates.
- **Ward:** `hclust(dist(coords), method = "ward.D2")` on Euclidean distances, cut at 8 clusters.
- **Confusion matrix:** cluster numbers are arbitrary labels and neither clustering is ground truth, so this is a cross-tabulation of two labelings rather than a classic confusion matrix.
- **Categories:** each disease has one category in the embedding file (categories with 10 or fewer diseases are grouped as "Other" in `04_fit_coMDS.R`). If a disease has several categories separated by `;` or `|`, the first one is used in `05d`.

### Main results

- K-means and Ward agree on 65.6% of diseases after matching clusters (ARI 0.44, NMI 0.60).
- Both agree with the Orphanet category far better than chance but weakly (ARI about 0.04 to 0.05), with no meaningful difference between them.
- K-means is tighter on every internal measure (mean silhouette 0.34 vs. 0.27; 1.6% vs. 14.3% of diseases with a negative silhouette).
- Ward isolates a few clear themes (neurodegenerative, neuromuscular, malformation/dysmorphic, metabolic) and a few weak or mixed clusters.
