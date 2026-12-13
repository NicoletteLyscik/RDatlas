# RDatlas

RDatlas builds a map of rare diseases from [Orphanet](https://www.orpha.net) data. Each disease is described three ways: by its phenotypes (HPO terms), by its clinical definition, and by a summary of what its genes do. BioBERT turns each description into a vector, coMDS combines the three views into one 2-D map, and the clusters on that map are evaluated against Orphanet's disease categories.

## Data Files

Download the Orphanet files from [Orphadata](https://www.orphadata.com) and put them in `data/raw/`:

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
| `02a_generate_phenotype_sentences.py` | Writes one sentence per disease listing its phenotypes by frequency. |
| `02b_summarize_gene_function.py` | Asks a local language model (Ollama) for a short summary of what each disease's genes do together. |
| `03_fit_llm_embeddings.py` | Embeds the phenotype sentences, clinical definitions and gene summaries with BioBERT and saves a cosine distance matrix for each. |
| `04_fit_coMDS.R` | Runs t-SNE on each distance matrix, combines them with coMDS, and writes the map (`coMDS_2D_embedding.csv`) and an interactive plot. Set `NDIM <- 3` for a 3-D map. |
| `05a_cluster_common.R`, `05b`-`05d` | Cluster evaluation of the 2-D coMDS map (see below). |

### Setup

- **Python packages:** `pip install -r requirements.txt` (pandas, numpy, torch, transformers, ollama). Step 03 downloads `dmis-lab/biobert-base-cased-v1.2` the first time it runs, and a GPU makes it much faster.
- **Ollama (step 02b only):** install [Ollama](https://ollama.com) and download a model with `ollama pull llama3.1:8b`. Use `--model` to pick a different one.
- **R packages:** `install.packages(c("here", "readr", "dplyr", "tibble", "Rtsne", "plotly", "htmlwidgets", "Polychrome", "ggplot2", "clue", "remotes"))`, then install coMDS from this repository with `remotes::install_local("RCode/coMDS")`.
- **Git LFS:** the embedding CSVs are stored with Git LFS, so run `git lfs pull` after cloning (downloading the repository as a ZIP gives small placeholder files instead of the data).

### Note on the gene data

An earlier version described each disease's genes with a template sentence built only from the Orphanet gene symbols ("This rare disease is associated with the genes ..."). That representation did not cluster diseases effectively, so genes are now represented by a short language-model summary of what the disease's genes do (`02b_summarize_gene_function.py`). This is the one step that uses information beyond the Orphanet files, namely what the language model knows about the genes.

## Cluster evaluation

Evaluation of the K = 8 clusterings of the rare disease coMDS map: K-means vs. Ward hierarchical clustering, how the clusters relate to Orphanet categories, and how well-formed they are.

### How to run

1. Open `RDatlas.Rproj` in RStudio (or start R in the repository folder).
2. Make sure `coMDS_2D_embedding.csv` (written by `scripts/04_fit_coMDS.R`) is in the repository folder.
3. Run the scripts:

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

## Other folders

`RCode/` contains the coMDS R package and the coMDS manuscript code by the coMDS authors (see `RCode/README.md` and its license). RDatlas uses the package in `scripts/04_fit_coMDS.R`.
