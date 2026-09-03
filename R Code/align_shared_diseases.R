library(dplyr)
library(readr)
library(stringr)

# ---- File paths ----
GENE_PATH      <- "Data/disease_gene_sentences.csv"
CLINICAL_PATH  <- "Data/disease_clinical_def_sentences.csv"
PHENOTYPE_PATH <- "Data/disease_phenotype_sentences.csv"

GENE_OUT      <- "Data/disease_gene_sentences3.csv"
CLINICAL_OUT  <- "Data/disease_clinical_def_sentences3.csv"
PHENOTYPE_OUT <- "Data/disease_phenotype_sentences3.csv"

NAME_COL <- "DisorderName"

# Rare categories to fold into "Miscellaneous" (plus any missing/NA)
MISC_CATEGORIES <- c(
  "Rare abdominal surgical disease",
  "Rare circulatory system disease",
  "Rare genetic disease",
  "Rare gynecologic or obstetric disease",
  "Rare infectious disease",
  "Rare infertility",
  "Rare odontologic disease",
  "Rare otorhinolaryngologic disease"
)

# ---- Fix mojibake (UTF-8 text mis-decoded as cp1252/latin-1) ----
fix_mojibake <- function(x) {
  vapply(x, function(s) {
    if (is.na(s)) return(NA_character_)
    for (enc in c("CP1252", "latin1")) {
      fixed <- tryCatch(
        iconv(s, from = enc, to = "UTF-8", sub = NA),
        error = function(e) NA_character_
      )
      if (!is.na(fixed) && fixed != s) return(fixed)
    }
    s
  }, character(1), USE.NAMES = FALSE)
}

# ---- Normalize names ----
normalize_name <- function(x) {
  x <- fix_mojibake(x)
  x <- str_to_lower(x)
  x <- str_replace_all(x, "[^a-z0-9\\s]", "")
  x <- str_squish(x)
  x
}

# ---- Identify the single "sentence" column ----
sentence_col_of <- function(df, known_cols) {
  candidates <- setdiff(colnames(df), known_cols)
  if (length(candidates) != 1) {
    stop(
      "Expected exactly one sentence column beyond ", paste(known_cols, collapse = ", "),
      " but found: ", paste(candidates, collapse = ", "),
      ". Adjust `known_cols` / the script to match your actual file structure."
    )
  }
  candidates
}

# ---- Load ----
gene_df      <- read_csv(GENE_PATH, show_col_types = FALSE)
clinical_df  <- read_csv(CLINICAL_PATH, show_col_types = FALSE)
phenotype_df <- read_csv(PHENOTYPE_PATH, show_col_types = FALSE)

# ---- Fix mojibake in name columns ----
gene_df[[NAME_COL]]      <- fix_mojibake(gene_df[[NAME_COL]])
clinical_df[[NAME_COL]]  <- fix_mojibake(clinical_df[[NAME_COL]])
phenotype_df[[NAME_COL]] <- fix_mojibake(phenotype_df[[NAME_COL]])

gene_df$.norm_name      <- normalize_name(gene_df[[NAME_COL]])
clinical_df$.norm_name  <- normalize_name(clinical_df[[NAME_COL]])
phenotype_df$.norm_name <- normalize_name(phenotype_df[[NAME_COL]])

# ---- Apply Miscellaneous grouping to gene file ----
gene_df$Classification[gene_df$Classification %in% MISC_CATEGORIES | is.na(gene_df$Classification)] <- "Miscellaneous"

# ---- Rename phenotype classification to avoid collisions ----
phenotype_df <- phenotype_df %>%
  rename(PhenotypeClassification = Classification)

# ---- Shared diseases ----
shared_keys <- Reduce(
  intersect,
  list(unique(gene_df$.norm_name), unique(clinical_df$.norm_name), unique(phenotype_df$.norm_name))
)

gene_shared      <- filter(gene_df, .norm_name %in% shared_keys)
clinical_shared  <- filter(clinical_df, .norm_name %in% shared_keys)
phenotype_shared <- filter(phenotype_df, .norm_name %in% shared_keys)

# ---- Canonical name + classification lookup (from gene file) ----
name_lookup <- gene_shared %>%
  distinct(.norm_name, .keep_all = TRUE) %>%
  select(.norm_name, DiseaseName = all_of(NAME_COL))

class_lookup <- gene_shared %>%
  distinct(.norm_name, .keep_all = TRUE) %>%
  select(.norm_name, Classification)

# ---- Identify sentence columns ----
gene_sentence_col      <- sentence_col_of(gene_df, c(NAME_COL, "Classification", ".norm_name"))
clinical_sentence_col  <- sentence_col_of(clinical_df, c(NAME_COL, ".norm_name"))
phenotype_sentence_col <- sentence_col_of(phenotype_df, c(NAME_COL, ".norm_name", "PhenotypeClassification"))

# ---- Build final outputs ----
gene_final <- gene_shared %>%
  left_join(name_lookup, by = ".norm_name") %>%
  transmute(DiseaseName, Sentence = .data[[gene_sentence_col]], Classification)

clinical_final <- clinical_shared %>%
  left_join(name_lookup, by = ".norm_name") %>%
  left_join(class_lookup, by = ".norm_name") %>%
  transmute(DiseaseName, Sentence = .data[[clinical_sentence_col]], Classification)

phenotype_final <- phenotype_shared %>%
  left_join(name_lookup, by = ".norm_name") %>%
  left_join(class_lookup, by = ".norm_name") %>%
  transmute(DiseaseName, Sentence = .data[[phenotype_sentence_col]], Classification)

# ---- Sort ----
gene_final      <- arrange(gene_final, DiseaseName)
clinical_final  <- arrange(clinical_final, DiseaseName)
phenotype_final <- arrange(phenotype_final, DiseaseName)

# ---- Write outputs ----
write_csv(gene_final, GENE_OUT)
write_csv(clinical_final, CLINICAL_OUT)
write_csv(phenotype_final, PHENOTYPE_OUT)

