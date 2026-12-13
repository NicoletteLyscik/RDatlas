"""03_fit_llm_embeddings.py

What it does: embeds each disease's text with BioBERT (mean-pooled last hidden layer) for the
three data sources used in the map, then converts the embeddings into disease-by-disease cosine
distance matrices (1 - cosine similarity).

    phenotype   one sentence per disease listing its HPO phenotypes by frequency     (from 02a)
    clinical    the Orphanet clinical definition of each disease                      (from 01c)
    gene        an LLM-written summary of what each disease's genes do                (from 02b)

Requires:
  - data/processed/phenotype_sentences.csv, clinical_descriptions_data.csv and
    gene_function_summaries.csv (outputs of 02a, 01c and 02b)
  - Python packages: numpy, pandas, torch, transformers (the model is downloaded on first use)
  - A GPU is optional but makes this much faster.

Output (results/), for each source <s> in phenotype, clinical, gene:
  <s>_embeddings.csv        one BioBERT vector per disease
  <s>_distance_matrix.csv   cosine distances between all diseases (read by 04_fit_coMDS.R)

Usage (from the repository root): python scripts/03_fit_llm_embeddings.py
"""

import os
from os.path import join as oj

import numpy as np
import pandas as pd

MODEL_NAME = "dmis-lab/biobert-base-cased-v1.2"
MAX_LENGTH = 512  # BioBERT's maximum input length in tokens; longer texts are truncated

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = oj(BASE_DIR, "..", "data", "processed")
OUT_DIR = oj(BASE_DIR, "..", "results")

# source name -> (input file in data/processed, column holding the text to embed)
SOURCES = {
    "phenotype": ("phenotype_sentences.csv", "Sentence"),
    "clinical": ("clinical_descriptions_data.csv", "Sentence"),
    "gene": ("gene_function_summaries.csv", "Summary"),
}


def load_biobert():
    """Load the BioBERT tokenizer and model (on the GPU if there is one)."""
    import torch
    from transformers import AutoModel, AutoTokenizer

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    tokenizer = AutoTokenizer.from_pretrained(MODEL_NAME)
    model = AutoModel.from_pretrained(MODEL_NAME).to(device)
    model.eval()
    return tokenizer, model, device


def embed_text(text, tokenizer, model, device):
    """Embed one text as the mean of BioBERT's last hidden states over its (non-padding) tokens."""
    import torch

    inputs = tokenizer(text, return_tensors="pt", truncation=True, max_length=MAX_LENGTH)
    inputs = {k: v.to(device) for k, v in inputs.items()}

    with torch.no_grad():
        outputs = model(**inputs)

    last_hidden = outputs.last_hidden_state
    mask = inputs["attention_mask"].unsqueeze(-1).expand(last_hidden.size()).float()
    summed = torch.sum(last_hidden * mask, dim=1)
    counts = torch.clamp(mask.sum(dim=1), min=1e-9)
    return (summed / counts).cpu().numpy()[0]


def load_texts(path, text_column):
    """Read a source file and return its DisorderName and text columns, dropping unusable rows."""
    df = pd.read_csv(path)
    missing = {"DisorderName", text_column} - set(df.columns)
    if missing:
        raise ValueError(f"{path} is missing column(s) {sorted(missing)}; found {list(df.columns)}")
    df = df[["DisorderName", text_column]].dropna()
    df = df[df[text_column].astype(str).str.strip() != ""]
    # rows where 02b could not get a summary are stored as "ERROR: ..."; leave them out
    failed = df[text_column].astype(str).str.startswith("ERROR:")
    if failed.any():
        print(f"  skipping {failed.sum()} rows without a usable text")
        df = df[~failed]
    duplicated = df["DisorderName"].duplicated()
    if duplicated.any():
        print(f"  skipping {duplicated.sum()} repeated disease names")
        df = df[~duplicated]
    return df.reset_index(drop=True)


def cosine_distance_matrix(embeddings, names):
    """Cosine distance (1 - cosine similarity) between all rows of `embeddings`."""
    normalized = embeddings / np.linalg.norm(embeddings, axis=1, keepdims=True)
    return pd.DataFrame(1 - normalized @ normalized.T, index=names, columns=names)


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    tokenizer, model, device = load_biobert()

    for source, (filename, text_column) in SOURCES.items():
        print(f"Embedding {source} texts ({filename})...")
        texts = load_texts(oj(DATA_DIR, filename), text_column)
        print(f"  {len(texts)} diseases")

        embeddings = np.vstack([embed_text(t, tokenizer, model, device) for t in texts[text_column]])
        names = pd.Index(texts["DisorderName"], name="DisorderName")

        pd.DataFrame(embeddings, index=names).to_csv(oj(OUT_DIR, f"{source}_embeddings.csv"))
        cosine_distance_matrix(embeddings, names).to_csv(oj(OUT_DIR, f"{source}_distance_matrix.csv"))

    print("Finished!")


if __name__ == "__main__":
    main()
