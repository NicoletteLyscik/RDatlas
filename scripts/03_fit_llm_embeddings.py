import os
import numpy as np
import pandas as pd
import torch
from transformers import AutoTokenizer, AutoModel
import os
from os.path import join as oj

# ---------------------------------------------------------
# 1. Setup: model, tokenizer, device
# ---------------------------------------------------------

device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

model_name = "dmis-lab/biobert-base-cased-v1.2"
tokenizer = AutoTokenizer.from_pretrained(model_name)
model = AutoModel.from_pretrained(model_name).to(device)
model.eval()

# ---------------------------------------------------------
# 2. Embedding function (mean pooling with attention mask)
# ---------------------------------------------------------

def get_embedding(text):
    inputs = tokenizer(
        text,
        return_tensors="pt",
        truncation=True,
        max_length=512
    )
    inputs = {k: v.to(device) for k, v in inputs.items()}

    with torch.no_grad():
        outputs = model(**inputs)

    last_hidden = outputs.last_hidden_state
    mask = inputs["attention_mask"].unsqueeze(-1).expand(last_hidden.size()).float()

    summed = torch.sum(last_hidden * mask, dim=1)
    counts = torch.clamp(mask.sum(dim=1), min=1e-9)

    embedding = summed / counts
    return embedding.cpu().numpy()[0]

# ---------------------------------------------------------
# 3. Full pipeline: load → embed → similarity → save
# ---------------------------------------------------------

def compute_similarity_matrix(input_fname):
    # Load sentences
    sentences_df = pd.read_csv(input_fname).iloc[:100, :]

    print(f"Loaded {sentences_df.shape[0]} sentences from {input_fname}")
    sentences = sentences_df["Sentence"].tolist()

    # Embed all sentences
    embeddings = [get_embedding(sentence) for sentence in sentences]
    embeddings_array = np.vstack(embeddings)
    embeddings_df = pd.DataFrame(embeddings_array, index=sentences_df["DisorderName"])

    # Normalize for cosine similarity
    norms = np.linalg.norm(embeddings_array, axis=1, keepdims=True)
    normalized = embeddings_array / norms

    # Cosine similarity matrix
    cosine_sim = normalized @ normalized.T

    # Transform similarity → distance-like metric
    transformed = (-1 * cosine_sim) + 1

    # Save matrix
    dist_df = pd.DataFrame(
        transformed,
        index=sentences_df["DisorderName"],
        columns=sentences_df["DisorderName"]
    )

    return dist_df, embeddings_df


# ---------------------------------------------------------
# 4. Run for both genes + phenotypes
# ---------------------------------------------------------

# File paths
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = oj(BASE_DIR, "..", "data", "processed")
OUT_DIR = oj(BASE_DIR, "..", "results")
os.makedirs(OUT_DIR, exist_ok=True)

# # gene distances
# print("Computing gene distances...")
# gene_dist, gene_embeddings = compute_similarity_matrix(
#     input_fname=oj(DATA_DIR, "gene_sentences.csv")
# )
# gene_dist.to_csv(oj(OUT_DIR, "gene_distance_matrix.csv"))
# gene_embeddings.to_csv(oj(OUT_DIR, "gene_embeddings.csv"))

# # phenotype distances
# print("Computing phenotype distances...")
# phenotype_dist, phenotype_embeddings = compute_similarity_matrix(
#     input_fname=oj(DATA_DIR, "phenotype_sentences.csv")
# )
# phenotype_dist.to_csv(oj(OUT_DIR, "phenotype_distance_matrix.csv"))
# phenotype_embeddings.to_csv(oj(OUT_DIR, "phenotype_embeddings.csv"))

# clinical distances
print("Computing clinical distances...")
clinical_dist, clinical_embeddings = compute_similarity_matrix(
    input_fname=oj(DATA_DIR, "clinical_descriptions_data.csv")
)
clinical_dist.to_csv(oj(OUT_DIR, "clinical_distance_matrix.csv"))
clinical_embeddings.to_csv(oj(OUT_DIR, "clinical_embeddings.csv"))
