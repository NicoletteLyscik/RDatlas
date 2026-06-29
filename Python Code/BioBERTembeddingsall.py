import os
import numpy as np
import pandas as pd
import torch
from transformers import AutoTokenizer, AutoModel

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

def compute_similarity_matrix(input_txt_path, output_csv_path):
    # Load sentences
    with open(input_txt_path, "r", encoding="utf-8") as f:
        sentences = [line.strip() for line in f if line.strip()]

    print(f"Loaded {len(sentences)} sentences from {input_txt_path}")

    # Embed all sentences
    embeddings = [get_embedding(sentence) for sentence in sentences]
    embeddings_array = np.vstack(embeddings)

    # Normalize for cosine similarity
    norms = np.linalg.norm(embeddings_array, axis=1, keepdims=True)
    normalized = embeddings_array / norms

    # Cosine similarity matrix
    cosine_sim = normalized @ normalized.T

    # Transform similarity → distance-like metric
    transformed = (-1 * cosine_sim) + 1

    # Save matrix
    df = pd.DataFrame(
        transformed,
        index=[f"Sentence_{i}" for i in range(len(sentences))],
        columns=[f"Sentence_{i}" for i in range(len(sentences))]
    )

    os.makedirs(os.path.dirname(output_csv_path), exist_ok=True)
    df.to_csv(output_csv_path)

    print(f"Saved BioBERT distance matrix → {output_csv_path}")

# ---------------------------------------------------------
# 4. Run for both genes + phenotypes
# ---------------------------------------------------------

base = "RDatlas/Data"

compute_similarity_matrix(
    input_txt_path=f"{base}/genesentences.txt",
    output_csv_path=f"{base}/biobert_sentence_similarity_genes.csv"
)

compute_similarity_matrix(
    input_txt_path=f"{base}/phenotype_sentences.txt",
    output_csv_path=f"{base}/biobert_sentence_similarity_phenotypes.csv"
)
