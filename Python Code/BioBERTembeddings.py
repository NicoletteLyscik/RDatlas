import pandas as pd
import torch
from transformers import AutoTokenizer, AutoModel

# Path to your gene sentences text file
input_txt_path = "Data/genesentences.txt"

# Load only first 10 sentences for testing
with open(input_txt_path, "r", encoding="utf-8") as f:
    sentences = []
    for _ in range(10):
        line = f.readline()
        if not line:
            break  # fewer than 10 lines in file?
        line = line.strip()
        if line:
            sentences.append(line)

print(f"Loaded {len(sentences)} sentences for testing embeddings.")

# Load BioBERT model and tokenizer
model_name = "dmis-lab/biobert-v1.1"
tokenizer = AutoTokenizer.from_pretrained(model_name)
model = AutoModel.from_pretrained(model_name)

def get_embedding(text):
    inputs = tokenizer(text, return_tensors="pt", truncation=True, max_length=512)
    outputs = model(**inputs)
    attention_mask = inputs['attention_mask']
    mask_expanded = attention_mask.unsqueeze(-1).expand(outputs.last_hidden_state.size()).float()
    sum_embeddings = torch.sum(outputs.last_hidden_state * mask_expanded, dim=1)
    sum_mask = torch.clamp(mask_expanded.sum(dim=1), min=1e-9)
    sentence_embedding = sum_embeddings / sum_mask
    return sentence_embedding.detach().numpy()[0]

# Generate embeddings for the test sentences
embeddings = [get_embedding(sentence) for sentence in sentences]

# Save embeddings for these first 10 sentences to CSV
df_embeddings = pd.DataFrame(embeddings)
output_csv_path = "Data/biobert_sentence_embeddings_test.csv"
df_embeddings.to_csv(output_csv_path, index=False)

print(f"Saved embeddings for {len(sentences)} sentences to {output_csv_path}")
