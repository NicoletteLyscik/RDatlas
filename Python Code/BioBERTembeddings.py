import pandas as pd
import numpy as np
from biobert_embedding.embedding import BiobertEmbedding

# 1. Load sentences
sentences = []
with open("Data/genesentences.txt", "r", encoding="utf-8") as f:
    for line in f:
        line = line.strip()
        if line:
            sentences.append(line)

# 2. Initialize BioBERT
biobert = BiobertEmbedding()

# 3. Generate embeddings
vectors = []
for s in sentences:
    vec = biobert.sentence_vector(s)   # 768-dim vector
    vectors.append(vec)

# 4. Convert to matrix
matrix = np.vstack(vectors)
df = pd.DataFrame(matrix)

# 5. Save
df.to_csv("Data/disease_embedding_matrix.csv", index=False)

print("Done! Saved to Data/disease_embedding_matrix.csv")
