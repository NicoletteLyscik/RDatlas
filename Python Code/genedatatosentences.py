import pandas as pd
import os
from os.path import join as oj

# Load the CSV using your folder structure
BASE = os.path.dirname(os.path.abspath(__file__))
data_path = oj(BASE, "..", "Data")
csv_path = oj(data_path, "genes.csv")

df = pd.read_csv(csv_path)

# Group by disorder and collect unique gene descriptions
grouped = (
    df.groupby("DisorderName")["GeneName"]
      .apply(lambda x: sorted(set(x.dropna())))
      .reset_index()
)

sentences = []
disease_names = []

for _, row in grouped.iterrows():
    disease = row["DisorderName"].strip()
    disease = disease[0].upper() + disease[1:]  # capitalize first letter

    genes = row["GeneName"]

    if len(genes) == 1:
        gene_phrase = f"the gene {genes[0]}"
    else:
        if len(genes) == 2:
            gene_phrase = f"the genes {genes[0]} and {genes[1]}"
        else:
            gene_phrase = "the genes " + ", ".join(genes[:-1]) + f", and {genes[-1]}"

    sentence = f"This rare disease is associated with {gene_phrase}."
    disease_names.append(disease)
    sentences.append(sentence)

# Create a DataFrame to output CSV
output_df = pd.DataFrame({
    "DisorderName": disease_names,
    "Sentence": sentences
})

# Save CSV file
csv_output_path = oj(data_path, "disease_gene_sentences.csv")
output_df.to_csv(csv_output_path, index=False, encoding="utf-8")

# Save text file with just sentences
text_output_path = oj(data_path, "disease_gene_sentences.txt")
with open(text_output_path, "w", encoding="utf-8") as f:
    for s in sentences:
        f.write(s + "\n")

print(f"\nSaved {len(sentences)} disease sentences to:")
print(f"CSV file: {csv_output_path}")
print(f"Text file: {text_output_path}")
