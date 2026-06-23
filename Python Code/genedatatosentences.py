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
for _, row in grouped.iterrows():
    # Clean disease name formatting
    disease = row["DisorderName"].strip()
    disease = disease[0].upper() + disease[1:]  # capitalize first letter

    # Extract gene list
    genes = row["GeneName"]

    # Build gene list string with commas and "and"
    if len(genes) == 1:
        gene_phrase = f"the gene {genes[0]}"
    else:
        if len(genes) == 2:
            gene_phrase = f"the genes {genes[0]} and {genes[1]}"
        else:
            gene_phrase = "the genes " + ", ".join(genes[:-1]) + f", and {genes[-1]}"

    # Build final sentence
    sentence = f"{disease} is associated with {gene_phrase}."
    sentences.append(sentence)

# Preview first 20
for s in sentences[:20]:
    print(s)

# Save clean sentences into Data/genesentences.txt
output_path = oj(data_path, "genesentences.txt")
with open(output_path, "w", encoding="utf-8") as f:
    for s in sentences:
        f.write(s + "\n")

print(f"\nSaved {len(sentences)} sentences to {output_path}")
