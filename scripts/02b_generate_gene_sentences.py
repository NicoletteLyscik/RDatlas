import pandas as pd
import os
from os.path import join as oj

# make path
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = oj(BASE_DIR, "..", "data", "processed")
OUT_DIR = oj(BASE_DIR, "..", "data", "processed")

csv_path = oj(DATA_DIR, "gene_data.csv")

def create_sentences(csv_path, sentence_prefix="This rare disease is associated with"):
    df = pd.read_csv(csv_path)

    # Group by disorder and collect unique gene descriptions
    grouped = (
        df.groupby("DisorderName")["GeneSymbol"]
        .apply(lambda x: sorted(set(x.dropna())))
        .reset_index()
    )

    sentences = []
    disease_names = []

    for _, row in grouped.iterrows():
        disease = row["DisorderName"].strip()
        disease = disease[0].upper() + disease[1:]  # capitalize first letter

        genes = row["GeneSymbol"]

        if len(genes) == 1:
            gene_phrase = f"the gene {genes[0]}"
        else:
            if len(genes) == 2:
                gene_phrase = f"the genes {genes[0]} and {genes[1]}"
            else:
                gene_phrase = "the genes " + ", ".join(genes[:-1]) + f", and {genes[-1]}"

        sentence = f"{sentence_prefix} {gene_phrase}."
        disease_names.append(disease)
        sentences.append(sentence)

    # Create a DataFrame to output CSV
    output_df = pd.DataFrame({
        "DisorderName": disease_names,
        "Sentence": sentences
    })
    return output_df

# Save CSV file
output_df = create_sentences(csv_path)
output_df.to_csv(oj(OUT_DIR, "gene_sentences.csv"), index=False, encoding="utf-8")

print(f"Saved {output_df.shape[0]} sentences")