import pandas as pd
import os
import re
from os.path import join as oj

# Load the CSV 
BASE = os.path.dirname(os.path.abspath(__file__))
data_path = oj(BASE, "..", "Data")
csv_path = oj(data_path, "disease_phenotype_sentences_shared.csv")

df = pd.read_csv(csv_path)

HTML_TAG_RE = re.compile(r"<[^>]+>")
WHITESPACE_RE = re.compile(r"\s+")


def clean_text(text):
    if pd.isna(text):
        return ""
    text = HTML_TAG_RE.sub("", str(text))
    text = WHITESPACE_RE.sub(" ", text).strip()
    return text


# Drop rows with no sentence
df = df[df["Sentence"].notna() & (df["Sentence"].str.strip() != "")]

disease_names = []
sentences = []
classifications = []

for _, row in df.iterrows():
    disease = clean_text(row["DisorderName"])
    disease = disease[0].upper() + disease[1:]  # capitalize first letter


    sentence = clean_text(row["Sentence"])

    disease_names.append(disease)
    sentences.append(sentence)
    classifications.append(row["Classification"])

# Create a DataFrame to output CSV
output_df = pd.DataFrame({
    "DisorderName": disease_names,
    "Sentence": sentences,
    "Classification": classifications
})

# Save CSV file
csv_output_path = oj(data_path, "disease_phenotype_sentences.csv")
output_df.to_csv(csv_output_path, index=False, encoding="utf-8")

# Save text file with just sentences
text_output_path = oj(data_path, "disease_phenotype_sentences3.txt")
with open(text_output_path, "w", encoding="utf-8") as f:
    for s in sentences:
        f.write(s + "\n")

print(f"\nSaved {len(sentences)} disease sentences to:")
print(f"CSV file: {csv_output_path}")
print(f"Text file: {text_output_path}")