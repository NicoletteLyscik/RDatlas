import pandas as pd
import os
from os.path import join as oj

# make path
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
csv_path = oj(BASE_DIR, "..", "Data", "phenotypes_long_format.csv")
csv_path = os.path.normpath(csv_path)

df = pd.read_csv(csv_path)

# 3. Load the CSV
df = pd.read_csv(csv_path)

# Clean frequency labels
df["Frequency_Label"] = df["Frequency_Label"].str.strip()

# Mapping from raw labels → clean wording
freq_map = {
    "Obligate (100%)": "obligately",
    "Very frequent (99-80%)": "very frequently",
    "Frequent (79-30%)": "frequently",
    "Occasional (29-5%)": "occasionally",
    "Rare (4-1%)": "rarely",
    "Very rare (<1%)": "very rarely",
    "Excluded (0%)": "not associated"
}

frequency_order = list(freq_map.keys())

sentences = []

# ---------------------------------------------------------
# 4. Build sentences grouped by disorder + frequency
# ---------------------------------------------------------
for disorder, subdf in df.groupby("DisorderName"):
    for freq in frequency_order:
        freq_df = subdf[subdf["Frequency_Label"] == freq]
        if len(freq_df) == 0:
            continue

        phenos = sorted(freq_df["HPO_Name"].unique())
        pheno_list = ", ".join(phenos)
        clean_label = freq_map[freq]

        sentence = (
            f"{disorder} is associated with these phenotypes {clean_label}: "
            f"{pheno_list}."
        )

        sentences.append(sentence)


# output path to data folder
output_path = oj(BASE_DIR, "..", "Data", "phenotype_sentences.txt")
output_path = os.path.normpath(output_path)

with open(output_path, "w", encoding="utf-8") as f:
    for s in sentences:
        f.write(s + "\n")

print(f"Saved sentences to:\n{output_path}")
