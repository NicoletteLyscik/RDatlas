import pandas as pd
import os
from os.path import join as oj

# make path
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = oj(BASE_DIR, "..", "data", "processed")
OUT_DIR = oj(BASE_DIR, "..", "data", "processed")

csv_path = oj(DATA_DIR, "phenotype_data.csv")

def create_sentences(csv_path, sentence_prefix="This rare disease is associated with these phenotypes"):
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
    disease_names = []

    # ---------------------------------------------------------
    #  Build sentences grouped by disorder + frequency
    # ---------------------------------------------------------
    for disorder, subdf in df.groupby("DisorderName"):
        disorder_clean = disorder.strip()
        disorder_clean = disorder_clean[0].upper() + disorder_clean[1:]  # capitalize first letter
        
        sentence = ""
        for freq in frequency_order:
            freq_df = subdf[subdf["Frequency_Label"] == freq]
            if len(freq_df) == 0:
                continue

            phenos = sorted(freq_df["HPO_Name"].unique())
            pheno_list = ", ".join(phenos)
            clean_label = freq_map[freq]

            sentence += (
                f"{sentence_prefix} {clean_label}: "
                f"{pheno_list}."
            )

        disease_names.append(disorder_clean)
        sentences.append(sentence)

    output_df = pd.DataFrame({
        "DisorderName": disease_names,
        "Sentence": sentences
    })
    return output_df


output_df = create_sentences(csv_path)
output_df.to_csv(oj(OUT_DIR, "phenotype_sentences.csv"), index=False, encoding="utf-8")

print(f"Saved {output_df.shape[0]} sentences")