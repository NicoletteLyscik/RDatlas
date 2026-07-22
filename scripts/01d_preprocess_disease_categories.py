import xml.etree.ElementTree as ET
import pandas as pd
import os
from os.path import join as oj

# File paths
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = oj(BASE_DIR, "..", "data", "raw")
OUT_DIR = oj(BASE_DIR, "..", "data", "processed")

# XML file
xml_path = oj(DATA_DIR, "en_product7.xml")

def fix_mojibake(text):
    """Repair UTF-8 text that was mistakenly decoded as Latin-1 upstream."""
    if not isinstance(text, str):
        return text
    try:
        return text.encode("latin1").decode("utf-8")
    except (UnicodeDecodeError, UnicodeEncodeError):
        return text


def build_classification_lookup(xml_path):
    """Parse Orphanet's linear classification XML into {disease_name_lower: classification}."""
    tree = ET.parse(xml_path)
    disorder_list = tree.getroot().find("DisorderList")

    lookup = {}
    for disorder in disorder_list.findall("Disorder"):
        name = disorder.find("Name").text
        assoc_list = disorder.find("DisorderDisorderAssociationList")
        for assoc in assoc_list.findall("DisorderDisorderAssociation"):
            target_name_el = assoc.find("TargetDisorder/Name")
            # Only real diseases have a populated TargetDisorder name;
            # category nodes instead point to themselves (self cycle).
            if target_name_el is not None:
                key = fix_mojibake(name).strip().lower()
                lookup[key] = target_name_el.text
                break  # each disease has a single "Preferential parent"
    return lookup


def add_classification_column(df, name_col, lookup, out_col="Classification"):
    keys = df[name_col].apply(lambda n: fix_mojibake(n).strip().lower() if isinstance(n, str) else n)
    df[out_col] = keys.map(lookup)
    return df


lookup = build_classification_lookup(xml_path)
print(f"Loaded {len(lookup)} disease -> classification mappings")

# Convert to DataFrame
df = pd.DataFrame(lookup, index=["Categories"])
# Transpose the DataFrame so that OrphaCode becomes a column
df = df.transpose().reset_index().rename(columns={"index": "DisorderName"})
print(df.head())
print("Total rows:", len(df))

# Save to CSV (relative, cross‑platform)
os.makedirs(OUT_DIR, exist_ok=True)
output_path = oj(OUT_DIR, "disease_categories.csv")
df.to_csv(output_path, index=False)

print("\nSaved:", output_path)
