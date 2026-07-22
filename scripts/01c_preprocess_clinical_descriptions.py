import xml.etree.ElementTree as ET
import os
from os.path import join as oj
import pandas as pd

# File paths
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = oj(BASE_DIR, "..", "data", "raw")
OUT_DIR = oj(BASE_DIR, "..", "data", "processed")

# XML file
xml_path = oj(DATA_DIR, "en_product1.xml")

# ---- Print structure of first Disorder ----
tree = ET.parse(xml_path)
root = tree.getroot()

def print_structure(elem, indent=0):
    text = elem.text.strip() if elem.text and elem.text.strip() else ""
    preview = f" = {text[:60]}" if text else ""
    print("  " * indent + f"<{elem.tag}>{preview}")
    for child in elem:
        print_structure(child, indent + 1)

first_disorder = root.find(".//DisorderList/Disorder")
print_structure(first_disorder)

# ---- Parsing functions ----
def parse_definitions(xml_path):
    tree = ET.parse(xml_path)
    root = tree.getroot()
    records = {}

    for disorder in root.iter("Disorder"):
        orpha_code = disorder.findtext("OrphaCode")
        name = disorder.findtext("Name")

        definition = None
        for text_section in disorder.iter("TextSection"):
            section_type = text_section.findtext("TextSectionType/Name")
            if (section_type or "").strip().lower() == "definition":
                definition = text_section.findtext("Contents")
                break

        if orpha_code:
            records[orpha_code.strip()] = {
                "disease_name": name.strip() if name else "",
                "clinical_definition": definition.strip() if definition else "",
            }

    return records

definitions = parse_definitions(xml_path)

# Convert to DataFrame
df = pd.DataFrame(definitions)
# Transpose the DataFrame so that OrphaCode becomes a column
df = df.transpose().reset_index().rename(
    columns={
        "index": "OrphaCode",
        "disease_name": "DisorderName",
        "clinical_definition": "Sentence",
    }
)
# Remove rows with empty clinical definitions
df = df[df["Sentence"].str.strip().astype(bool)]
print(df.head())
print("Total rows:", len(df))

# Save to CSV (relative, cross‑platform)
os.makedirs(OUT_DIR, exist_ok=True)
output_path = oj(OUT_DIR, "clinical_descriptions_data.csv")
df.to_csv(output_path, index=False)

print("\nSaved:", output_path)



