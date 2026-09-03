import os
import xml.etree.ElementTree as ET
import pandas as pd
from os.path import join as oj

# File paths
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = oj(BASE_DIR, "..", "data", "raw")
OUT_DIR = oj(BASE_DIR, "..", "data", "processed")

# XML file relative to script folder
xml_path = oj(DATA_DIR, "en_product6.xml")

tree = ET.parse(xml_path)
root = tree.getroot()

rows = []

# Loop through all disorders
for disorder in root.findall(".//Disorder"):

    orpha_code = disorder.findtext("OrphaCode")
    disorder_name = disorder.findtext("Name[@lang='en']")
    expert_link = disorder.findtext("ExpertLink")

    assoc_list = disorder.find("DisorderGeneAssociationList")
    if assoc_list is None:
        continue

    # Loop through all gene associations
    for assoc in assoc_list.findall("DisorderGeneAssociation"):

        # Association metadata
        assoc_type = assoc.findtext("DisorderGeneAssociationType/Name[@lang='en']")
        assoc_status = assoc.findtext("DisorderGeneAssociationStatus/Name[@lang='en']")

        gene = assoc.find("Gene")
        if gene is None:
            continue

        # Gene fields
        gene_id = gene.get("id")  # attribute
        gene_name = gene.findtext("Name[@lang='en']")
        gene_symbol = gene.findtext("Symbol")
        gene_type = gene.findtext("GeneType/Name[@lang='en']")

        # Append row
        rows.append({
            "OrphaCode": orpha_code,
            "DisorderName": disorder_name,
            "ExpertLink": expert_link,
            "GeneID": gene_id,
            "GeneName": gene_name,
            "GeneSymbol": gene_symbol,
            "GeneType": gene_type,
            "AssociationType": assoc_type,
            "AssociationStatus": assoc_status
        })

# Convert to DataFrame
df = pd.DataFrame(rows)
print(df.head())
print("Total rows:", len(df))

# Save to CSV (relative, cross‑platform)
os.makedirs(OUT_DIR, exist_ok=True)
output_path = oj(OUT_DIR, "gene_data.csv")
df.to_csv(output_path, index=False)

print("\nSaved:", output_path)