import pandas as pd
import xml.etree.ElementTree as ET
import re
import os
from os.path import join as oj

# File paths
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = oj(BASE_DIR, "..", "data", "raw")
OUT_DIR = oj(BASE_DIR, "..", "data", "processed")

def normalize_frequency(freq_str):
    if freq_str is None:
        return None, None, None

    nums = re.findall(r"\d+", freq_str)

    if len(nums) == 1:
        val = float(nums[0]) / 100
        return val, val, val

    if len(nums) == 2:
        high = float(nums[0]) / 100
        low = float(nums[1]) / 100
        mid = (high + low) / 2
        return low, high, mid

    return None, None, None

# XML path relative to script
xml_path = oj(DATA_DIR, "en_product4.xml")

print("Loading:", os.path.abspath(xml_path))
print("Exists:", os.path.exists(xml_path))
print("Size:", os.path.getsize(xml_path))

tree = ET.parse(xml_path)
root = tree.getroot()

# Strip namespaces
for elem in root.iter():
    if "}" in elem.tag:
        elem.tag = elem.tag.split("}", 1)[1]

print("Found HPODisorderSetStatus:", len([e for e in root.iter() if e.tag == "HPODisorderSetStatus"]))

data = []

for disorder_status in root.iter("HPODisorderSetStatus"):

    disorder = disorder_status.find("Disorder")
    if disorder is None:
        continue

    orpha_code = disorder.findtext("OrphaCode")
    disorder_name = disorder.findtext("Name[@lang='en']")

    # Associations are inside <Disorder>
    assoc_list = disorder.find("HPODisorderAssociationList")
    if assoc_list is None:
        continue

    hpo_counter = 1

    for assoc in assoc_list.iter("HPODisorderAssociation"):

        hpo_id = assoc.findtext("HPO/HPOId")
        hpo_name = assoc.findtext("HPO/HPOTerm")
        freq_str = assoc.findtext("HPOFrequency/Name[@lang='en']")

        low, high, mid = normalize_frequency(freq_str)

        data.append({
            "OrphaCode": orpha_code,
            "DisorderName": disorder_name,
            "HPO_Count": hpo_counter,
            "HPO_ID": hpo_id,
            "HPO_Name": hpo_name,
            "Frequency_Label": freq_str,
            "Freq_Low": low,
            "Freq_High": high,
            "Freq_Mid": mid
        })

        hpo_counter += 1

# Convert to DataFrame
df = pd.DataFrame(data)
print(df.head())
print("Total rows:", len(df))

# Output folder relative to script
os.makedirs(OUT_DIR, exist_ok=True)
output_path = oj(OUT_DIR, "phenotype_data.csv")
df.to_csv(output_path, index=False)

print("\nSaved:", output_path)
